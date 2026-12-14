use num_complex::Complex;
use roxmltree::Node;

use crate::cor::epoch_seconds_parts;
use crate::utils::DynError;

const DM_DELAY_S_MHZ: f64 = 4.148_808e3;

#[derive(Clone, Debug)]
pub struct PulsarConfig {
    pub name: Option<String>,
    pub epoch: Option<String>,
    pub period_s: f64,
    pub pdot: f64,
    pub pddot: f64,
    pub bins: usize,
    pub dm: f64,
    pub dedisperse: bool,
    pub time_correction: String,
}

#[derive(Clone, Debug)]
pub struct PulsarRuntime {
    cfg: PulsarConfig,
    phase_epoch_offset_s: f64,
    frequency: [f64; 3],
    dispersion_delays_s: Vec<f64>,
}

pub struct FoldAccum {
    nfreq: usize,
    autos: Option<[Vec<Vec<f64>>; 2]>,
    cross: Vec<Vec<Complex<f64>>>,
    samples: Vec<Vec<u64>>,
}

fn is_tag(node: Node<'_, '_>, tag: &str) -> bool {
    node.is_element() && node.tag_name().name().eq_ignore_ascii_case(tag)
}

fn child_text<'a>(node: Node<'a, 'a>, tag: &str) -> Option<&'a str> {
    node.children()
        .find(|n| is_tag(*n, tag))
        .and_then(|n| n.text())
        .map(str::trim)
}

fn parse_f64(raw: &str, label: &str) -> Result<f64, DynError> {
    raw.trim()
        .parse::<f64>()
        .map_err(|e| format!("invalid pulsar/{label}='{raw}': {e}").into())
}

fn parse_bool(raw: &str, label: &str) -> Result<bool, DynError> {
    let v = raw.trim().to_ascii_lowercase();
    match v.as_str() {
        "" | "0" | "false" | "off" | "no" => Ok(false),
        "1" | "true" | "on" | "yes" => Ok(true),
        _ => Err(format!("invalid pulsar/{label}='{raw}' (use true/false)").into()),
    }
}

pub fn parse_xml_node(node: Option<Node<'_, '_>>) -> Result<Option<PulsarConfig>, DynError> {
    let Some(node) = node else {
        return Ok(None);
    };
    let period_s = parse_f64(
        child_text(node, "period").ok_or("pulsar/period missing")?,
        "period",
    )?;
    if !period_s.is_finite() || period_s <= 0.0 {
        return Err("pulsar/period must be positive finite seconds".into());
    }

    let bins = match child_text(node, "bins") {
        Some(v) if !v.is_empty() => v
            .parse::<usize>()
            .map_err(|e| format!("invalid pulsar/bins='{v}': {e}"))?,
        _ => 0,
    };
    if bins == 0 {
        return Err("pulsar/bins must be >= 1".into());
    }

    let cfg = PulsarConfig {
        name: child_text(node, "name").map(str::to_string),
        epoch: child_text(node, "epoch").map(str::to_string),
        period_s,
        pdot: child_text(node, "pdot")
            .map(|v| parse_f64(v, "pdot"))
            .transpose()?
            .unwrap_or(0.0),
        pddot: child_text(node, "pddot")
            .map(|v| parse_f64(v, "pddot"))
            .transpose()?
            .unwrap_or(0.0),
        bins,
        dm: child_text(node, "dm")
            .map(|v| parse_f64(v, "dm"))
            .transpose()?
            .unwrap_or(0.0),
        dedisperse: child_text(node, "dedisperse")
            .map(|v| parse_bool(v, "dedisperse"))
            .transpose()?
            .unwrap_or(false),
        time_correction: child_text(node, "time-correction")
            .or_else(|| child_text(node, "time_correction"))
            .unwrap_or("topocentric")
            .to_ascii_lowercase(),
    };
    if !cfg.dm.is_finite() || !cfg.pdot.is_finite() || !cfg.pddot.is_finite() {
        return Err("pulsar dm, pdot and pddot must be finite".into());
    }
    if cfg.time_correction != "topocentric" {
        return Err(format!(
            "pulsar/time-correction='{}' is reserved for future use; only topocentric is implemented",
            cfg.time_correction
        )
        .into());
    }
    Ok(Some(cfg))
}

impl PulsarRuntime {
    pub fn new(
        cfg: PulsarConfig,
        process_epoch: &str,
        obs_mhz: f64,
        df_hz: f64,
        nfreq: usize,
    ) -> Result<Self, DynError> {
        let phase_epoch_offset_s = if let Some(epoch) = cfg.epoch.as_deref() {
            let (process_s, process_frac) = epoch_seconds_parts(process_epoch)?;
            let (pulse_s, pulse_frac) = epoch_seconds_parts(epoch)?;
            (process_s - pulse_s) as f64 + (process_frac - pulse_frac)
        } else {
            0.0
        };
        let mut dispersion_delays_s = Vec::new();
        if cfg.dedisperse && cfg.dm != 0.0 {
            let df_mhz = df_hz / 1e6;
            let ref_mhz = obs_mhz + nfreq.saturating_sub(1) as f64 * df_mhz;
            if obs_mhz <= 0.0 || !ref_mhz.is_finite() || ref_mhz <= 0.0 {
                return Err("pulsar dedispersion requires positive RF frequencies".into());
            }
            dispersion_delays_s = (0..nfreq)
                .map(|k| {
                    let f = obs_mhz + k as f64 * df_mhz;
                    DM_DELAY_S_MHZ * cfg.dm * (1.0 / (f * f) - 1.0 / (ref_mhz * ref_mhz))
                })
                .collect();
        }
        let p = cfg.period_s;
        let frequency = [
            1.0 / p,
            -cfg.pdot / (p * p),
            2.0 * cfg.pdot * cfg.pdot / (p * p * p) - cfg.pddot / (p * p),
        ];
        Ok(Self {
            cfg,
            phase_epoch_offset_s,
            frequency,
            dispersion_delays_s,
        })
    }

    pub fn config(&self) -> &PulsarConfig {
        &self.cfg
    }

    pub fn bins(&self) -> usize {
        self.cfg.bins
    }

    pub fn common_phase_bin(&self, elapsed_s: f64) -> Option<usize> {
        self.dispersion_delays_s
            .is_empty()
            .then(|| self.phase_bin(elapsed_s, 0))
    }

    pub fn phase_bin(&self, t_since_process_s: f64, freq_bin: usize) -> usize {
        let dt = self.phase_epoch_offset_s + t_since_process_s
            - self
                .dispersion_delays_s
                .get(freq_bin)
                .copied()
                .unwrap_or(0.0);
        let [f0, fdot, fddot] = self.frequency;
        let phase_cycles = f0 * dt + 0.5 * fdot * dt * dt + (1.0 / 6.0) * fddot * dt * dt * dt;
        let frac = phase_cycles.rem_euclid(1.0);
        let bin = (frac * self.cfg.bins as f64).floor() as usize;
        bin.min(self.cfg.bins - 1)
    }
}

impl FoldAccum {
    pub fn new(bins: usize, nfreq: usize, want_acf: bool) -> Self {
        Self {
            nfreq,
            autos: want_acf.then(|| std::array::from_fn(|_| vec![vec![0.0; nfreq]; bins])),
            cross: vec![vec![Complex::default(); nfreq]; bins],
            samples: vec![vec![0; nfreq]; bins],
        }
    }

    pub fn clear(&mut self) {
        if let Some(autos) = self.autos.as_mut() {
            for row in autos.iter_mut().flatten() {
                row.fill(0.0);
            }
        }
        for (row, samples) in self.cross.iter_mut().zip(&mut self.samples) {
            row.fill(Complex::default());
            samples.fill(0);
        }
    }

    pub fn add_values(
        &mut self,
        bin: usize,
        freq_bin: usize,
        voltages: [Complex<f32>; 2],
        cross: Complex<f32>,
        samples: u64,
    ) {
        if freq_bin >= self.nfreq {
            return;
        }
        if let Some([a, b]) = self.autos.as_mut() {
            a[bin][freq_bin] += voltages[0].norm_sqr() as f64;
            b[bin][freq_bin] += voltages[1].norm_sqr() as f64;
        }
        self.cross[bin][freq_bin] += Complex::new(cross.re as f64, cross.im as f64);
        self.samples[bin][freq_bin] += samples;
    }

    pub fn merge(&mut self, other: &FoldAccum) {
        if let (Some(autos), Some(values)) = (self.autos.as_mut(), other.autos.as_ref()) {
            for (out, src) in autos.iter_mut().flatten().zip(values.iter().flatten()) {
                for (sum, &value) in out.iter_mut().zip(src) {
                    *sum += value;
                }
            }
        }
        for b in 0..self.cross.len() {
            for k in 0..self.nfreq {
                self.cross[b][k] += other.cross[b][k];
                self.samples[b][k] += other.samples[b][k];
            }
        }
    }

    pub fn max_samples(&self, bin: usize, start: usize, end: usize) -> u64 {
        self.samples[bin][start..end]
            .iter()
            .copied()
            .max()
            .unwrap_or(0)
    }

    pub fn normalized_auto(
        &self,
        antenna: usize,
        bin: usize,
        start: usize,
        norm_per_sample: f64,
        output: &mut [Complex<f32>],
    ) {
        let src = &self.autos.as_ref().expect("auto correlation is enabled")[antenna][bin];
        for (k, value) in (start..).zip(output) {
            let c = self.samples[bin][k] as f64;
            let v = if c > 0.0 {
                src[k] * norm_per_sample / c
            } else {
                0.0
            };
            *value = Complex::new(v as f32, 0.0);
        }
    }

    pub fn normalized_cross(
        &self,
        bin: usize,
        start: usize,
        norm_per_sample: f64,
        output: &mut [Complex<f32>],
    ) {
        for (k, value) in (start..).zip(output) {
            let c = self.samples[bin][k] as f64;
            *value = if c > 0.0 {
                let v = self.cross[bin][k] * (norm_per_sample / c);
                Complex::new(v.re as f32, v.im as f32)
            } else {
                Complex::default()
            };
        }
    }
}
