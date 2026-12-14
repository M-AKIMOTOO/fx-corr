//! Compute a contiguous subset of a native FFT after complex fringe rotation.
use std::{f64::consts::TAU, ops::Range, sync::Arc};

use num_complex::Complex;
use rustfft::{Fft, FftPlanner};

use crate::utils::{fringe_ramp_lanes, DynError, FRINGE_LANES};

const TILE_COLUMNS: usize = 64;

#[derive(Clone, Copy)]
pub(crate) struct FftSpectrum<'a> {
    first_bin: usize,
    values: &'a [Complex<f32>],
}

impl<'a> FftSpectrum<'a> {
    pub fn full(values: &'a [Complex<f32>]) -> Self {
        Self {
            first_bin: 0,
            values,
        }
    }

    pub fn bin(self, index: usize) -> Complex<f32> {
        self.values[index - self.first_bin]
    }

    pub fn bins(self, start: usize, len: usize) -> &'a [Complex<f32>] {
        let start = start - self.first_bin;
        &self.values[start..start + len]
    }
}

pub(crate) struct BandFftPlan {
    fft: Arc<dyn Fft<f32>>,
    lanes: usize,
    first_bin: usize,
    bin_count: usize,
    weights: Vec<Complex<f64>>,
}

impl BandFftPlan {
    pub fn new(
        native_len: usize,
        short_len: usize,
        bins: Range<usize>,
        planner: &mut FftPlanner<f32>,
    ) -> Option<Self> {
        // Small transforms and modest reductions are already served well
        // by the library's full FFT. Each residue needs a short FFT of its own.
        if native_len < 8192
            || short_len < 64
            || native_len % short_len != 0
            || native_len / short_len < 16
            || bins.is_empty()
            || bins.len() > short_len
            || bins.end > native_len
        {
            return None;
        }
        let first_bin = bins.start;
        let bin_count = bins.len();
        let weights = bins
            .map(|k| Complex::from_polar(1.0, -TAU * (k as f64 / native_len as f64)))
            .collect();
        Some(Self {
            fft: planner.plan_fft_forward(short_len),
            lanes: native_len / short_len,
            first_bin,
            bin_count,
            weights,
        })
    }

    pub fn native_bins(&self) -> Range<usize> {
        self.first_bin..self.first_bin + self.bin_count
    }

    pub fn short_len(&self) -> usize {
        self.fft.len()
    }

    pub fn lanes(&self) -> usize {
        self.lanes
    }
}

pub(crate) struct BandFft {
    plan: Arc<BandFftPlan>,
    tile: Vec<f32>,
    transposed: Vec<f32>,
    row_stride: usize,
    oscillator: Vec<Complex<f32>>,
    weights: Vec<Complex<f64>>,
    voltage: Vec<Complex<f32>>,
    spectrum: Vec<Complex<f32>>,
    scratch: Vec<Complex<f32>>,
    sums: Vec<Complex<f64>>,
    output: Vec<Complex<f32>>,
}

impl BandFft {
    pub fn new(plan: Arc<BandFftPlan>) -> Self {
        let len = plan.short_len();
        // For power-of-two lengths, a cache line of padding keeps the same
        // column in adjacent rows from mapping to the same L1 cache set.
        let row_stride = len + if len % 16 == 0 { 16 } else { 0 };
        let zeros = |count| vec![Complex::<f32>::default(); count];
        Self {
            tile: vec![0.0; plan.lanes * TILE_COLUMNS.min(len)],
            transposed: vec![0.0; plan.lanes * row_stride],
            row_stride,
            oscillator: zeros(len),
            weights: vec![Complex::default(); plan.bin_count],
            voltage: zeros(len),
            spectrum: zeros(len),
            scratch: zeros(plan.fft.get_outofplace_scratch_len()),
            sums: vec![Complex::default(); plan.bin_count],
            output: zeros(plan.bin_count),
            plan,
        }
    }

    /// Read each packed-sample window once and transpose while its decoded
    /// samples are still in the small tile.
    pub fn load(
        &mut self,
        valid: usize,
        mut decode: impl FnMut(usize, &mut [f32]) -> Result<(), DynError>,
    ) -> Result<(), DynError> {
        let lanes = self.plan.lanes;
        let len = self.plan.short_len();
        let full = valid / lanes;
        let tail = valid % lanes;
        debug_assert!(valid <= lanes * len);
        for start in (0..full).step_by(TILE_COLUMNS) {
            let end = (start + TILE_COLUMNS).min(full);
            let tile = &mut self.tile[..(end - start) * lanes];
            decode(start * lanes, tile)?;
            for (lane, row) in self
                .transposed
                .chunks_exact_mut(self.row_stride)
                .enumerate()
            {
                for (dst, &src) in row[start..end]
                    .iter_mut()
                    .zip(tile[lane..].iter().step_by(lanes))
                {
                    *dst = src;
                }
            }
        }
        if full < len {
            if tail != 0 {
                decode(full * lanes, &mut self.tile[..tail])?;
            }
            for (lane, row) in self
                .transposed
                .chunks_exact_mut(self.row_stride)
                .enumerate()
            {
                row[full] = if lane < tail { self.tile[lane] } else { 0.0 };
                row[full + 1..len].fill(0.0);
            }
        }
        Ok(())
    }

    pub fn forward_loaded(
        &mut self,
        valid: usize,
        midpoint: Complex<f32>,
        cycles_per_sample: f64,
    ) -> FftSpectrum<'_> {
        let plan = &self.plan;
        let len = plan.short_len();
        let omega = TAU * cycles_per_sample;
        let rotate = omega != 0.0;
        let weights = if rotate {
            let center = 0.5 * valid as f64;
            let start_phase = Complex::new(midpoint.re as f64, midpoint.im as f64)
                * Complex::from_polar(1.0, -omega * center);
            make_oscillator(&mut self.oscillator, start_phase, omega * plan.lanes as f64);
            let lane_step = Complex::from_polar(1.0, omega);
            for (weight, &bin_weight) in self.weights.iter_mut().zip(&plan.weights) {
                *weight = bin_weight * lane_step;
            }
            &self.weights
        } else {
            &plan.weights
        };

        // With n = j + lanes*m, the inner sum is a short FFT on lane j.
        // X[k] = sum_j w[k]^j * FFT_m(x[j+lanes*m] * osc[m])[k % len].
        // The weights include the fraction of the fringe phase at sample j.
        // Horner evaluation in f64 avoids a large twiddle table and keeps
        // rounding errors small when contributions from different lanes cancel.
        let first = plan.first_bin % len;
        let split = (len - first).min(plan.bin_count);
        self.sums.fill(Complex::default());
        for row in self.transposed.chunks_exact(self.row_stride).rev() {
            let lane = &row[..len];
            if rotate {
                for ((z, &sample), &phase) in
                    self.voltage.iter_mut().zip(lane).zip(&self.oscillator)
                {
                    *z = phase * sample;
                }
            } else if midpoint == Complex::new(1.0, 0.0) {
                for (z, &sample) in self.voltage.iter_mut().zip(lane) {
                    *z = Complex::new(sample, 0.0);
                }
            } else {
                for (z, &sample) in self.voltage.iter_mut().zip(lane) {
                    *z = midpoint * sample;
                }
            }
            plan.fft.process_outofplace_with_scratch(
                &mut self.voltage,
                &mut self.spectrum,
                &mut self.scratch,
            );
            merge_bins(
                &mut self.sums[..split],
                &weights[..split],
                &self.spectrum[first..first + split],
            );
            merge_bins(
                &mut self.sums[split..],
                &weights[split..],
                &self.spectrum[..plan.bin_count - split],
            );
        }
        for (out, &z) in self.output.iter_mut().zip(&self.sums) {
            *out = Complex::new(z.re as f32, z.im as f32);
        }
        FftSpectrum {
            first_bin: plan.first_bin,
            values: &self.output,
        }
    }
}

fn make_oscillator(out: &mut [Complex<f32>], phase: Complex<f64>, step: f64) {
    let (mut values, step) = fringe_ramp_lanes(phase, step, 0.0);
    for group in out.chunks_mut(FRINGE_LANES) {
        for (out, value) in group.iter_mut().zip(&mut values) {
            *out = Complex::new(value.re as f32, value.im as f32);
            *value *= step;
        }
    }
}

#[inline]
fn merge_bins(sums: &mut [Complex<f64>], weights: &[Complex<f64>], fft: &[Complex<f32>]) {
    for ((sum, &weight), &bin) in sums.iter_mut().zip(weights).zip(fft) {
        *sum = *sum * weight + Complex::new(bin.re as f64, bin.im as f64);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::FringeFft;

    #[test]
    fn retained_bins_match_full_fft_for_both_signs_and_partial_input() {
        let native_len = 8192;
        let short_len = 128;
        let mut planner = FftPlanner::new();
        let mut full = FringeFft::new(planner.plan_fft_forward(native_len));
        // Cross the short FFT's wrap boundary and test the top of the
        // real-input band. A strong tone outside the selected bins also
        // checks that the short transforms cancel aliases.
        let samples: Vec<_> = (0..native_len)
            .map(|i| {
                let n = (i as u32).wrapping_mul(1_103_515_245).wrapping_add(12_345);
                let noise = (n % 997) as f32 / 997.0 - 0.5;
                noise + 10.0 * (TAU * 1651.0 * i as f64 / native_len as f64).cos() as f32
            })
            .collect();
        for bins in [89..211, 3986..4096] {
            let mut band = BandFft::new(Arc::new(
                BandFftPlan::new(native_len, short_len, bins.clone(), &mut planner).unwrap(),
            ));
            for valid in [native_len, native_len - 111, 37] {
                for cycles in [-1.25 / native_len as f64, 0.0, 0.37 / native_len as f64] {
                    let midpoint = Complex::from_polar(1.0, 0.36);
                    let expect = &full.forward(&samples[..valid], midpoint, cycles)[bins.clone()];
                    band.load(valid, |start, out| {
                        out.copy_from_slice(&samples[start..start + out.len()]);
                        Ok(())
                    })
                    .unwrap();
                    let got = band.forward_loaded(valid, midpoint, cycles).values;
                    for (&a, &b) in got.iter().zip(expect) {
                        assert!((a - b).norm() < 0.002 + b.norm() * 3e-6, "{a} != {b}");
                    }
                }
            }
        }
    }
}
