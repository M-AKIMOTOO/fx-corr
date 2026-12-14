// Define these before the modules so their diagnostics follow the same routing.
macro_rules! print {
    ($($arg:tt)*) => {{
        crate::runtime_log::detail(format_args!($($arg)*), false);
    }};
}

macro_rules! println {
    () => {{
        crate::runtime_log::detail(format_args!(""), true);
    }};
    ($($arg:tt)*) => {{
        crate::runtime_log::detail(format_args!($($arg)*), true);
    }};
}

macro_rules! eprintln {
    ($($arg:tt)*) => {{
        crate::runtime_log::stderr(format_args!($($arg)*));
    }};
}

macro_rules! statusln {
    ($($arg:tt)*) => {{
        crate::emit_stdout_fmt(format_args!($($arg)*), true);
    }};
}

mod acf;
mod affinity;
mod args;
mod atmosphere;
mod band_fft;
mod bandpass;
mod cor;
mod corr_kernel;
mod cpu_balance;
mod eop;
mod frame_jobs;
mod fringe;
mod geom;
mod ifile;
mod input_pipeline;
mod integration;
mod model_diag;
mod model_diag_output;
mod model_sweep;
mod multiband;
mod plot;
mod pulsar;
mod runtime_log;
mod utils;
mod xml;

use std::collections::{HashMap, HashSet};
use std::fs::{read_to_string, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

use clap::Parser;
use num_complex::Complex;
use rayon::prelude::*;

use acf::finalize_auto_spectrum;
use args::{
    parse_levels, parse_shuffle, resolve_per_antenna_config,
    resolve_per_antenna_config_with_defaults, resolve_weight, DEFAULT_SHUFFLE_IN,
};
use band_fft::{BandFftPlan, FftSpectrum};
use cor::{
    epoch_to_yyyydddhhmmss, unix_seconds_to_yyyydddhhmmss, CorHeaderConfig, CorStation, CorWriter,
};
use corr_kernel::{
    accumulate_chunk, accumulate_direct_acf_xcf, accumulate_direct_xcf, phase_to_f32,
    sum_direct_voltages,
};
use plot::{plot_multi_series_f64_x, plot_series_f64_x, plot_series_with_x, BLUE, GREEN, RED};
use pulsar::{FoldAccum, PulsarRuntime};
use utils::{
    build_decode_plan, decode_block_into_with_plan, BeamInverse, BeamInversePlan, DecodePlan,
    DynError, QuantizePlan, VoltageFft, VoltageFftPlan,
};

const DEFAULT_COARSE_DELAY_S: f64 = 0.0;
// GICO3-compatible one-sided spectrum normalization factor:
// .cor stores only positive-frequency bins for real-input FFT outputs.
const COR_ONE_SIDED_POWER_FACTOR: f64 = 0.5;
fn emit_stdout_fmt(args: std::fmt::Arguments<'_>, newline: bool) {
    runtime_log::status(args, newline);
}

fn init_logs_for_yi_corr(run_mode: RunMode, args: &args::Args) -> Result<(), DynError> {
    if !matches!(run_mode, RunMode::Corr) {
        return Ok(());
    }
    let directory = args
        .cor_directory
        .as_ref()
        .ok_or("--cor-directory is required")?;
    let (info_path, stdout_path) = runtime_log::init(directory, args.stdout)?;
    statusln!("[log] info={} (ZIP/Deflate)", info_path.display());
    if let Some(path) = stdout_path {
        statusln!("[log] stdout={}", path.display());
    }
    for path in [&args.schedule, &args.multiband_schedule]
        .into_iter()
        .flatten()
    {
        println!(
            "# schedule XML: {}\n{}",
            path.display(),
            read_to_string(path)?
        );
    }
    Ok(())
}

fn carrier_phase_from_delay(f_hz: f64, tau_s: f64) -> Complex<f32> {
    if f_hz == 0.0 || tau_s == 0.0 {
        Complex::new(1.0_f32, 0.0_f32)
    } else {
        let two_pi = 2.0 * std::f64::consts::PI;
        let phase = -two_pi * f_hz * tau_s;
        // Reduce phase before f32 conversion to keep precision for large absolute delays.
        let wrapped = ((phase + std::f64::consts::PI).rem_euclid(two_pi)) - std::f64::consts::PI;
        Complex::from_polar(1.0_f32, wrapped as f32)
    }
}

fn delay_seconds_at_time(
    d_s: f64,
    r_sps: f64,
    a_sps2: f64,
    j_sps3: f64,
    s_sps4: f64,
    t_s: f64,
) -> f64 {
    let t2 = t_s * t_s;
    let t3 = t2 * t_s;
    let t4 = t2 * t2;
    d_s + r_sps * t_s + 0.5 * a_sps2 * t2 + (1.0 / 6.0) * j_sps3 * t3 + (1.0 / 24.0) * s_sps4 * t4
}

fn split_delay_to_integer_and_fractional(delay_seconds: f64, fs_hz: f64) -> (i64, f64) {
    let integer_samples = (delay_seconds * fs_hz).round() as i64;
    let fractional_seconds = delay_seconds - (integer_samples as f64 / fs_hz);
    (integer_samples, fractional_seconds)
}

fn display_whole_seconds(duration_s: f64) -> i64 {
    let nearest = duration_s.round();
    if (duration_s - nearest).abs() <= 1e-5 {
        nearest as i64
    } else {
        duration_s.floor() as i64
    }
}

fn synth_timing_sample_stride() -> usize {
    static STRIDE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *STRIDE.get_or_init(|| {
        std::env::var("YI_TIMING_SAMPLE_STRIDE")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|&v| v > 0)
            .unwrap_or(4096)
    })
}

#[derive(Clone, Copy)]
struct FftGrid {
    fft_len: usize,
    origin: usize,
    bins: usize,
    complex: bool,
}

fn build_fft_xml_grid_map(
    fft_len: usize,
    rotation_bins: isize,
    bins: usize,
    complex: bool,
) -> FftGrid {
    // The output grid never spans more than one native transform.
    debug_assert!(bins <= fft_len);
    FftGrid {
        fft_len,
        origin: (-(rotation_bins as i128)).rem_euclid(fft_len as i128) as usize,
        bins,
        complex,
    }
}

impl FftGrid {
    #[inline]
    fn index(&self, xml_bin: usize) -> usize {
        debug_assert!(xml_bin < self.bins);
        let index = self.origin + xml_bin;
        if index >= self.fft_len {
            index - self.fft_len
        } else {
            index
        }
    }
}

#[inline]
fn mapped_fft_bin(src: FftSpectrum<'_>, map: &FftGrid, xml_bin: usize) -> Complex<f32> {
    let index = map.index(xml_bin);
    // Complex fringe rotation breaks the symmetry of the two sidebands.
    if !map.complex && index > map.fft_len / 2 {
        src.bin(map.fft_len - index).conj()
    } else {
        src.bin(index)
    }
}

/// A contiguous range may neither wrap nor cross into a conjugated sideband.
fn contiguous_fft_src_start(map: &FftGrid, xml_start: usize, len: usize) -> Option<usize> {
    if len == 0 || xml_start.checked_add(len)? > map.bins {
        return None;
    }
    let first = map.index(xml_start);
    let end = if map.complex {
        map.fft_len
    } else {
        map.fft_len / 2 + 1
    };
    (first + len <= end).then_some(first)
}

#[cfg(test)]
mod correlation_hot_path_tests {
    use super::*;
    use crate::utils::quantise_frame;

    #[test]
    fn automatic_chunks_bound_input_and_keep_parallelism_for_long_ffts() {
        assert_eq!(auto_chunk_frames(20, 4096), 2048);
        assert_eq!(auto_chunk_frames(20, 65536), 160);
        assert_eq!(auto_chunk_frames(20, 524288), 32);
        assert_eq!(auto_chunk_frames(1, 1), 32768);
        assert_eq!(auto_chunk_frames(20, usize::MAX), 1);
    }

    #[test]
    fn compact_grid_matches_explicit_rotations_and_conjugation() {
        for len in [8, 15, 32] {
            let bins = len / 2 + 1;
            let data: Vec<_> = (0..len).map(|k| Complex::new(k as f32, 1.0)).collect();
            for complex in [false, true] {
                for rotation in -40..=40 {
                    let grid = build_fft_xml_grid_map(len, rotation, bins, complex);
                    let expected: Vec<_> = (0..bins)
                        .map(|i| {
                            let k = (i as isize - rotation).rem_euclid(len as isize) as usize;
                            if complex || k <= len / 2 {
                                data[k]
                            } else {
                                data[len - k].conj()
                            }
                        })
                        .collect();
                    for start in 0..bins {
                        assert_eq!(
                            mapped_fft_bin(FftSpectrum::full(&data), &grid, start),
                            expected[start]
                        );
                        for end in start + 1..=bins {
                            let direct = data
                                .windows(end - start)
                                .position(|w| w == &expected[start..end]);
                            assert_eq!(contiguous_fft_src_start(&grid, start, end - start), direct);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn clock_only_fringe_phase_follows_the_full_delay_across_read_anchors() {
        for sign in [-1.0, 1.0] {
            let cfg = DelayEvalConfig {
                fs: 1024.0,
                lo1_hz: 385.5,
                lo2_hz: 385.5,
                frame_dt: 0.25,
                clock2_delay_s: sign * 7.0 / 1024.0,
                clock2_rate_sps: sign / 1024.0,
                residual_on_ant2: sign > 0.0,
                fx_start_cumulative_seek: true,
                ..Default::default()
            };
            let full = sign * 7.625 / cfg.fs;
            for anchor in [4.0, 8.0] {
                let seek = sign * anchor / cfg.fs;
                let d = compute_frame_delay_entry(2.5, &cfg, seek);
                assert_eq!(d.full_rel_s, full);
                let signed_read = (d.int1 - d.int2) as f64 / cfg.fs + d.frac1 - d.frac2;
                assert_eq!(signed_read + seek, full);
                let expected = carrier_phase_from_delay(cfg.lo1_hz, full);
                assert!((d.fr_lo1 * d.fr_lo2.conj() - expected).norm() < 1e-6);
            }
        }
    }

    #[test]
    fn decoded_windows_match_full_decode_with_boundary_padding() {
        let maps: Vec<Vec<usize>> = vec![
            (0..32).collect(),
            (0..32).map(|i| i ^ 7).collect(),
            (0..32).map(|i| (5 * i + 7) % 32).collect(),
        ];
        for bits in [1, 2, 4, 8] {
            let levels: Vec<f64> = (0..1usize << bits).map(|i| i as f64 - 1.5).collect();
            for map in &maps {
                let plan = build_decode_plan(bits, map, &levels).unwrap();
                for raw_len in [0, 1, 3, 4, 19, 20, 40] {
                    let raw: Vec<u8> = (0..raw_len).map(|i| (i * 37 + 91) as u8).collect();
                    let mut padded = raw.clone();
                    padded.resize((raw_len + 3) / 4 * 4, 0);
                    for lsb in [false, true] {
                        for abs_start in [0, 1] {
                            let mut reference = vec![0.0; padded.len() * 8 / bits];
                            let n = reference.len();
                            decode_block_into_with_plan(
                                &padded,
                                n,
                                &plan,
                                &mut reference,
                                lsb,
                                abs_start % 2 != 0,
                            )
                            .unwrap();
                            let available = raw.len() * 8 / bits;
                            let mut scratch = DecodeWindowScratch::new();
                            let mut actual = vec![123.0; 32];
                            for frame in 0..4 {
                                for shift in [-40, -17, -1, 0, 1, 17, 40, 80] {
                                    decode_shifted_frame_from_chunk(
                                        &raw,
                                        abs_start,
                                        frame as i128 * 32,
                                        bits,
                                        32 / bits as u64,
                                        &plan,
                                        lsb,
                                        shift,
                                        &mut actual,
                                        &mut scratch,
                                    )
                                    .unwrap();
                                    for k in 0..32 {
                                        let index = (frame * 32 + k) as i64 - shift;
                                        let expected = if index >= 0 && index < available as i64 {
                                            reference[index as usize]
                                        } else {
                                            0.0
                                        };
                                        assert_eq!(actual[k].to_bits(), expected.to_bits(),
                                            "bits={bits} raw={raw_len} frame={frame} shift={shift} k={k}");
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn contiguous_grid_map_detects_direct_and_wrapped_ranges() {
        let direct = build_fft_xml_grid_map(16, -2, 9, false);
        assert_eq!(contiguous_fft_src_start(&direct, 1, 5), Some(3));

        let wrapped = build_fft_xml_grid_map(16, 1, 9, false);
        assert_eq!(contiguous_fft_src_start(&wrapped, 0, 5), None);
        assert_eq!(contiguous_fft_src_start(&wrapped, 1, 5), Some(0));

        let complex = build_fft_xml_grid_map(16, 2, 9, true);
        assert_eq!(contiguous_fft_src_start(&complex, 0, 2), Some(14));
        assert_eq!(contiguous_fft_src_start(&complex, 0, 3), None);
    }

    #[test]
    fn direct_accumulator_is_bit_identical_to_mapped_loop() {
        let spectrum1 = vec![
            Complex::new(1.0, -0.5),
            Complex::new(-2.0, 0.25),
            Complex::new(0.75, 1.5),
            Complex::new(-0.125, -3.0),
        ];
        let spectrum2 = vec![
            Complex::new(-0.25, 2.0),
            Complex::new(1.5, -1.0),
            Complex::new(-0.5, -0.75),
            Complex::new(2.25, 0.125),
        ];
        let map = build_fft_xml_grid_map(8, 0, spectrum1.len(), false);
        let fr_mix = Complex::from_polar(1.0_f32, 0.37);
        let phase0 = Complex::from_polar(1.0_f64, -0.21);
        let phase_step = Complex::from_polar(1.0_f64, 0.013);

        let mut direct11 = vec![0.0; spectrum1.len()];
        let mut direct12 = vec![Complex::new(0.0, 0.0); spectrum1.len()];
        let mut direct22 = vec![0.0; spectrum1.len()];
        accumulate_direct_acf_xcf(
            &spectrum1,
            &spectrum2,
            &mut direct11,
            &mut direct12,
            &mut direct22,
            fr_mix,
            phase0,
            phase_step,
        );

        let mut mapped11 = vec![0.0; spectrum1.len()];
        let mut mapped12 = vec![Complex::new(0.0, 0.0); spectrum1.len()];
        let mut mapped22 = vec![0.0; spectrum1.len()];
        let mut phase_corr = phase0;
        for k in 0..spectrum1.len() {
            let z1 = mapped_fft_bin(FftSpectrum::full(&spectrum1), &map, k);
            let z2 = mapped_fft_bin(FftSpectrum::full(&spectrum2), &map, k);
            mapped11[k] += z1.norm_sqr() as f64;
            mapped22[k] += z2.norm_sqr() as f64;
            let raw_xcf = z1 * z2.conj();
            let value = raw_xcf * fr_mix * phase_to_f32(phase_corr);
            mapped12[k] += Complex::new(value.re as f64, value.im as f64);
            phase_corr *= phase_step;
        }

        assert_eq!(direct11, mapped11);
        assert_eq!(direct12, mapped12);
        assert_eq!(direct22, mapped22);
    }

    #[test]
    fn beam_weights_preserve_ratio_and_output_noise_power() {
        let (w1, w2, scale) = normalized_beam_weights(2.0, 1.0, 1.25, 1.25, 1.25).unwrap();
        assert!((w1 / w2 - 2.0).abs() < 1.0e-12);
        assert!(scale > 0.0);
        let power = w1 * w1 * 1.25 + w2 * w2 * 1.25;
        assert!((power - 1.25).abs() < 1.0e-12);

        let (tiny1, tiny2, _) = normalized_beam_weights(2.0e-6, 1.0e-6, 1.25, 1.25, 1.25).unwrap();
        assert!((tiny1 - w1).abs() < 1.0e-12);
        assert!((tiny2 - w2).abs() < 1.0e-12);
    }

    #[test]
    fn vsrec_phased_raw_round_trips_through_decoder() {
        let levels = vec![-1.5, -0.5, 0.5, 1.5];
        let samples = vec![
            -1.5_f32, -0.5, 0.5, 1.5, 1.5, 0.5, -0.5, -1.5, -1.5, 0.5, -0.5, 1.5, 0.5, -1.5, 1.5,
            -0.5,
        ];
        let vsrec = parse_shuffle(
            "24,25,26,27,28,29,30,31,16,17,18,19,20,21,22,23,8,9,10,11,12,13,14,15,0,1,2,3,4,5,6,7",
        )
        .unwrap();
        let mut packed = Vec::new();
        quantise_frame(&samples, 2, &levels, &vsrec, &mut packed).unwrap();
        assert_eq!(packed.len(), 4);

        let plan = build_decode_plan(2, &vsrec, &levels).unwrap();
        let mut decoded = vec![0.0_f32; samples.len()];
        decode_block_into_with_plan(&packed, samples.len(), &plan, &mut decoded, false, false)
            .unwrap();
        assert_eq!(decoded, samples);

        // LSB input is normalized to USB internally by negating odd samples.
        // Applying the same involution before output packing must reproduce
        // the original native VSREC bytes exactly.
        let mut internal_usb = vec![0.0_f32; samples.len()];
        decode_block_into_with_plan(
            &packed,
            samples.len(),
            &plan,
            &mut internal_usb,
            true,
            false,
        )
        .unwrap();
        for odd in internal_usb.iter_mut().skip(1).step_by(2) {
            *odd = -*odd;
        }
        let mut restored = Vec::new();
        quantise_frame(&internal_usb, 2, &levels, &vsrec, &mut restored).unwrap();
        assert_eq!(restored, packed);
    }

    #[test]
    fn native_word_aligned_seek_preserves_vsrec_sample_order() {
        let levels = vec![-1.5, -0.5, 0.5, 1.5];
        let vsrec = parse_shuffle(
            "24,25,26,27,28,29,30,31,16,17,18,19,20,21,22,23,8,9,10,11,12,13,14,15,0,1,2,3,4,5,6,7",
        )
        .unwrap();
        let samples = (0..64)
            .map(|i| levels[(i * 3 + i / 7) % levels.len()] as f32)
            .collect::<Vec<_>>();
        let mut packed = Vec::new();
        quantise_frame(&samples, 2, &levels, &vsrec, &mut packed).unwrap();

        let plan = build_decode_plan(2, &vsrec, &levels).unwrap();
        let mut decoded = vec![0.0_f32; 32];
        let mut scratch = DecodeWindowScratch::new();
        // Requested sample 13 is represented by a native-word read at sample
        // zero plus an integer delay shift. No physical bitstream repacking is
        // allowed before the VSREC word shuffle.
        decode_shifted_frame_from_chunk(
            &packed[..12],
            0,
            0,
            2,
            16,
            &plan,
            false,
            -13,
            &mut decoded,
            &mut scratch,
        )
        .unwrap();
        assert_eq!(decoded, samples[13..45]);
    }

    #[test]
    fn peak_delay_median_rejects_a_large_outlier() {
        let values = vec![0.25, 0.24, 99.0, 0.26, 0.25];
        assert_eq!(finite_median(values).unwrap(), 0.25);
        assert!((finite_median(vec![0.2, 0.4]).unwrap() - 0.3).abs() < 1.0e-15);
    }

    #[test]
    fn peak_delay_parser_reads_only_frinz_result_rows() {
        let row = "2025302070000 KL NRAO530 1.00 0.10 20.0 +1.0 0.01 -0.375 +0.002 1 2 3 4 5 6 51544.0 - False False";
        assert_eq!(peak_delay_from_output_line(row), Some(-0.375));
        let real_frinz_row = "2025/302 08:15:00 phasecal_merged NRAO530 10.00 1.10 735.7 -36.975 0.001506 -13.31266975 +0.000916 216.3 34.7 165.7 216.3 34.7 166.6 60977.3 - False False";
        assert_eq!(
            peak_delay_from_output_line(real_frinz_row),
            Some(-13.31266975)
        );
        assert_eq!(peak_delay_from_output_line("# header"), None);
    }

    #[test]
    fn frinz_outputs_convert_to_clock_polynomial_in_radians() {
        let fit = FrinzPhaseSolution {
            model: PhaseModel::Acceleration,
            c0_rad: std::f64::consts::TAU * 0.1,
            corrected_rate_hz: 1.0e-3,
            corrected_accel_hz_s: 2.0e-6,
        };
        let (delay, rate, accel) = frinz_phase_solution_to_clock(fit, 100.0e6).unwrap();
        assert!((delay - 1.0e-9).abs() < 1.0e-24);
        assert!((rate - 1.0e-11).abs() < 1.0e-26);
        assert!((accel - 2.0e-14).abs() < 1.0e-29);
    }
}

#[inline]
fn maybe_dump_xcf_debug(
    args_debug: bool,
    frame_global: usize,
    local_frame: usize,
    sector_idx: usize,
    output_grid: OutputGrid,
    bin: usize,
    raw_xcf: Complex<f32>,
    fr_mix: Complex<f32>,
    phase_corr: Complex<f32>,
    value: Complex<f32>,
    d: FrameDelayEntry,
    fs: f64,
) {
    if !args_debug || frame_global >= 40 {
        return;
    }
    let dbg_bin = std::env::var("YI_XCFDBG2_BIN")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or(69866);
    if bin != dbg_bin {
        return;
    }
    let v_fr = raw_xcf * fr_mix;
    let v_pc = raw_xcf * phase_corr;
    let grid_label = match output_grid {
        OutputGrid::Ant1 => "ant1",
        OutputGrid::Ant2 => "ant2",
    };
    eprintln!(
        "[xcfdbg2] grid={} frame={} sec={} local_frame={} bin={} raw_abs={:.9e} raw_ph={:+.3} fr_ph={:+.3} pc_ph={:+.3} all_ph={:+.3} fr_mix_ph={:+.3} phase_corr_ph={:+.3} int=({},{}) frac_sample=({:+.6},{:+.6}) tau_sample=({:+.6},{:+.6})",
        grid_label,
        frame_global,
        sector_idx,
        local_frame,
        bin,
        raw_xcf.norm(),
        raw_xcf.arg().to_degrees(),
        v_fr.arg().to_degrees(),
        v_pc.arg().to_degrees(),
        value.arg().to_degrees(),
        fr_mix.arg().to_degrees(),
        phase_corr.arg().to_degrees(),
        d.int1,
        d.int2,
        d.frac1 * fs,
        d.frac2 * fs,
        d.tau1_s * fs,
        d.tau2_s * fs,
    );
}

#[inline]
fn fft_peak_dbg_enabled() -> bool {
    matches!(
        std::env::var("YI_FFTPEAKDBG")
            .unwrap_or_else(|_| "0".to_string())
            .trim()
            .to_ascii_lowercase()
            .as_str(),
        "1" | "true" | "yes" | "on"
    )
}

#[inline]
fn fft_peak_dbg_max_frames() -> usize {
    std::env::var("YI_FFTPEAKDBG_MAX")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or(4)
}

#[inline]
fn fft_peak_dbg_range(default_start: usize, default_end: usize) -> (usize, usize) {
    if let Ok(v) = std::env::var("YI_FFTPEAKDBG_BINS") {
        let t = v.trim();
        if let Some((a, b)) = t.split_once(':') {
            if let (Ok(start), Ok(end)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                return (start, end.max(start + 1));
            }
        }
    }
    (default_start, default_end)
}

#[inline]
fn complex_peak_in_range(
    len: usize,
    start: usize,
    end: usize,
    bin: impl Fn(usize) -> Complex<f32>,
) -> Option<(usize, f64, f64)> {
    let end = end.min(len);
    let start = start.min(end);
    if start >= end {
        return None;
    }

    let mut best_i = start;
    let mut best_abs = -1.0_f64;

    for i in start..end {
        let z = bin(i);
        let a = ((z.re as f64) * (z.re as f64) + (z.im as f64) * (z.im as f64)).sqrt();
        if a > best_abs {
            best_abs = a;
            best_i = i;
        }
    }

    let z = bin(best_i);
    let phase_deg = (z.im as f64).atan2(z.re as f64).to_degrees();
    Some((best_i, best_abs, phase_deg))
}

#[inline]
fn acf_peak_dbg_enabled() -> bool {
    matches!(
        std::env::var("YI_ACFPEAKDBG")
            .unwrap_or_else(|_| "0".to_string())
            .trim()
            .to_ascii_lowercase()
            .as_str(),
        "1" | "true" | "yes" | "on"
    )
}

#[inline]
fn acf_peak_dbg_range(default_start: usize, default_end: usize) -> (usize, usize) {
    if let Ok(v) = std::env::var("YI_ACFPEAKDBG_BINS") {
        let t = v.trim();
        if let Some((a, b)) = t.split_once(':') {
            if let (Ok(start), Ok(end)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                return (start, end.max(start + 1));
            }
        }
    }
    (default_start, default_end)
}

#[inline]
fn real_peak_in_range(xs: &[f64], start: usize, end: usize) -> Option<(usize, f64)> {
    let end = end.min(xs.len());
    let start = start.min(end);
    if start >= end {
        return None;
    }

    let mut best_i = start;
    let mut best_v = f64::NEG_INFINITY;
    for k in start..end {
        if xs[k] > best_v {
            best_v = xs[k];
            best_i = k;
        }
    }

    Some((best_i, best_v))
}

#[inline]
fn print_acf_peak_dbg(sector_index: usize, ant_name: &str, acc: &[f64], rotation_bins: isize) {
    let (b0, b1) = acf_peak_dbg_range(69840, 69890);

    if let Some((pk, val)) = real_peak_in_range(acc, b0, b1) {
        eprintln!("[acfpeakdbg] sector={sector_index} ant={ant_name} bins={b0}:{b1} rot={rotation_bins} peak={pk} pow={val:.9e}");
    } else {
        eprintln!("[acfpeakdbg] sector={sector_index} ant={ant_name} bins={b0}:{b1} rot={rotation_bins} no_peak");
    }
}

fn print_fft_peak_dbg(
    tag: &str,
    frame_local: usize,
    ant_name: &str,
    raw: FftSpectrum<'_>,
    raw_positive_bins: usize,
    grid: &FftGrid,
    rotation_bins: isize,
) {
    let (b0, b1) = fft_peak_dbg_range(69840, 69890);

    let raw_peak = complex_peak_in_range(raw_positive_bins, b0, b1, |k| raw.bin(k));
    let grid_peak = complex_peak_in_range(grid.bins, b0, b1, |k| mapped_fft_bin(raw, grid, k));

    match (raw_peak, grid_peak) {
        (Some((ri, ra, rp)), Some((gi, ga, gp))) => {
            eprintln!(
                "[fftpeakdbg] tag={} frame={} ant={} bins={}:{} rot={} raw_peak={} raw_abs={:.9e} raw_ph={:+.3} grid_peak={} grid_abs={:.9e} grid_ph={:+.3}",
                tag,
                frame_local,
                ant_name,
                b0,
                b1,
                rotation_bins,
                ri,
                ra,
                rp,
                gi,
                ga,
                gp,
            );
        }
        _ => {
            eprintln!(
                "[fftpeakdbg] tag={} frame={} ant={} bins={}:{} rot={} no_peak",
                tag, frame_local, ant_name, b0, b1, rotation_bins,
            );
        }
    }
}

#[inline]
fn ant_lsb_override(original: bool, var: &str) -> bool {
    match std::env::var(var)
        .unwrap_or_else(|_| "".to_string())
        .trim()
        .to_ascii_lowercase()
        .as_str()
    {
        "0" | "false" | "off" | "usb" => false,
        "1" | "true" | "on" | "lsb" => true,
        _ => original,
    }
}

fn fx_integer_delay_enabled() -> bool {
    // Production default: ON.
    //
    // yi-corr uses the same FX delay-correction path for short baselines,
    // long VLBI baselines, continuum sources, and maser sources.
    //
    // Normal path:
    //   integer sample delay -> raw/decode FFT-window shift
    //   fractional delay     -> frequency-domain phase slope
    //
    // Set YI_FX_INT_DELAY=0/false/no/off only when intentionally reproducing
    // the old legacy behavior for debugging.
    std::env::var("YI_FX_INT_DELAY")
        .ok()
        .map(|v| {
            !matches!(
                v.trim().to_ascii_lowercase().as_str(),
                "" | "0" | "false" | "no" | "off" | "legacy"
            )
        })
        .unwrap_or(true)
}

fn fx_read_offset_samples() -> i64 {
    std::env::var("YI_FX_READ_OFFSET")
        .ok()
        .and_then(|v| v.trim().parse::<i64>().ok())
        .unwrap_or(0)
}

fn env_f64_override(name: &str, default: f64) -> Result<f64, DynError> {
    match std::env::var(name) {
        Ok(raw) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                Ok(default)
            } else {
                trimmed
                    .parse::<f64>()
                    .map_err(|e| format!("invalid {name}='{trimmed}': {e}").into())
            }
        }
        Err(_) => Ok(default),
    }
}

fn fx_delay_phase_offset_samples() -> f64 {
    std::env::var("YI_FX_DELAY_PHASE_OFFSET")
        .ok()
        .and_then(|v| v.trim().parse::<f64>().ok())
        .unwrap_or(0.0)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum FringeStopFreqMode {
    Low,
    Center,
    High,
    Obs,
    Baseband,
    SidebandEdge,
}

impl FringeStopFreqMode {
    fn from_env() -> Result<Self, DynError> {
        let raw = std::env::var("YI_FRINGE_STOP_FREQ_MODE").unwrap_or_else(|_| "low".to_string());
        match raw.trim().to_ascii_lowercase().as_str() {
            "" | "low" | "data-low" | "current" | "default" => Ok(Self::Low),
            "center" | "centre" | "data-center" => Ok(Self::Center),
            "high" | "data-high" => Ok(Self::High),
            "obs" | "obsfreq" | "xml" | "ref" | "reference" => Ok(Self::Obs),
            "baseband" | "zero" | "none" => Ok(Self::Baseband),
            "sideband-edge" | "sb-edge" => Ok(Self::SidebandEdge),
            other => Err(format!(
                "invalid YI_FRINGE_STOP_FREQ_MODE='{other}' (use low, center, high, obs, baseband, or sideband-edge)"
            )
            .into()),
        }
    }

    fn label(self) -> &'static str {
        match self {
            Self::Low => "low",
            Self::Center => "center",
            Self::High => "high",
            Self::Obs => "obsfreq",
            Self::Baseband => "baseband",
            Self::SidebandEdge => "sideband-edge",
        }
    }

    fn carrier_mhz(self, data_low_mhz: f64, bw_mhz: f64, obs_mhz: f64, is_lsb: bool) -> f64 {
        match self {
            Self::Low => data_low_mhz,
            Self::Center => data_low_mhz + 0.5 * bw_mhz,
            Self::High => data_low_mhz + bw_mhz,
            Self::Obs => obs_mhz,
            Self::Baseband => 0.0,
            Self::SidebandEdge => {
                if is_lsb {
                    data_low_mhz + bw_mhz
                } else {
                    data_low_mhz
                }
            }
        }
    }
}

fn xcf_phase_start_and_step(
    df_hz: f64,
    phase_delay1_s: f64,
    phase_delay2_s: f64,
    start_bin1: f64,
    start_bin2: f64,
) -> (Complex<f64>, Complex<f64>) {
    // Equivalent to rotating s1/s2 spectra independently and then forming
    // s1 * conj(s2).
    //
    // Apply the residual sub-sample delay left after integer sample tracking.
    // The large read-align component is already represented by the decoded
    // sample window and must not be applied again as a baseband phase slope.
    let two_pi_df = -2.0_f64 * std::f64::consts::PI * df_hz;
    let step1 = two_pi_df * phase_delay1_s;
    let step2 = two_pi_df * phase_delay2_s;
    let phase_start_angle = step1 * start_bin1 - step2 * start_bin2;
    let phase_step_angle = step1 - step2;
    let phase_start = Complex::from_polar(1.0_f64, phase_start_angle);
    let phase_step = Complex::from_polar(1.0_f64, phase_step_angle);
    (phase_start, phase_step)
}

#[derive(Clone, Copy, Default)]
struct FrameDelayEntry {
    t_mid_s: f64,
    full_rel_s: f64,
    residual_s: f64,
    tau1_s: f64,
    tau2_s: f64,
    int1: i64,
    int2: i64,
    frac1: f64,
    frac2: f64,
    fr_lo1: Complex<f32>,
    fr_lo2: Complex<f32>,
    ionosphere_s_hz2: f64,
}

#[derive(Clone, Copy)]
struct GeomDelaySample {
    delay_s: f64,
    rate_sps: f64,
    accel_sps2: f64,
    jerk_sps3: f64,
    snap_sps4: f64,
}

#[derive(Clone, Default)]
struct DelayEvalConfig {
    frame_dt: f64,
    model_time_offset_s: f64,
    fs: f64,
    native_fs: [f64; 2],
    time_offset_s: f64,
    geom_delay_table_1s: Option<Arc<[GeomDelaySample]>>,
    atmosphere_table_1s: Option<Arc<[atmosphere::AtmosphereKnot]>>,
    ionosphere_reference_hz: f64,
    geom_poly_order: u8,
    coarse_delay_s: f64,
    delay_user_samples: f64,
    extra_delay_rate_sps: f64,
    extra_delay_accel_sps2: f64,
    clock1_delay_s: f64,
    clock1_rate_sps: f64,
    clock1_accel_sps2: f64,
    clock1_jerk_sps3: f64,
    clock1_snap_sps4: f64,
    clock2_delay_s: f64,
    clock2_rate_sps: f64,
    clock2_accel_sps2: f64,
    clock2_jerk_sps3: f64,
    clock2_snap_sps4: f64,
    d_seek: f64,
    residual_on_ant2: bool,
    // Opt-in experiment: use process-start read alignment and update the
    // time-domain integer delay cumulatively whenever the residual exceeds
    // one sample.  Default is false to preserve the stable fixed-process
    // midpoint read-align behavior.
    fx_start_cumulative_seek: bool,
    lo1_hz: f64,
    lo2_hz: f64,
    fx_integer_delay: bool,
}

impl DelayEvalConfig {
    fn input_fs(&self, index: usize) -> f64 {
        if self.native_fs[index] > 0.0 {
            self.native_fs[index]
        } else {
            self.fs
        }
    }
}

fn compute_frame_delay_entry(
    midpoint_frames: f64,
    cfg: &DelayEvalConfig,
    d_seek_s: f64,
) -> FrameDelayEntry {
    let (t_mid, full_rel_s, ionosphere_s_hz2) = baseline_delay_at_frame_time(midpoint_frames, cfg);
    let residual_s = full_rel_s - d_seek_s;
    let tracked = usize::from(cfg.residual_on_ant2);
    let sign = [1.0, -1.0][tracked];
    let mut tau = [0.0; 2];
    tau[tracked] = sign * residual_s;
    // Positive integer delay reads earlier input samples. The read and
    // fractional phase slope must add up to the signed station delay.
    let mut integer = [0; 2];
    let mut fractional = tau;
    if cfg.fx_integer_delay || cfg.fx_start_cumulative_seek || cfg.geom_delay_table_1s.is_none() {
        (integer[tracked], fractional[tracked]) =
            split_delay_to_integer_and_fractional(tau[tracked], cfg.input_fs(tracked));
    }
    let mut carrier = [Complex::new(1.0, 0.0); 2];
    carrier[tracked] =
        carrier_phase_from_delay([cfg.lo1_hz, cfg.lo2_hz][tracked], sign * full_rel_s);
    FrameDelayEntry {
        t_mid_s: t_mid,
        full_rel_s,
        residual_s,
        tau1_s: tau[0],
        tau2_s: tau[1],
        int1: integer[0],
        int2: integer[1],
        frac1: fractional[0],
        frac2: fractional[1],
        fr_lo1: carrier[0],
        fr_lo2: carrier[1],
        ionosphere_s_hz2,
    }
}

// Continuous model before integer read alignment or carrier phase wrapping.
fn baseline_delay_at_frame_time(frame_time: f64, cfg: &DelayEvalConfig) -> (f64, f64, f64) {
    let t_mid_local = frame_time * cfg.frame_dt + cfg.model_time_offset_s;
    let t_mid = t_mid_local + cfg.time_offset_s;
    let atmospheric = cfg
        .atmosphere_table_1s
        .as_deref()
        .map(|table| atmosphere::interpolate_table(table, t_mid_local))
        .unwrap_or_default();
    let atmosphere_group_s = atmospheric.troposphere_delay_s
        + if atmospheric.ionosphere_s_hz2 == 0.0 {
            0.0
        } else {
            atmosphere::ionosphere_group_delay(
                atmospheric.ionosphere_s_hz2,
                cfg.ionosphere_reference_hz,
            )
        };
    let gd_t = if let Some(gd_table) = cfg.geom_delay_table_1s.as_deref() {
        let sec_idx = t_mid_local.floor().max(0.0) as usize;
        let i0 = sec_idx.min(gd_table.len().saturating_sub(1));
        let dt = t_mid_local - i0 as f64;
        let gd0 = gd_table[i0];
        let dt2 = dt * dt;
        let dt3 = dt2 * dt;
        let dt4 = dt2 * dt2;
        gd0.delay_s
            + gd0.rate_sps * dt
            + if cfg.geom_poly_order >= 2 {
                0.5 * gd0.accel_sps2 * dt2
            } else {
                0.0
            }
            + if cfg.geom_poly_order >= 3 {
                (1.0 / 6.0) * gd0.jerk_sps3 * dt3
            } else {
                0.0
            }
            + if cfg.geom_poly_order >= 4 {
                (1.0 / 24.0) * gd0.snap_sps4 * dt4
            } else {
                0.0
            }
    } else {
        0.0
    };
    let model_delay = gd_t
        + atmosphere_group_s
        + cfg.coarse_delay_s
        + cfg.delay_user_samples / cfg.fs
        + cfg.extra_delay_rate_sps * t_mid
        + 0.5 * cfg.extra_delay_accel_sps2 * t_mid * t_mid;
    let clock1 = delay_seconds_at_time(
        cfg.clock1_delay_s,
        cfg.clock1_rate_sps,
        cfg.clock1_accel_sps2,
        cfg.clock1_jerk_sps3,
        cfg.clock1_snap_sps4,
        t_mid,
    );
    let clock2 = delay_seconds_at_time(
        cfg.clock2_delay_s,
        cfg.clock2_rate_sps,
        cfg.clock2_accel_sps2,
        cfg.clock2_jerk_sps3,
        cfg.clock2_snap_sps4,
        t_mid,
    );
    (
        t_mid,
        model_delay + (clock2 - clock1),
        atmospheric.ionosphere_s_hz2,
    )
}

fn print_delay_debug_samples(
    label: &str,
    start_frame: usize,
    frame_delays: &[FrameDelayEntry],
    fs: f64,
) {
    if frame_delays.is_empty() {
        return;
    }

    // Print a compact diagnostic set:
    //   - start / middle / end of this sector
    //   - the first frame of each UTC elapsed second covered by this sector
    //   - the frames immediately around any integer-delay transition
    // This is much lighter than dumping every FFT frame, but it catches the
    // ±0.5 sample boundary where round(delay*fs) changes d.int1/d.int2.
    let mut sample_indices = Vec::<usize>::new();
    let mut push_idx = |idx: usize| {
        if idx < frame_delays.len() {
            sample_indices.push(idx);
        }
    };

    push_idx(0);
    push_idx(frame_delays.len() / 2);
    push_idx(frame_delays.len() - 1);

    let mut last_whole_sec: Option<i64> = None;
    for (i, d) in frame_delays.iter().enumerate() {
        let whole_sec = d.t_mid_s.floor() as i64;
        if last_whole_sec != Some(whole_sec) {
            push_idx(i);
            last_whole_sec = Some(whole_sec);
        }

        if i > 0 {
            let p = frame_delays[i - 1];
            if d.int1 != p.int1 || d.int2 != p.int2 {
                push_idx(i - 1);
                push_idx(i);
                push_idx(i + 1);
            }
        }
    }

    sample_indices.sort_unstable();
    sample_indices.dedup();
    println!(
        "[debug] {label}: frames={} start_frame={} sampled={}",
        frame_delays.len(),
        start_frame,
        sample_indices.len()
    );
    for i in sample_indices {
        let d = frame_delays[i];
        println!(
            "[debug]   frame={} t_mid={:.9e} full_rel={:.9} residual={:.9} tau1={:.9} tau2={:.9} int=({},{}) frac=({:.9},{:.9}) sample",
            start_frame + i,
            d.t_mid_s,
            d.full_rel_s * fs,
            d.residual_s * fs,
            d.tau1_s * fs,
            d.tau2_s * fs,
            d.int1,
            d.int2,
            d.frac1 * fs,
            d.frac2 * fs
        );
    }
}

#[derive(Clone, Copy, Debug)]
enum OutputGrid {
    Ant1,
    Ant2,
}

#[derive(Clone, Copy, Debug)]
enum RunMode {
    PhasedArray,
    Corr,
}

impl RunMode {
    fn label(self) -> &'static str {
        match self {
            RunMode::PhasedArray => "yi-phasedarray",
            RunMode::Corr => "yi-corr",
        }
    }
}

fn detect_run_mode_from_argv0() -> RunMode {
    let stem = std::env::args()
        .next()
        .and_then(|p| {
            PathBuf::from(p)
                .file_stem()
                .map(|s| s.to_string_lossy().to_string())
        })
        .unwrap_or_default()
        .to_ascii_lowercase();
    match stem.as_str() {
        "yi_phasedarray" | "yi-phasedarray" => RunMode::PhasedArray,
        "yi-corr" | "yi_corr" => RunMode::Corr,
        s if s.starts_with("yi-corr-v") => RunMode::Corr,
        _ => RunMode::Corr,
    }
}

fn build_logical_cpus() -> Option<usize> {
    option_env!("YI_BUILD_LOGICAL_CPUS")
        .and_then(|v| v.parse::<usize>().ok())
        .filter(|&v| v > 0)
}

fn runtime_physical_cores() -> Option<usize> {
    let available = core_affinity::get_core_ids()?;
    let mut physical = HashSet::<(usize, usize)>::new();
    for cpu in available {
        let topology = PathBuf::from(format!("/sys/devices/system/cpu/cpu{}/topology", cpu.id));
        let package = read_to_string(topology.join("physical_package_id"))
            .ok()?
            .trim()
            .parse::<usize>()
            .ok()?;
        let core = read_to_string(topology.join("core_id"))
            .ok()?
            .trim()
            .parse::<usize>()
            .ok()?;
        physical.insert((package, core));
    }
    (!physical.is_empty()).then_some(physical.len())
}

fn build_l3_cache_bytes() -> Option<u64> {
    option_env!("YI_BUILD_L3_CACHE_BYTES")
        .and_then(|v| v.parse::<u64>().ok())
        .filter(|&v| v > 0)
}

fn auto_chunk_frames(cpu_threads: usize, bytes_per_frame_pair: usize) -> usize {
    // Keep enough jobs for long FFTs without making every reader slot large.
    let bytes = bytes_per_frame_pair.max(1);
    let target = 8 * 1024 * 1024 / bytes;
    let limit = (16 * 1024 * 1024 / bytes).clamp(1, 32768);
    target.max(cpu_threads.saturating_mul(8)).min(limit)
}

fn auto_pipeline_depth(_cpu_threads: usize) -> usize {
    2
}

fn parse_ifile_cached(path: &PathBuf) -> Result<Arc<ifile::IFileData>, DynError> {
    static IF_CACHE: OnceLock<Mutex<HashMap<PathBuf, Arc<ifile::IFileData>>>> = OnceLock::new();
    let cache = IF_CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Ok(guard) = cache.lock() {
        if let Some(found) = guard.get(path) {
            return Ok(Arc::clone(found));
        }
    }
    let parsed = Arc::new(ifile::parse_ifile(path)?);
    let mut guard = cache
        .lock()
        .map_err(|_| std::io::Error::other("ifile cache lock poisoned while inserting"))?;
    guard.insert(path.clone(), Arc::clone(&parsed));
    Ok(parsed)
}

fn parse_schedule_args(
    args: &args::Args,
    index: Option<usize>,
) -> Result<Arc<ifile::IFileData>, DynError> {
    if let Some(text) = args.schedule_xml.as_ref() {
        let mut parsed = xml::parse_xml_schedule_text(text, index)?;
        xml::resolve_atmosphere_file(
            &mut parsed.atmosphere,
            args.schedule.as_deref().ok_or("missing schedule")?,
        )?;
        Ok(Arc::new(parsed))
    } else if let Some(index) = index {
        Ok(Arc::new(ifile::parse_ifile_for_process(
            args.schedule.as_ref().ok_or("missing schedule")?,
            Some(index),
        )?))
    } else {
        parse_ifile_cached(args.schedule.as_ref().ok_or("missing schedule")?)
    }
}

#[derive(Clone, Copy, Debug)]
struct BandAlignment {
    shift_bins: isize,
    a1s: usize,
    a1e: usize,
    a2s: usize,
}

fn compute_band_alignment(
    fft: usize,
    fs: f64,
    c1: f64,
    c2: f64,
    bw1: f64,
    bw2: f64,
) -> Result<BandAlignment, DynError> {
    let df = fs / fft as f64;
    let h = fft / 2 + 1;
    let lim = if fft % 2 == 0 { h - 1 } else { h };
    let v1 = (((bw1 * 1e6) / df).floor() as usize)
        .saturating_add(1)
        .min(lim);
    let v2 = (((bw2 * 1e6) / df).floor() as usize)
        .saturating_add(1)
        .min(lim);
    let sr = (c1 * 1e6 - c2 * 1e6) / df;
    if !sr.is_finite() || sr.round() <= -(v1 as f64) || sr.round() >= v2 as f64 {
        return Err("No band overlap".into());
    }
    let sb = sr.round() as isize;
    let a1s = 0isize.max(-sb) as usize;
    let a1e = (v1 as isize).min(v2 as isize - sb) as usize;
    if a1e <= a1s {
        return Err("No band overlap".into());
    }
    Ok(BandAlignment {
        shift_bins: sb,
        a1s,
        a1e,
        a2s: (a1s as isize + sb) as usize,
    })
}

fn format_bit_codes(b: usize) -> String {
    if b == 0 {
        "n/a".into()
    } else {
        (0..(1 << b).min(1024))
            .map(|c| format!("{c:0b$b}", b = b))
            .collect::<Vec<_>>()
            .join(" ")
    }
}
fn format_level_map(b: usize, l: &[f64]) -> String {
    if b == 0 {
        "n/a".into()
    } else {
        (0..(1 << b).min(l.len()))
            .map(|c| format!("{c:0b$b}->{:.1}", l[c], b = b))
            .collect::<Vec<_>>()
            .join(", ")
    }
}
fn format_shuffle_compact(values: &[usize]) -> String {
    values
        .iter()
        .map(|v| v.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn quantization_mean_power(levels: &[f64], label: &str) -> Result<f64, DynError> {
    if levels.is_empty() {
        return Err(format!("{label} levels are empty").into());
    }
    let p = levels.iter().map(|v| v * v).sum::<f64>() / levels.len() as f64;
    if !p.is_finite() || p <= 0.0 {
        return Err(format!("{label} mean-square level is invalid: {p}").into());
    }
    Ok(p)
}

fn normalized_beam_weights(
    weight1: f64,
    weight2: f64,
    input_power1: f64,
    input_power2: f64,
    output_power: f64,
) -> Result<(f64, f64, f64), DynError> {
    if !weight1.is_finite() || !weight2.is_finite() || weight1 <= 0.0 || weight2 <= 0.0 {
        return Err("phased-array weights must be positive finite values".into());
    }
    if !input_power1.is_finite()
        || !input_power2.is_finite()
        || !output_power.is_finite()
        || input_power1 <= 0.0
        || input_power2 <= 0.0
        || output_power <= 0.0
    {
        return Err("phased-array quantizer powers must be positive finite values".into());
    }
    let unscaled_power = weight1 * weight1 * input_power1 + weight2 * weight2 * input_power2;
    let voltage_scale = (output_power / unscaled_power).sqrt();
    Ok((
        weight1 * voltage_scale,
        weight2 * voltage_scale,
        voltage_scale,
    ))
}

fn normalize_level_args(
    level_args: &[String],
    bit1: usize,
    bit2: usize,
) -> Result<Vec<String>, DynError> {
    if level_args.is_empty() {
        return Ok(level_args.to_vec());
    }
    if level_args
        .iter()
        .any(|v| v.contains("ant1:") || v.contains("ant2:"))
    {
        return Ok(level_args.to_vec());
    }
    if bit1 != bit2 {
        return Ok(level_args.to_vec());
    }
    let expected = 1usize << bit1;
    let all_numeric = level_args.iter().all(|v| v.parse::<f64>().is_ok());
    if all_numeric {
        if level_args.len() != expected {
            return Err(format!(
                "--level without ant1:/ant2: must provide exactly {expected} values for --bin {bit1}"
            )
            .into());
        }
        return Ok(vec![level_args.join(",")]);
    }
    Ok(level_args.to_vec())
}

fn normalize_shuffle_args(shuffle_args: &[String]) -> Result<Vec<String>, DynError> {
    if shuffle_args.is_empty() {
        return Ok(shuffle_args.to_vec());
    }
    if shuffle_args
        .iter()
        .any(|v| v.contains("ant1:") || v.contains("ant2:"))
    {
        return Ok(shuffle_args.to_vec());
    }
    let all_numeric = shuffle_args.iter().all(|v| v.parse::<usize>().is_ok());
    if all_numeric {
        if shuffle_args.len() != 32 {
            return Err("--shuffle without ant1:/ant2: must provide exactly 32 values".into());
        }
        return Ok(vec![shuffle_args.join(",")]);
    }
    Ok(shuffle_args.to_vec())
}

fn sample_to_total_bits(sample_offset: u64, bits_per_sample: usize) -> Result<u64, DynError> {
    if bits_per_sample == 0 {
        return Err("bits_per_sample must be >= 1".into());
    }
    sample_offset
        .checked_mul(bits_per_sample as u64)
        .ok_or("sample offset overflow while converting to bit offset".into())
}

fn div_floor_i128(v: i128, d: i128) -> i128 {
    let q = v / d;
    let r = v % d;
    if r != 0 && ((r > 0) != (d > 0)) {
        q - 1
    } else {
        q
    }
}

struct DecodeWindowScratch {
    raw: Vec<u8>,
    samples: Vec<f32>,
}

impl DecodeWindowScratch {
    fn new() -> Self {
        Self {
            raw: Vec::new(),
            samples: Vec::new(),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decode_shifted_frame_from_chunk(
    raw_chunk: &[u8],
    chunk_abs_start_sample: u64,
    window_start: i128,
    bit: usize,
    samples_per_word: u64,
    plan: &DecodePlan,
    lsb_to_usb: bool,
    int_shift: i64,
    out: &mut [f32],
    scratch: &mut DecodeWindowScratch,
) -> Result<(), DynError> {
    let chunk_samples = (raw_chunk.len() * 8 / bit) as i128;
    let needed_start = window_start - int_shift as i128;
    let needed_end = needed_start + out.len() as i128;
    let copy_start = needed_start.max(0);
    let copy_end = needed_end.min(chunk_samples);
    if copy_end <= copy_start {
        out.fill(0.0);
        return Ok(());
    }

    let out_start = (copy_start - needed_start) as usize;
    let copy_len = (copy_end - copy_start) as usize;
    let spw = samples_per_word as i128;
    let aligned_start = div_floor_i128(copy_start, spw) * spw;
    let offset_in_decoded = (copy_start - aligned_start) as usize;
    let decode_samples_needed = offset_in_decoded + copy_len;
    let decode_samples = ((decode_samples_needed as u64 + samples_per_word - 1) / samples_per_word
        * samples_per_word) as usize;
    let raw_byte_start = (aligned_start as usize * bit) / 8;
    let raw_bytes_needed = (decode_samples * bit + 7) / 8;

    // Interior windows can borrow the reader's packed data directly.
    let raw = if raw_byte_start + raw_bytes_needed <= raw_chunk.len() {
        &raw_chunk[raw_byte_start..raw_byte_start + raw_bytes_needed]
    } else {
        scratch.raw.resize(raw_bytes_needed, 0);
        let available = raw_chunk
            .len()
            .saturating_sub(raw_byte_start)
            .min(raw_bytes_needed);
        scratch.raw[..available]
            .copy_from_slice(&raw_chunk[raw_byte_start..raw_byte_start + available]);
        scratch.raw[available..].fill(0);
        &scratch.raw
    };
    let aligned_abs = chunk_abs_start_sample as u128 + aligned_start as u128;
    let first_sample_odd = (aligned_abs & 1) != 0;
    if offset_in_decoded == 0
        && out_start == 0
        && decode_samples == out.len()
        && copy_len == out.len()
    {
        return decode_block_into_with_plan(raw, copy_len, plan, out, lsb_to_usb, first_sample_odd);
    }
    // Only unavailable boundary samples need clearing.
    out[..out_start].fill(0.0);
    out[out_start + copy_len..].fill(0.0);

    // Decode full physical words straight into the FFT input, even when the
    // integer delay starts inside a word. Only the two edge words need scratch.
    let word_samples = samples_per_word as usize;
    scratch.samples.resize(word_samples, 0.0);
    let dst = &mut out[out_start..out_start + copy_len];
    let mut written = 0;
    let mut raw_offset = 0;
    if offset_in_decoded != 0 {
        decode_block_into_with_plan(
            &raw[..4],
            word_samples,
            plan,
            &mut scratch.samples,
            lsb_to_usb,
            first_sample_odd,
        )?;
        written = (word_samples - offset_in_decoded).min(copy_len);
        dst[..written]
            .copy_from_slice(&scratch.samples[offset_in_decoded..offset_in_decoded + written]);
        raw_offset = 4;
    }
    let middle_samples = (copy_len - written) / word_samples * word_samples;
    let middle_bytes = middle_samples / word_samples * 4;
    if middle_samples != 0 {
        decode_block_into_with_plan(
            &raw[raw_offset..raw_offset + middle_bytes],
            middle_samples,
            plan,
            &mut dst[written..written + middle_samples],
            lsb_to_usb,
            first_sample_odd ^ ((raw_offset / 4 * word_samples) & 1 != 0),
        )?;
        written += middle_samples;
        raw_offset += middle_bytes;
    }
    if written < copy_len {
        decode_block_into_with_plan(
            &raw[raw_offset..raw_offset + 4],
            word_samples,
            plan,
            &mut scratch.samples,
            lsb_to_usb,
            first_sample_odd ^ ((raw_offset / 4 * word_samples) & 1 != 0),
        )?;
        dst[written..].copy_from_slice(&scratch.samples[..copy_len - written]);
    }
    Ok(())
}

fn read_with_padding(reader: &mut BufReader<File>, buf: &mut [u8]) -> Result<usize, DynError> {
    let mut total = 0;
    while total < buf.len() {
        match reader.read(&mut buf[total..]) {
            Ok(0) => {
                buf[total..].fill(0);
                return Ok(total);
            }
            Ok(n) => total += n,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        }
    }
    Ok(total)
}

struct PackedSampleReader {
    reader: BufReader<File>,
    bit_offset: u8,
    prev_byte: Option<u8>,
    next_start_byte: Option<u64>,
}

impl PackedSampleReader {
    fn open(path: &PathBuf, start_byte: u64, bit_offset: u8) -> Result<Self, DynError> {
        if bit_offset >= 8 {
            return Err("bit_offset must be in 0..8".into());
        }
        let f = File::open(path)?;
        advise_sequential_readahead(&f);
        let mut reader = BufReader::new(f);
        reader.seek(SeekFrom::Start(start_byte))?;
        let prev_byte = if bit_offset == 0 {
            None
        } else {
            let mut b = [0u8; 1];
            let _ = read_with_padding(&mut reader, &mut b)?;
            Some(b[0])
        };
        Ok(Self {
            reader,
            bit_offset,
            prev_byte,
            next_start_byte: Some(start_byte),
        })
    }

    fn seek_to(&mut self, start_byte: u64, bit_offset: u8) -> Result<(), DynError> {
        if bit_offset >= 8 {
            return Err("bit_offset must be in 0..8".into());
        }
        if self.next_start_byte == Some(start_byte) && self.bit_offset == bit_offset {
            return Ok(());
        }
        self.reader.seek(SeekFrom::Start(start_byte))?;
        self.bit_offset = bit_offset;
        self.prev_byte = if bit_offset == 0 {
            None
        } else {
            let mut b = [0u8; 1];
            let _ = read_with_padding(&mut self.reader, &mut b)?;
            Some(b[0])
        };
        self.next_start_byte = Some(start_byte);
        Ok(())
    }

    fn read_packed_with_padding(&mut self, out: &mut [u8]) -> Result<usize, DynError> {
        if self.bit_offset == 0 {
            let bytes_read = read_with_padding(&mut self.reader, out)?;
            if let Some(next) = self.next_start_byte.as_mut() {
                *next += out.len() as u64;
            }
            return Ok(bytes_read);
        }
        let bytes_read = read_with_padding(&mut self.reader, out)?;
        let shift = self.bit_offset;
        let mut prev = self.prev_byte.unwrap_or(0);
        for dst in out.iter_mut() {
            let next = *dst;
            *dst = (prev >> shift) | (next << (8 - shift));
            prev = next;
        }
        self.prev_byte = Some(prev);
        if let Some(next) = self.next_start_byte.as_mut() {
            *next += out.len() as u64;
        }
        Ok(bytes_read)
    }
}

#[cfg(any(target_os = "linux", target_os = "android"))]
fn advise_sequential_readahead(file: &File) {
    use std::os::fd::AsRawFd;
    let fd = file.as_raw_fd();
    unsafe {
        let _ = libc::posix_fadvise(fd, 0, 0, libc::POSIX_FADV_SEQUENTIAL);
    }
}

#[cfg(not(any(target_os = "linux", target_os = "android")))]
fn advise_sequential_readahead(_file: &File) {}

#[derive(Debug)]
struct InputFilesNotFound;

impl std::fmt::Display for InputFilesNotFound {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Input files not found")
    }
}

impl std::error::Error for InputFilesNotFound {}

fn find_station_input_file(data_dir: &Path, station: &str, tag: &str) -> Option<PathBuf> {
    ["raw", "vdif"].into_iter().find_map(|extension| {
        let path = data_dir.join(format!("{station}_{tag}.{extension}"));
        path.is_file().then_some(path)
    })
}

fn phased_input_metadata(path: &Path) -> Result<Option<String>, DynError> {
    if path.extension().and_then(|s| s.to_str()) != Some("raw") {
        return Ok(None);
    }
    let sidecar = path.with_extension("raw.meta");
    match read_to_string(&sidecar) {
        Ok(s) => Ok((meta_value(&s, "format") == Some("yi-phasedarray-raw-v1")).then_some(s)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("{}: {e}", sidecar.display()).into()),
    }
}

/// The virtual station keeps its reference clock and position, but the bytes
/// and LO belong to the recorder identified in the sidecar.
fn use_phased_recording_format(
    args: &mut args::Args,
    prefix: &str,
    meta: &str,
    override_cli: bool,
) -> Result<(), DynError> {
    if !args.level.is_empty() && args.level.iter().all(|s| s.parse::<f64>().is_ok()) {
        args.level = vec![args.level.join(",")];
    }
    args.shuffle_in = normalize_shuffle_args(&args.shuffle_in)?;
    for (option, key) in [
        (&mut args.bin, "bit"),
        (&mut args.level, "level"),
        (&mut args.shuffle_in, "shuffle_external"),
        (&mut args.sideband, "sideband"),
        (&mut args.rotation, "rotation_hz"),
    ] {
        let value =
            meta_value(meta, key).ok_or_else(|| format!("phased metadata is missing {key}"))?;
        let setting = format!("{prefix}:{value}");
        if override_cli {
            option.push(setting);
        } else {
            option.insert(0, setting);
        }
    }
    Ok(())
}

/// Index of file sample zero relative to the current schedule epoch. Older
/// RAW sidecars lack a sample origin and retain the original scan convention.
fn phased_input_origin(meta: Option<&str>, epoch: (i64, f64), fs: f64) -> Result<i128, DynError> {
    let Some(meta) = meta else {
        return Ok(0);
    };
    let Some(first) = meta_value(meta, "first_sample") else {
        return Ok(0);
    };
    let rate: f64 = meta_value(meta, "sampling_hz")
        .ok_or("missing phased sampling_hz")?
        .parse()?;
    if !rate.is_finite() || (fs - rate).abs() > 1e-6 {
        return Err(
            format!("phased recording rate {rate} Hz differs from the configured {fs} Hz").into(),
        );
    }
    let (sec, frac) =
        cor::epoch_seconds_parts(meta_value(meta, "epoch_utc").ok_or("missing phased epoch_utc")?)?;
    let epoch_samples = (((sec - epoch.0) as f64 + (frac - epoch.1)) * fs).round() as i128;
    Ok(epoch_samples + first.parse::<u64>()? as i128)
}

fn resolve_input_paths(
    args: &args::Args,
    pe: &str,
    meta: Option<&ifile::IFileData>,
) -> Result<(PathBuf, PathBuf, String, String), DynError> {
    if let (Some(a1), Some(a2)) = (&args.ant1, &args.ant2) {
        if !a1.is_file() || !a2.is_file() {
            return Err(InputFilesNotFound.into());
        }
        let (_, tag) = epoch_to_yyyydddhhmmss(pe)?;
        return Ok((a1.clone(), a2.clone(), pe.to_string(), tag));
    }
    let data_dir = args
        .raw_directory
        .clone()
        .unwrap_or_else(|| PathBuf::from("."));
    let (_, tag) = epoch_to_yyyydddhhmmss(pe)?;
    let mut candidates = vec![("YAMAGU32", "YAMAGU34")];
    if let Some(m) = meta {
        if let (Some(n1), Some(n2)) = (&m.ant1_station_name, &m.ant2_station_name) {
            candidates.insert(0, (n1, n2));
        }
    }
    for (p1, p2) in candidates {
        if let (Some(a1), Some(a2)) = (
            find_station_input_file(&data_dir, p1, &tag),
            find_station_input_file(&data_dir, p2, &tag),
        ) {
            return Ok((a1, a2, pe.to_string(), tag));
        }
    }
    Err(InputFilesNotFound.into())
}

#[cfg(test)]
mod input_resolution_tests {
    use super::find_station_input_file;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temporary_input_dir() -> PathBuf {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system clock should be after Unix epoch")
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "fx-corr-input-resolution-{}-{nonce}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).expect("create temporary input directory");
        dir
    }

    #[test]
    fn resolves_raw_or_vdif_and_prefers_raw_when_both_exist() {
        let dir = temporary_input_dir();
        let raw = dir.join("ANT_2025302081500.raw");
        let vdif = dir.join("ANT_2025302081500.vdif");

        std::fs::write(&vdif, []).expect("create VDIF input");
        assert_eq!(
            find_station_input_file(&dir, "ANT", "2025302081500"),
            Some(vdif.clone())
        );

        std::fs::write(&raw, []).expect("create raw input");
        assert_eq!(
            find_station_input_file(&dir, "ANT", "2025302081500"),
            Some(raw)
        );

        std::fs::remove_dir_all(dir).expect("remove temporary input directory");
    }

    #[test]
    fn returns_none_when_raw_and_vdif_are_missing() {
        let dir = temporary_input_dir();
        assert_eq!(find_station_input_file(&dir, "ANT", "2025302081500"), None);
        std::fs::remove_dir_all(dir).expect("remove temporary input directory");
    }
}

fn resolve_output_layout(
    args: &args::Args,
    tag: &str,
    run_mode: RunMode,
) -> Result<(PathBuf, PathBuf), DynError> {
    let phased_name = sanitize_file_token(&args.phased_name);
    let stem = format!("{phased_name}_{tag}");
    let dir = if matches!(run_mode, RunMode::PhasedArray) {
        let d = args
            .cor_directory
            .clone()
            .unwrap_or(std::env::current_dir()?);
        std::fs::create_dir_all(&d)?;
        d
    } else {
        let d = args
            .cor_directory
            .clone()
            .ok_or("--cor-directory is required for yi-corr")?;
        std::fs::create_dir_all(&d)?;
        d
    };
    let path = dir.join(format!("{stem}.raw"));
    Ok((dir, path))
}

fn fmt_opt<T: std::fmt::Display>(v: Option<T>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| "-".to_string())
}

fn fmt_opt_f64(v: Option<f64>) -> String {
    v.map(|x| format!("{x:.9e}"))
        .unwrap_or_else(|| "-".to_string())
}

fn fmt_opt_mhz(v: Option<f64>) -> String {
    v.map(|x| format!("{x:.3} MHz"))
        .unwrap_or_else(|| "-".to_string())
}

fn fmt_mhz(v: f64) -> String {
    format!("{v:.3} MHz")
}
fn fmt_hz_to_mhz(v_hz: f64) -> String {
    format!("{:.3} MHz", v_hz / 1e6)
}
fn sanitize_file_token(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for c in raw.chars() {
        if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
            out.push(c);
        } else {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "unknown".to_string()
    } else {
        trimmed.to_string()
    }
}

fn fmt_opt_range_mhz(center_mhz: Option<f64>, bw_mhz: Option<f64>) -> String {
    match (center_mhz, bw_mhz) {
        (Some(c), Some(bw)) => {
            let low = c - 0.5 * bw;
            let high = c + 0.5 * bw;
            format!("{low:.3}..{high:.3} MHz")
        }
        _ => "-".to_string(),
    }
}

struct ScheduleGlobalView<'a> {
    source_frame: &'a str,
    process_skip_sec: Option<f64>,
    process_length_sec: Option<f64>,
    geom_delay_s: f64,
    geom_rate_sps: f64,
    geom_accel_sps2: f64,
    geom_eval_offset_s: f64,
    read_align_ref_offset_s: f64,
    geom_rate_hz_at_obs: f64,
    rel_clock_delay_s: f64,
    rel_clock_rate_sps: f64,
    clock_epoch_mode: &'a str,
    coarse_delay_s: f64,
    coarse_delay_samples: f64,
    res_delay_input_samples: f64,
    read_align_delay_samples: f64,
    read_align_delay_s: f64,
    delay_model: &'a str,
    model_time_offset_s: f64,
    dut1_s: f64,
    tt_utc_s: f64,
    xp_arcsec: f64,
    yp_arcsec: f64,
    delay_rate_hz: f64,
    delay_rate_geom_hz: f64,
    delay_rate_clock_hz: f64,
    delay_rate_rot_hz: f64,
    delay_rate_user_hz: f64,
    obsfreq_mhz: f64,
    bw_mhz: f64,
    sampling_mhz: f64,
    band_align_desc: String,
    band_overlap_bins: usize,
    band_overlap_mhz: f64,
    band_bin_mhz: f64,
    rotation_shift_desc: String,
    rotation_delta_hz: f64,
    rotation_shift_hz: f64,
    rotation_residual_hz: f64,
    output_grid: &'a str,
}

struct ScheduleAntennaView<'a> {
    name: &'a str,
    key: &'a str,
    path: &'a PathBuf,
    size_bytes: u64,
    est_obs_sec: f64,
    ecef_m: [f64; 3],
    bit: usize,
    levels: &'a [f64],
    shuffle_ext: &'a [usize],
    sideband: &'a str,
    rotation_hz: f64,
    clock_epoch: Option<&'a str>,
    clock_epoch_dt_s: Option<f64>,
    clock_delay_raw_s: f64,
    clock_rate_raw_sps: f64,
    clock_accel_raw_sps2: f64,
    clock_jerk_raw_sps3: f64,
    clock_snap_raw_sps4: f64,
    clock_delay_s: f64,
    clock_rate_sps: f64,
    clock_accel_sps2: f64,
    clock_jerk_sps3: f64,
    clock_snap_sps4: f64,
    center_mhz: Option<f64>,
    bw_mhz: Option<f64>,
}

fn print_kv_table(title: &str, rows: &[(String, String)]) {
    let key_width = rows.iter().map(|(k, _)| k.len()).max().unwrap_or(0);
    println!("{title}");
    for (key, value) in rows {
        println!("  {key:<key_width$}: {value}");
    }
}

fn abbreviate_middle(s: &str, max_len: usize) -> String {
    if s.chars().count() <= max_len {
        return s.to_string();
    }
    if max_len <= 3 {
        return "...".chars().take(max_len).collect();
    }
    let keep = max_len - 3;
    let left = keep / 2;
    let right = keep - left;
    let prefix: String = s.chars().take(left).collect();
    let suffix: String = s
        .chars()
        .rev()
        .take(right)
        .collect::<Vec<_>>()
        .into_iter()
        .rev()
        .collect();
    format!("{prefix}...{suffix}")
}

fn path_file_display(path: &PathBuf) -> String {
    path.file_name()
        .and_then(|s| s.to_str())
        .map(|s| s.to_string())
        .unwrap_or_else(|| path.display().to_string())
}

fn print_ant_table(header_l: &str, header_r: &str, rows: &[(String, String, String)]) {
    let key_width = rows.iter().map(|(p, _, _)| p.len()).max().unwrap_or(0);
    println!("Antenna Parameters");
    println!("  {header_l}");
    for (param, left, _) in rows {
        println!("    {param:<key_width$}: {left}");
    }
    println!("  {header_r}");
    for (param, _, right) in rows {
        println!("    {param:<key_width$}: {right}");
    }
}

fn print_schedule_summary(
    path: &PathBuf,
    d: &ifile::IFileData,
    gv: &ScheduleGlobalView<'_>,
    a1: &ScheduleAntennaView<'_>,
    a2: &ScheduleAntennaView<'_>,
    include_global: bool,
) {
    println!("[info] Parsed schedule XML parameters:");
    if include_global {
        let baselines = d
            .processes
            .iter()
            .filter_map(|p| {
                let a = p.ant1_station_key.as_deref()?;
                let b = p.ant2_station_key.as_deref()?;
                Some(format!("{a}{b}"))
            })
            .collect::<Vec<_>>();
        let global_rows = vec![
            ("file".to_string(), path.display().to_string()),
            (
                "source".to_string(),
                d.source.as_deref().unwrap_or("-").to_string(),
            ),
            (
                "stream label".to_string(),
                d.stream_label.as_deref().unwrap_or("-").to_string(),
            ),
            ("source frame".to_string(), gv.source_frame.to_string()),
            (
                "ra/dec (J2000)".to_string(),
                format!("{} / {}", d.ra, d.dec),
            ),
            (
                "process epochs (all)".to_string(),
                if d.process_epochs.is_empty() {
                    "-".to_string()
                } else {
                    d.process_epochs.join(", ")
                },
            ),
            (
                "process skip/length [s]".to_string(),
                format!(
                    "{} / {}",
                    gv.process_skip_sec
                        .map(|v| format!("{v:.3}"))
                        .unwrap_or_else(|| "-".to_string()),
                    gv.process_length_sec
                        .map(|v| format!("{v:.3}"))
                        .unwrap_or_else(|| "-".to_string())
                ),
            ),
            (
                "baselines".to_string(),
                if baselines.is_empty() {
                    format!("{}{}", a1.key, a2.key)
                } else {
                    baselines.join(", ")
                },
            ),
            ("stream fft".to_string(), fmt_opt(d.fft)),
            ("stream output [Hz]".to_string(), fmt_opt_f64(d.output_sec)),
            ("stream inband".to_string(), fmt_opt(d.inband)),
            (
                "stream output rate".to_string(),
                d.output_sec
                    .map(|v| format!("{v:.9} Hz ({:.9} s)", 1.0 / v))
                    .unwrap_or_else(|| "1.000000000 Hz (1.000000000 s)".to_string()),
            ),
            (
                "stream sampling".to_string(),
                format!(
                    "xml {} / runtime {}",
                    fmt_opt_f64(d.sampling_hz),
                    fmt_mhz(gv.sampling_mhz)
                ),
            ),
            (
                "stream obsfreq".to_string(),
                format!(
                    "xml {} / runtime {}",
                    fmt_opt_mhz(d.obsfreq_mhz),
                    fmt_mhz(gv.obsfreq_mhz)
                ),
            ),
            ("stream bw (runtime)".to_string(), fmt_mhz(gv.bw_mhz)),
            (
                "delay convention".to_string(),
                "read-align ant2-ant1; residual on delayed antenna".to_string(),
            ),
        ];
        print_kv_table("Schedule / Stream Parameters", &global_rows);
    }

    let baseline_rows = vec![
        (
            "baseline".to_string(),
            format!("{}{} ({} - {})", a1.key, a2.key, a1.name, a2.name),
        ),
        (
            "geom delay/rate".to_string(),
            format!("{:.6e} s / {:.6e} s/s", gv.geom_delay_s, gv.geom_rate_sps),
        ),
        (
            "geom accel".to_string(),
            format!("{:.6e} s/s^2", gv.geom_accel_sps2),
        ),
        (
            "geom eval offset".to_string(),
            format!(
                "start {:+.3} s, read-align {:+.3} s",
                gv.geom_eval_offset_s, gv.read_align_ref_offset_s
            ),
        ),
        (
            "geom rate @obsfreq".to_string(),
            format!("{:.6} Hz", gv.geom_rate_hz_at_obs),
        ),
        (
            "clock relative delay/rate".to_string(),
            format!(
                "{:.6e} s / {:.6e} s/s",
                gv.rel_clock_delay_s, gv.rel_clock_rate_sps
            ),
        ),
        ("clock epoch mode".to_string(), gv.clock_epoch_mode.to_string()),
        (
            "coarse/res-delay".to_string(),
            format!(
                "{:.6e} s ({:.3} sample) / {:.3} sample",
                gv.coarse_delay_s, gv.coarse_delay_samples, gv.res_delay_input_samples
            ),
        ),
        (
            "read-align delay".to_string(),
            format!(
                "{:.3} sample ({:.6e} s)",
                gv.read_align_delay_samples, gv.read_align_delay_s
            ),
        ),
        (
            "delay model".to_string(),
            format!(
                "{}; model-time offset {:+.6} s",
                gv.delay_model, gv.model_time_offset_s
            ),
        ),
        (
            "earth orientation".to_string(),
            format!(
                "DUT1 {:+.6} s, TT-UTC {:+.6} s, xp {:+.6} arcsec, yp {:+.6} arcsec",
                gv.dut1_s, gv.tt_utc_s, gv.xp_arcsec, gv.yp_arcsec
            ),
        ),
        (
            "delay-rate terms [Hz]".to_string(),
            format!(
                "total {:.6} = geom {:.6} + clock {:.6} + rot-res {:.6} + user {:.6}",
                gv.delay_rate_hz,
                gv.delay_rate_geom_hz,
                gv.delay_rate_clock_hz,
                gv.delay_rate_rot_hz,
                gv.delay_rate_user_hz
            ),
        ),
        (
            "band-overlap".to_string(),
            format!(
                "{} bins ({:.3} MHz, {:.3} MHz/bin)",
                gv.band_overlap_bins, gv.band_overlap_mhz, gv.band_bin_mhz
            ),
        ),
        (
            "rotation-shift".to_string(),
            abbreviate_middle(&gv.rotation_shift_desc, 100),
        ),
        (
            "rotation-fringestop [Hz]".to_string(),
            format!(
                "delta {:.6}, shift {:.6}, residual {:.6}",
                gv.rotation_delta_hz, gv.rotation_shift_hz, gv.rotation_residual_hz
            ),
        ),
        (
            "band-align".to_string(),
            abbreviate_middle(&gv.band_align_desc, 120),
        ),
        ("output-grid".to_string(), gv.output_grid.to_string()),
        (
            format!("band-param {}", a1.name),
            format!(
                "key={} sideband={} obsfreq_mhz={:.9} rotation_mhz={:.9} ref_band_low_mhz={:.9} data_band_low_mhz={:.9} data_band_center_mhz={:.9} bw_mhz={:.9}",
                a1.key,
                a1.sideband,
                gv.obsfreq_mhz,
                a1.rotation_hz / 1.0e6,
                gv.obsfreq_mhz,
                gv.obsfreq_mhz + a1.rotation_hz / 1.0e6,
                gv.obsfreq_mhz + a1.rotation_hz / 1.0e6 + 0.5 * gv.bw_mhz,
                gv.bw_mhz
            ),
        ),
        (
            format!("band-param {}", a2.name),
            format!(
                "key={} sideband={} obsfreq_mhz={:.9} rotation_mhz={:.9} ref_band_low_mhz={:.9} data_band_low_mhz={:.9} data_band_center_mhz={:.9} bw_mhz={:.9}",
                a2.key,
                a2.sideband,
                gv.obsfreq_mhz,
                a2.rotation_hz / 1.0e6,
                gv.obsfreq_mhz,
                gv.obsfreq_mhz + a2.rotation_hz / 1.0e6,
                gv.obsfreq_mhz + a2.rotation_hz / 1.0e6 + 0.5 * gv.bw_mhz,
                gv.bw_mhz
            ),
        ),
    ];
    print_kv_table("Baseline Parameters", &baseline_rows);

    let ant1_label = format!("Ant1 [{}:{}]", a1.key, a1.name);
    let ant2_label = format!("Ant2 [{}:{}]", a2.key, a2.name);
    let ant_rows = vec![
        (
            "input raw".to_string(),
            path_file_display(a1.path),
            path_file_display(a2.path),
        ),
        (
            "input size [bytes]".to_string(),
            a1.size_bytes.to_string(),
            a2.size_bytes.to_string(),
        ),
        (
            "input obs time [s]".to_string(),
            format!("{:.2}", a1.est_obs_sec),
            format!("{:.2}", a2.est_obs_sec),
        ),
        (
            "ecef [m]".to_string(),
            format!(
                "[{:.3}, {:.3}, {:.3}]",
                a1.ecef_m[0], a1.ecef_m[1], a1.ecef_m[2]
            ),
            format!(
                "[{:.3}, {:.3}, {:.3}]",
                a2.ecef_m[0], a2.ecef_m[1], a2.ecef_m[2]
            ),
        ),
        (
            "bit / bit-code".to_string(),
            format!("{} / {}", a1.bit, format_bit_codes(a1.bit)),
            format!("{} / {}", a2.bit, format_bit_codes(a2.bit)),
        ),
        (
            "level / level-map".to_string(),
            abbreviate_middle(
                &format!("{:?} / {}", a1.levels, format_level_map(a1.bit, a1.levels)),
                72,
            ),
            abbreviate_middle(
                &format!("{:?} / {}", a2.levels, format_level_map(a2.bit, a2.levels)),
                72,
            ),
        ),
        (
            "shuffle-in".to_string(),
            abbreviate_middle(&format_shuffle_compact(a1.shuffle_ext), 56),
            abbreviate_middle(&format_shuffle_compact(a2.shuffle_ext), 56),
        ),
        (
            "sideband / rotation".to_string(),
            format!("{} / {}", a1.sideband, fmt_hz_to_mhz(a1.rotation_hz)),
            format!("{} / {}", a2.sideband, fmt_hz_to_mhz(a2.rotation_hz)),
        ),
        (
            "clock epoch".to_string(),
            a1.clock_epoch
                .map(|ep| {
                    format!(
                        "{} (dt to process {:+.3} s)",
                        ep,
                        a1.clock_epoch_dt_s.unwrap_or(0.0)
                    )
                })
                .unwrap_or_else(|| "-".to_string()),
            a2.clock_epoch
                .map(|ep| {
                    format!(
                        "{} (dt to process {:+.3} s)",
                        ep,
                        a2.clock_epoch_dt_s.unwrap_or(0.0)
                    )
                })
                .unwrap_or_else(|| "-".to_string()),
        ),
        (
            "clock XML delay/rate/accel/jerk/snap".to_string(),
            format!(
                "{:.6e} / {:.6e} / {:.6e} / {:.6e} / {:.6e}",
                a1.clock_delay_raw_s,
                a1.clock_rate_raw_sps,
                a1.clock_accel_raw_sps2,
                a1.clock_jerk_raw_sps3,
                a1.clock_snap_raw_sps4
            ),
            format!(
                "{:.6e} / {:.6e} / {:.6e} / {:.6e} / {:.6e}",
                a2.clock_delay_raw_s,
                a2.clock_rate_raw_sps,
                a2.clock_accel_raw_sps2,
                a2.clock_jerk_raw_sps3,
                a2.clock_snap_raw_sps4
            ),
        ),
        (
            "clock effective delay/rate/accel/jerk/snap".to_string(),
            format!(
                "{:.6e} / {:.6e} / {:.6e} / {:.6e} / {:.6e}",
                a1.clock_delay_s,
                a1.clock_rate_sps,
                a1.clock_accel_sps2,
                a1.clock_jerk_sps3,
                a1.clock_snap_sps4
            ),
            format!(
                "{:.6e} / {:.6e} / {:.6e} / {:.6e} / {:.6e}",
                a2.clock_delay_s,
                a2.clock_rate_sps,
                a2.clock_accel_sps2,
                a2.clock_jerk_sps3,
                a2.clock_snap_sps4
            ),
        ),
        (
            "freq range [MHz]".to_string(),
            fmt_opt_range_mhz(a1.center_mhz, a1.bw_mhz),
            fmt_opt_range_mhz(a2.center_mhz, a2.bw_mhz),
        ),
    ];
    print_ant_table(&ant1_label, &ant2_label, &ant_rows);
}

fn mk_xml_handoff_args(
    schedule: &Path,
    process_index: Option<usize>,
    sample_delay: f64,
    sample_rate: f64,
) -> Vec<String> {
    let scan = process_index.unwrap_or(0).saturating_add(1);
    vec![
        format!("--xml={}", schedule.display()),
        format!("--scan={scan}"),
        format!("--sample-delay={sample_delay:.17e}"),
        format!("--sample-rate={sample_rate:.17e}"),
        "--yes".to_string(),
    ]
}

fn print_mk_xml_handoff(args: &args::Args, run_mode: RunMode, sample_delay: f64, sample_rate: f64) {
    if !matches!(run_mode, RunMode::Corr) {
        return;
    }
    let Some(schedule) = args.schedule.as_deref() else {
        return;
    };
    if !schedule
        .extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("xml"))
    {
        return;
    }

    let scan = args.process_index.unwrap_or(0).saturating_add(1);
    println!("[mk_xml-args-begin] scan={scan}");
    println!("[info] mk_xml.py args (one shell argument per following line):");
    println!("[info] mk_xml.py sample-delay/rate use this run's delay+resdelay [samples] and rate+resrate [Hz].");
    for argument in mk_xml_handoff_args(schedule, args.process_index, sample_delay, sample_rate) {
        println!("[mk_xml-arg] {argument}");
    }
    println!("[mk_xml-args-end]");
}

#[cfg(test)]
mod mk_xml_handoff_tests {
    use super::mk_xml_handoff_args;
    use std::path::Path;

    #[test]
    fn emits_shell_parseable_xml_scan_and_corrections() {
        let args = mk_xml_handoff_args(
            Path::new("/tmp/schedule with spaces.xml"),
            Some(3),
            12.5,
            -0.25,
        );

        assert_eq!(args[0], "--xml=/tmp/schedule with spaces.xml");
        assert_eq!(args[1], "--scan=4");
        assert_eq!(
            args[2].split_once('=').unwrap().1.parse::<f64>().unwrap(),
            12.5
        );
        assert_eq!(
            args[3].split_once('=').unwrap().1.parse::<f64>().unwrap(),
            -0.25
        );
        assert_eq!(args[4], "--yes");
    }

    #[test]
    fn defaults_single_process_to_scan_one() {
        let args = mk_xml_handoff_args(Path::new("schedule.xml"), None, 0.0, 0.0);
        assert_eq!(args[1], "--scan=1");
    }
}

fn run_cli() -> Result<(), DynError> {
    let mut args = args::Args::parse();
    args.spectral_line |= args.line_frequency_hz.is_some();
    if args.mkxml {
        let out = PathBuf::from("example.xml");
        xml::write_example_xml(&out)?;
        println!("[info] Wrote example schedule XML: {}", out.display());
        return Ok(());
    }
    let run_mode = detect_run_mode_from_argv0();
    if (args.duration.is_some() || args.integration_frames.is_some() || args.spectral_line)
        && !matches!(run_mode, RunMode::Corr)
    {
        return Err("--duration, --integration-frames and --spectral-line require yi-corr".into());
    }
    if args.duration.is_some_and(|s| !s.is_finite() || s <= 0.0) {
        return Err("--duration must be positive finite seconds".into());
    }
    match run_mode {
        RunMode::PhasedArray => {
            if args.schedule.is_none() {
                return Err("--schedule is required for yi-phasedarray".into());
            }
            if args.raw_directory.is_none() {
                return Err("--raw-directory is required for yi-phasedarray".into());
            }
        }
        RunMode::Corr => {
            if args.schedule.is_none() {
                return Err("--schedule is required for yi-corr".into());
            }
            if args.raw_directory.is_none() {
                return Err("--raw-directory is required for yi-corr".into());
            }
            if args.cor_directory.is_none() {
                return Err("--cor-directory is required for yi-corr".into());
            }
        }
    }
    if args.model_sweep {
        multiband::configure_from_xml(&mut args)?;
        model_sweep::ensure_not_recursive_model_sweep(true)?;
        if !matches!(run_mode, RunMode::Corr) {
            return Err("--model-sweep is supported only by yi-corr".into());
        }
        return model_sweep::run_unattended_model_sweep(&args);
    }
    init_logs_for_yi_corr(run_mode, &args)?;
    multiband::configure_from_xml(&mut args)?;
    if runtime_log::is_active() {
        println!("# resolved CLI arguments: {args:#?}");
    }
    if let Some(seconds) = args.buffer_seconds {
        if !seconds.is_finite() || seconds <= 0.0 {
            return Err("--buffer-seconds must be finite and > 0".into());
        }
    }
    let affinity_runtime = if args.no_affinity {
        None
    } else {
        Some(affinity::AffinityRuntime::from_default_file()?)
    };
    if let Some(msg) = affinity_runtime.as_ref().and_then(|runtime| runtime.info()) {
        println!("[info] {msg}");
    }
    let allowed = affinity_runtime
        .as_ref()
        .and_then(|runtime| runtime.worker_cores())
        .map(|v| v.as_ref().clone())
        .or_else(core_affinity::get_core_ids)
        .ok_or("cannot determine allowed CPUs for I/O and computation")?;
    let cpu_universe =
        core_affinity::get_core_ids().ok_or("cannot determine the process-visible CPU set")?;
    let requested = args
        .cpu
        .unwrap_or_else(|| runtime_physical_cores().unwrap_or(allowed.len()));
    let preferred_io = if args.no_affinity {
        None
    } else {
        affinity::reader_core_from_env()?
    };
    let (allocation, _cpu_reservation) = if !args.no_affinity && cfg!(unix) {
        let (allocation, reservation) =
            affinity::reserve_cpus(&allowed, &cpu_universe, requested, preferred_io)?;
        println!(
            "[info] Cross-process CPU reservation: pid={} {} (logical CPU IDs disjoint; free SMT siblings remain available)",
            std::process::id(),
            reservation.info()
        );
        (allocation, Some(reservation))
    } else {
        (
            affinity::allocate_cpus(&allowed, requested, preferred_io)?,
            None,
        )
    };
    let cpu_threads = allocation.workers.len();
    let reader_core = (!args.no_affinity).then_some(allocation.io);
    if requested > allocation.total {
        println!(
            "[info] CPU request {} limited to {} allowed CPUs",
            requested, allocation.total
        );
    }
    let _process_affinity = if args.no_affinity {
        None
    } else {
        affinity::ThreadAffinityGuard::enter_cores(&allocation.used_cores())?
    };
    if args.no_affinity {
        println!(
            "[info] CPU allocation: total={} compute-threads={} affinity=disabled (I/O and compute use inherited OS CPU mask; no cross-process CPU reservation)",
            allocation.total, cpu_threads
        );
    } else {
        println!(
            "[info] CPU allocation: total={} I/O CPU={} compute-threads={} compute-CPUs={}{}",
            allocation.total,
            allocation.io.id,
            cpu_threads,
            allocation
                .workers
                .iter()
                .map(|c| c.id.to_string())
                .collect::<Vec<_>>()
                .join(","),
            if allocation.total == 1 {
                " (single CPU shared with I/O)"
            } else {
                ""
            }
        );
    }
    if runtime_log::is_active() {
        statusln!(
            "[cpu] total={} compute-threads={} affinity={}{}",
            allocation.total,
            cpu_threads,
            if args.no_affinity {
                "disabled"
            } else {
                "enabled"
            },
            if args.cpu_auto { " auto" } else { "" }
        );
    }
    let mut tp_builder = rayon::ThreadPoolBuilder::new().num_threads(cpu_threads);
    if !args.no_affinity {
        let core_ids = allocation.workers;
        tp_builder = tp_builder.start_handler(move |thread_idx| {
            if !core_affinity::set_for_current(core_ids[thread_idx % core_ids.len()]) {
                eprintln!("[warn] failed to pin compute worker {}", thread_idx);
            }
        });
    }
    tp_builder
        .build_global()
        .map_err(|e| format!("failed to configure rayon thread pool: {e}"))?;
    if args.multiband_schedule.is_some() {
        if !matches!(run_mode, RunMode::Corr) {
            return Err("--multiband-schedule is supported only by yi-corr".into());
        }
        return multiband::run(&args, cpu_threads, reader_core);
    }
    let schedule_text = if let Some(p) = &args.schedule {
        let is_xml = p
            .extension()
            .and_then(|s| s.to_str())
            .map(|s| s.eq_ignore_ascii_case("xml"))
            .unwrap_or(false);
        if !is_xml {
            return Err("--schedule must point to a .xml file".into());
        }
        Some(read_to_string(p)?)
    } else {
        None
    };
    let schedule_document = schedule_text
        .as_deref()
        .map(roxmltree::Document::parse)
        .transpose()?;
    let indexed_schedule = schedule_document
        .as_ref()
        .map(xml::IndexedSchedule::new)
        .transpose()?;
    let load_process = |index| -> Result<Option<Arc<ifile::IFileData>>, DynError> {
        let Some((path, schedule)) = args.schedule.as_ref().zip(indexed_schedule.as_ref()) else {
            return Ok(None);
        };
        let mut data = schedule.process(index)?;
        xml::resolve_atmosphere_file(&mut data.atmosphere, path)?;
        Ok(Some(Arc::new(data)))
    };
    let if_d = load_process(None)?;
    if args.gain_phasecal {
        if !matches!(run_mode, RunMode::PhasedArray) {
            return Err("--gain-phasecal is supported only by yi-phasedarray".into());
        }
        let meta = if_d
            .as_ref()
            .ok_or("--gain-phasecal requires a schedule XML")?;
        return run_automatic_gain_phasecal_workflow(args, meta, cpu_threads, reader_core);
    }
    if args.gain_source.is_some() || args.phasecal_schedule_output.is_some() {
        return Err("--gain-source and --phasecal-schedule-output require --gain-phasecal".into());
    }
    if args.gain_uncalibrated_schedule.is_some() {
        if !matches!(run_mode, RunMode::PhasedArray) {
            return Err("--gain-uncalibrated-schedule is supported only by yi-phasedarray".into());
        }
        if args.phased_validation {
            return Err(
                "--gain-uncalibrated-schedule cannot be combined with --phased-validation".into(),
            );
        }
        let meta = if_d
            .as_ref()
            .ok_or("--gain-uncalibrated-schedule requires a calibrated --schedule XML")?;
        run_gain_correlation_pair(&args, meta, cpu_threads, reader_core)?;
    } else if args.gain_correlation_directory.is_some() {
        return Err("--gain-correlation-directory requires --gain-uncalibrated-schedule".into());
    }
    if args.phased_validation {
        if !matches!(run_mode, RunMode::PhasedArray) {
            return Err("--phased-validation is supported only by yi-phasedarray".into());
        }
        if args.ant1.is_some() || args.ant2.is_some() {
            return Err(
                "--phased-validation requires schedule/raw-directory auto-resolution; do not set --ant1/--ant2"
                    .into(),
            );
        }
        let meta = if_d
            .as_ref()
            .ok_or("--phased-validation requires a three-station schedule XML")?;
        return run_phased_validation_workflow(args, meta, cpu_threads, reader_core);
    }
    if args.phased_validation_npz.is_some() {
        return Err("--phased-validation-npz requires --phased-validation".into());
    }
    if let Some(meta) = if_d.as_ref() {
        let run_all_processes = meta.processes.len() > 1
            && args.process_index.is_none()
            && args.epoch.is_none()
            && args.ra.is_none()
            && args.dec.is_none()
            && args.length.is_none()
            && args.duration.is_none()
            && args.skip == 0.0;
        if run_all_processes {
            statusln!(
                "[scan] Processing all scans sequentially: {} process entries",
                meta.processes.len()
            );
            for (idx, p) in meta.processes.iter().enumerate() {
                let object = p.object.as_deref().unwrap_or("-");
                println!(
                    "[info] process {}/{}: source={} epoch={} skip={} length={}",
                    idx + 1,
                    meta.processes.len(),
                    object,
                    p.epoch,
                    p.skip_sec,
                    p.length_sec
                        .map(|v| format!("{v:.3}"))
                        .unwrap_or_else(|| "-".to_string())
                );
                let mut run_args = args.clone();
                run_args.process_index = Some(idx);
                run_args.compact_logs = idx > 0;
                let process_started = std::time::Instant::now();
                let metadata = if idx == 0 {
                    Ok(Some(Arc::clone(meta)))
                } else {
                    load_process(Some(idx))
                };
                let run_result = metadata.and_then(|metadata| {
                    run_once_prepared(run_args, run_mode, cpu_threads, reader_core, metadata)
                });
                let elapsed_sec = process_started.elapsed().as_secs_f64();
                match run_result {
                    Ok(()) => {
                        println!(
                            "[info] process {}/{} source={} elapsed: {:.3}s",
                            idx + 1,
                            meta.processes.len(),
                            object,
                            elapsed_sec
                        );
                    }
                    Err(e) if e.is::<InputFilesNotFound>() => {
                        println!(
                            "[error] process {}/{} source={} skipped after {:.3}s: {}",
                            idx + 1,
                            meta.processes.len(),
                            object,
                            elapsed_sec,
                            e
                        );
                    }
                    Err(e) => {
                        println!(
                            "[error] process {}/{} source={} failed after {:.3}s",
                            idx + 1,
                            meta.processes.len(),
                            object,
                            elapsed_sec
                        );
                        return Err(e);
                    }
                }
            }
            return Ok(());
        }
    }
    let metadata = match args.process_index {
        None | Some(0) => if_d,
        index => load_process(index)?,
    };
    run_once_prepared(args, run_mode, cpu_threads, reader_core, metadata)
}

fn main() -> Result<(), DynError> {
    let result = match run_cli() {
        Err(error) if error.is::<InputFilesNotFound>() => {
            println!("[error] {error}; skipping process");
            Ok(())
        }
        result => result,
    };
    let error_text = result.as_ref().err().map(ToString::to_string);
    let log_result = runtime_log::finish(error_text.as_deref());
    result?;
    log_result.map_err(Into::into)
}

fn same_validation_scan(a: &ifile::ProcessEntry, b: &ifile::ProcessEntry) -> bool {
    a.epoch == b.epoch
        && a.skip_sec.to_bits() == b.skip_sec.to_bits()
        && a.length_sec.map(f64::to_bits) == b.length_sec.map(f64::to_bits)
        && a.object == b.object
}

fn process_keys(process: &ifile::ProcessEntry) -> Result<(&str, &str), DynError> {
    Ok((
        process
            .ant1_station_key
            .as_deref()
            .ok_or("validation process is missing ant1 station key")?,
        process
            .ant2_station_key
            .as_deref()
            .ok_or("validation process is missing ant2 station key")?,
    ))
}

fn find_process_pair(
    processes: &[ifile::ProcessEntry],
    scan_indices: &[usize],
    key1: &str,
    key2: &str,
) -> Result<usize, DynError> {
    scan_indices
        .iter()
        .copied()
        .find(|&index| {
            process_keys(&processes[index])
                .is_ok_and(|(a, b)| (a == key1 && b == key2) || (a == key2 && b == key1))
        })
        .ok_or_else(|| format!("validation scan is missing baseline {key1}-{key2}").into())
}

fn station_name_for_key<'a>(data: &'a ifile::IFileData, key: &str) -> Result<&'a str, DynError> {
    if data.ant1_station_key.as_deref() == Some(key) {
        data.ant1_station_name
            .as_deref()
            .ok_or_else(|| format!("station key {key} has no name").into())
    } else if data.ant2_station_key.as_deref() == Some(key) {
        data.ant2_station_name
            .as_deref()
            .ok_or_else(|| format!("station key {key} has no name").into())
    } else {
        Err(format!("station key {key} is not present in selected process").into())
    }
}

fn meta_value<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    text.lines()
        .find_map(|line| line.strip_prefix(key).and_then(|v| v.strip_prefix('=')))
        .map(str::trim)
}

fn cor_product_path(
    dir: &std::path::Path,
    left: &str,
    right: &str,
    tag: &str,
    label: &str,
) -> PathBuf {
    dir.join(format!(
        "{}_{}_{}_{}.cor",
        sanitize_file_token(left),
        sanitize_file_token(right),
        tag,
        sanitize_file_token(label)
    ))
}

#[derive(Debug, Clone, PartialEq)]
struct GainClockSignature {
    delay_s: Option<f64>,
    rate_sps: Option<f64>,
    accel_sps2: Option<f64>,
    jerk_sps3: Option<f64>,
    snap_sps4: Option<f64>,
    epoch: Option<String>,
}

fn gain_clock_signature(
    data: &ifile::IFileData,
    station_key: &str,
) -> Result<GainClockSignature, DynError> {
    if data.ant1_station_key.as_deref() == Some(station_key) {
        Ok(GainClockSignature {
            delay_s: data.ant1_clock_delay_s,
            rate_sps: data.ant1_clock_rate_sps,
            accel_sps2: data.ant1_clock_accel_sps2,
            jerk_sps3: data.ant1_clock_jerk_sps3,
            snap_sps4: data.ant1_clock_snap_sps4,
            epoch: data.ant1_clock_epoch.clone(),
        })
    } else if data.ant2_station_key.as_deref() == Some(station_key) {
        Ok(GainClockSignature {
            delay_s: data.ant2_clock_delay_s,
            rate_sps: data.ant2_clock_rate_sps,
            accel_sps2: data.ant2_clock_accel_sps2,
            jerk_sps3: data.ant2_clock_jerk_sps3,
            snap_sps4: data.ant2_clock_snap_sps4,
            epoch: data.ant2_clock_epoch.clone(),
        })
    } else {
        Err(format!(
            "gain comparison baseline does not contain station key {}",
            station_key
        )
        .into())
    }
}

fn same_optional_f64(a: Option<f64>, b: Option<f64>) -> bool {
    match (a, b) {
        (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
        (None, None) => true,
        _ => false,
    }
}

fn validate_gain_comparison_scan(
    uncal_process: &ifile::ProcessEntry,
    calibrated_process: &ifile::ProcessEntry,
    uncal: &ifile::IFileData,
    calibrated: &ifile::IFileData,
    reference_key: &str,
    corrected_key: &str,
) -> Result<(String, String, GainClockSignature, GainClockSignature), DynError> {
    if reference_key == corrected_key {
        return Err("gain reference and corrected station keys must differ".into());
    }
    if !same_validation_scan(uncal_process, calibrated_process) {
        return Err(
            "uncalibrated and calibrated gain XML process epoch/skip/length/source differ".into(),
        );
    }
    let uncal_keys = process_keys(uncal_process)?;
    let calibrated_keys = process_keys(calibrated_process)?;
    if uncal_keys != calibrated_keys {
        return Err("gain XML baseline order differs between phasecal-off and phasecal-on".into());
    }
    if uncal_keys.0 != reference_key || uncal_keys.1 != corrected_key {
        return Err(format!(
            "gain baseline order must be reference-corrected: {}-{}",
            reference_key, corrected_key
        )
        .into());
    }

    let reference_name_uncal = station_name_for_key(uncal, reference_key)?;
    let reference_name_cal = station_name_for_key(calibrated, reference_key)?;
    let corrected_name_uncal = station_name_for_key(uncal, corrected_key)?;
    let corrected_name_cal = station_name_for_key(calibrated, corrected_key)?;
    if reference_name_uncal != reference_name_cal || corrected_name_uncal != corrected_name_cal {
        return Err("gain station names differ between comparison XMLs".into());
    }

    let invariant = uncal.ra == calibrated.ra
        && uncal.dec == calibrated.dec
        && uncal.source == calibrated.source
        && uncal.fft == calibrated.fft
        && uncal.inband.unwrap_or(1) == 1
        && calibrated.inband.unwrap_or(1) == 1
        && same_optional_f64(uncal.sampling_hz, calibrated.sampling_hz)
        && same_optional_f64(uncal.ant1_sampling_hz, calibrated.ant1_sampling_hz)
        && same_optional_f64(uncal.ant2_sampling_hz, calibrated.ant2_sampling_hz)
        && same_optional_f64(uncal.obsfreq_mhz, calibrated.obsfreq_mhz)
        && uncal.ant1_bit == calibrated.ant1_bit
        && uncal.ant2_bit == calibrated.ant2_bit
        && uncal.ant1_level == calibrated.ant1_level
        && uncal.ant2_level == calibrated.ant2_level
        && uncal.ant1_shuffle == calibrated.ant1_shuffle
        && uncal.ant2_shuffle == calibrated.ant2_shuffle
        && uncal.ant1_sideband == calibrated.ant1_sideband
        && uncal.ant2_sideband == calibrated.ant2_sideband
        && uncal.ant1_ecef_m == calibrated.ant1_ecef_m
        && uncal.ant2_ecef_m == calibrated.ant2_ecef_m
        && same_optional_f64(uncal.output_sec, calibrated.output_sec)
        && same_optional_f64(uncal.ant1_rotation_hz, calibrated.ant1_rotation_hz)
        && same_optional_f64(uncal.ant2_rotation_hz, calibrated.ant2_rotation_hz)
        && same_optional_f64(uncal.ant1_rotation2_hz, calibrated.ant1_rotation2_hz)
        && same_optional_f64(uncal.ant2_rotation2_hz, calibrated.ant2_rotation2_hz)
        && same_optional_f64(uncal.ant1_center_mhz, calibrated.ant1_center_mhz)
        && same_optional_f64(uncal.ant2_center_mhz, calibrated.ant2_center_mhz)
        && same_optional_f64(uncal.ant1_bw_mhz, calibrated.ant1_bw_mhz)
        && same_optional_f64(uncal.ant2_bw_mhz, calibrated.ant2_bw_mhz)
        && same_optional_f64(uncal.model_time_offset_s, calibrated.model_time_offset_s)
        && same_optional_f64(uncal.dut1_s, calibrated.dut1_s)
        && same_optional_f64(uncal.tt_utc_s, calibrated.tt_utc_s)
        && same_optional_f64(uncal.xp_arcsec, calibrated.xp_arcsec)
        && same_optional_f64(uncal.yp_arcsec, calibrated.yp_arcsec)
        && uncal.eop_file == calibrated.eop_file
        && uncal.atmosphere == calibrated.atmosphere;
    if !invariant {
        return Err("gain comparison XMLs differ outside the station clock calibration".into());
    }

    let reference_uncal = gain_clock_signature(uncal, reference_key)?;
    let reference_cal = gain_clock_signature(calibrated, reference_key)?;
    if reference_uncal != reference_cal {
        return Err(format!(
            "reference station {} clock changed; it must remain fixed",
            reference_key
        )
        .into());
    }
    let corrected_uncal = gain_clock_signature(uncal, corrected_key)?;
    let corrected_cal = gain_clock_signature(calibrated, corrected_key)?;
    if corrected_uncal == corrected_cal {
        return Err(format!(
            "corrected station {} clock is identical in both XMLs",
            corrected_key
        )
        .into());
    }

    Ok((
        reference_name_cal.to_string(),
        corrected_name_cal.to_string(),
        corrected_uncal,
        corrected_cal,
    ))
}

#[derive(Clone, Debug, PartialEq)]
struct PeakDelaySummary {
    samples: Vec<f64>,
    median_samples: f64,
    mad_samples: f64,
    min_samples: f64,
    max_samples: f64,
}

fn finite_median(mut values: Vec<f64>) -> Result<f64, DynError> {
    values.retain(|value| value.is_finite());
    if values.is_empty() {
        return Err("cannot calculate median of an empty/non-finite delay set".into());
    }
    values.sort_by(|a, b| a.total_cmp(b));
    let middle = values.len() / 2;
    if values.len() % 2 == 0 {
        Ok(0.5 * (values[middle - 1] + values[middle]))
    } else {
        Ok(values[middle])
    }
}

fn peak_delay_from_output_line(line: &str) -> Option<f64> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if fields.len() < 12 {
        return None;
    }
    let compact_epoch =
        fields[0].len() == 13 && fields[0].bytes().all(|byte| byte.is_ascii_digit());
    let split_epoch = fields.get(1).is_some_and(|time| {
        let Some((year, doy)) = fields[0].split_once('/') else {
            return false;
        };
        let date_ok = year.len() == 4
            && doy.len() == 3
            && year.bytes().all(|byte| byte.is_ascii_digit())
            && doy.bytes().all(|byte| byte.is_ascii_digit());
        let time_fields = time.split(':').collect::<Vec<_>>();
        let time_ok = time_fields.len() == 3
            && time_fields
                .iter()
                .all(|field| field.len() == 2 && field.bytes().all(|byte| byte.is_ascii_digit()));
        date_ok && time_ok
    });
    if !compact_epoch && !split_epoch {
        return None;
    }
    let delay_index = if split_epoch { 9 } else { 8 };
    fields[delay_index]
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
}

fn run_frinz_peak_delay(
    frinz: &std::ffi::OsStr,
    merged: &Path,
    fringe_length: usize,
    total_windows: usize,
) -> Result<PeakDelaySummary, DynError> {
    let mut child = Command::new(frinz)
        .arg("--input")
        .arg(merged)
        .arg("--length")
        .arg(fringe_length.to_string())
        .arg("--loop")
        .arg(total_windows.to_string())
        .arg("--search")
        .arg("peak")
        .arg("--plot")
        .arg("--output")
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|e| format!("failed to start frinZ {:?} peak search: {}", frinz, e))?;
    let stdout = child
        .stdout
        .take()
        .ok_or("failed to capture frinZ peak stdout")?;
    let mut samples = Vec::with_capacity(total_windows);
    for line in BufReader::new(stdout).lines() {
        let line = line?;
        println!("{}", line);
        if let Some(delay) = peak_delay_from_output_line(&line) {
            samples.push(delay);
        }
    }
    let status = child.wait()?;
    if !status.success() {
        return Err(format!("frinZ --search peak failed with status {}", status).into());
    }
    if samples.len() != total_windows {
        return Err(format!(
            "frinZ peak returned {} residual delays, expected {} windows",
            samples.len(),
            total_windows
        )
        .into());
    }
    let median_samples = finite_median(samples.clone())?;
    let mad_samples = finite_median(
        samples
            .iter()
            .map(|value| (value - median_samples).abs())
            .collect(),
    )?;
    let min_samples = samples.iter().copied().fold(f64::INFINITY, f64::min);
    let max_samples = samples.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Ok(PeakDelaySummary {
        samples,
        median_samples,
        mad_samples,
        min_samples,
        max_samples,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PhaseModel {
    Rate,
    Acceleration,
}

impl PhaseModel {
    fn search_name(self) -> &'static str {
        match self {
            Self::Rate => "rate",
            Self::Acceleration => "acel",
        }
    }

    fn parameter_count(self) -> usize {
        match self {
            Self::Rate => 2,
            Self::Acceleration => 3,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct FrinzPhaseSolution {
    model: PhaseModel,
    c0_rad: f64,
    corrected_rate_hz: f64,
    corrected_accel_hz_s: f64,
}

fn parse_value_after_prefix(line: &str, prefix: &str) -> Option<f64> {
    line.trim()
        .strip_prefix(prefix)?
        .split_whitespace()
        .next()?
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
}

fn parse_frinz_phase_solution(
    path: &Path,
    model: PhaseModel,
) -> Result<FrinzPhaseSolution, DynError> {
    let text = read_to_string(path)?;
    let mut c0_rad = None;
    let mut corrected_rate_hz = None;
    let mut corrected_accel_hz_s = None;
    for line in text.lines() {
        let trimmed = line.trim();
        if let Some(rhs) = trimmed.strip_prefix("# Fitted: y = ") {
            c0_rad = match model {
                PhaseModel::Rate => rhs
                    .split_once(" * x + ")
                    .and_then(|(_, value)| value.trim().parse::<f64>().ok()),
                PhaseModel::Acceleration => rhs
                    .split_once(" * x^2 + ")
                    .and_then(|(_, rest)| rest.split_once(" * x + "))
                    .and_then(|(_, value)| value.trim().parse::<f64>().ok()),
            };
        }
        corrected_rate_hz = corrected_rate_hz
            .or_else(|| parse_value_after_prefix(trimmed, "# Corrected Rate (Hz): "))
            .or_else(|| parse_value_after_prefix(trimmed, "# Corrected Rate: "));
        corrected_accel_hz_s = corrected_accel_hz_s
            .or_else(|| parse_value_after_prefix(trimmed, "# Corrected Acel (Hz/s): "));
    }
    let result = FrinzPhaseSolution {
        model,
        c0_rad: c0_rad.ok_or_else(|| {
            format!(
                "frinZ fitted phase intercept not found in {}",
                path.display()
            )
        })?,
        corrected_rate_hz: corrected_rate_hz
            .ok_or_else(|| format!("frinZ corrected rate not found in {}", path.display()))?,
        corrected_accel_hz_s: match model {
            PhaseModel::Rate => 0.0,
            PhaseModel::Acceleration => corrected_accel_hz_s.ok_or_else(|| {
                format!(
                    "frinZ corrected acceleration not found in {}",
                    path.display()
                )
            })?,
        },
    };
    if !result.c0_rad.is_finite()
        || !result.corrected_rate_hz.is_finite()
        || !result.corrected_accel_hz_s.is_finite()
    {
        return Err(format!("non-finite frinZ phase solution in {}", path.display()).into());
    }
    Ok(result)
}

fn run_frinz_phase_solution(
    frinz: &std::ffi::OsStr,
    merged: &Path,
    fringe_length: usize,
    total_windows: usize,
    model: PhaseModel,
) -> Result<(FrinzPhaseSolution, PathBuf), DynError> {
    let stem = merged
        .file_stem()
        .and_then(|value| value.to_str())
        .ok_or("merged .cor filename is not UTF-8")?;
    let (directory, suffix) = match model {
        PhaseModel::Rate => ("acel_search", "step1_linear.txt"),
        PhaseModel::Acceleration => ("acel_search", "step1_quadric.txt"),
    };
    let fit_path = merged
        .parent()
        .unwrap_or_else(|| Path::new("."))
        .join("frinZ")
        .join(directory)
        .join(format!("{stem}_{suffix}"));
    if fit_path.exists() {
        std::fs::remove_file(&fit_path)?;
    }
    let status = Command::new(frinz)
        .arg("--input")
        .arg(merged)
        .arg("--length")
        .arg(fringe_length.to_string())
        .arg("--loop")
        .arg(total_windows.to_string())
        .arg("--search")
        .arg(model.search_name())
        .arg("--plot")
        .arg("--output")
        .status()
        .map_err(|e| {
            format!(
                "failed to start frinZ --search {}: {e}",
                model.search_name()
            )
        })?;
    if !status.success() {
        return Err(format!(
            "frinZ --search {} failed with status {status}",
            model.search_name()
        )
        .into());
    }
    Ok((parse_frinz_phase_solution(&fit_path, model)?, fit_path))
}

fn frinz_phase_solution_to_clock(
    solution: FrinzPhaseSolution,
    frequency_hz: f64,
) -> Result<(f64, f64, f64), DynError> {
    if !frequency_hz.is_finite() || frequency_hz <= 0.0 {
        return Err("frinZ phase-reference frequency must be positive".into());
    }
    Ok((
        solution.c0_rad / (std::f64::consts::TAU * frequency_hz),
        solution.corrected_rate_hz / frequency_hz,
        solution.corrected_accel_hz_s / frequency_hz,
    ))
}

#[derive(Clone, Debug, PartialEq)]
struct ResidualPhaseStats {
    count: usize,
    phase_std_rad: f64,
    phase_rms_rad: f64,
    bic: f64,
    delay_mad_samples: f64,
    rate_rms_hz: f64,
    median_snr: f64,
}

fn frinz_result_values(line: &str) -> Option<(f64, f64, f64, f64)> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    let split_epoch = fields.get(1).is_some_and(|time| time.contains(":"))
        && fields.first().is_some_and(|date| date.contains("/"));
    let compact_epoch = fields
        .first()
        .is_some_and(|epoch| epoch.len() == 13 && epoch.bytes().all(|b| b.is_ascii_digit()));
    if !split_epoch && !compact_epoch {
        return None;
    }
    let offset = usize::from(split_epoch);
    let values = (
        fields.get(5 + offset)?.parse::<f64>().ok()?,
        fields.get(6 + offset)?.parse::<f64>().ok()?,
        fields.get(8 + offset)?.parse::<f64>().ok()?,
        fields.get(9 + offset)?.parse::<f64>().ok()?,
    );
    [values.0, values.1, values.2, values.3]
        .iter()
        .all(|value| value.is_finite())
        .then_some(values)
}

fn residual_phase_stats(
    rows: &[(f64, f64, f64, f64)],
    parameter_count: usize,
) -> Result<ResidualPhaseStats, DynError> {
    if rows.len() <= parameter_count {
        return Err(format!(
            "need more than {parameter_count} residual windows, got {}",
            rows.len()
        )
        .into());
    }
    let mut unwrapped: Vec<f64> = Vec::with_capacity(rows.len());
    for &(_, phase_deg, _, _) in rows {
        let phase = phase_deg.to_radians();
        let value = if let Some(&previous) = unwrapped.last() {
            let delta = (phase - previous + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
                - std::f64::consts::PI;
            previous + delta
        } else {
            phase
        };
        unwrapped.push(value);
    }
    let n = rows.len() as f64;
    let mean = unwrapped.iter().sum::<f64>() / n;
    let rss = unwrapped
        .iter()
        .map(|phase| (phase - mean).powi(2))
        .sum::<f64>();
    let phase_std_rad = (rss / (n - 1.0)).sqrt();
    let phase_rms_rad = (unwrapped.iter().map(|phase| phase * phase).sum::<f64>() / n).sqrt();
    let bic = n * (rss / n).max(f64::EPSILON.powi(2)).ln() + (parameter_count as f64) * n.ln();
    let delays = rows.iter().map(|row| row.2).collect::<Vec<_>>();
    let delay_median = finite_median(delays.clone())?;
    let delay_mad_samples = finite_median(
        delays
            .iter()
            .map(|value| (value - delay_median).abs())
            .collect(),
    )?;
    let rate_rms_hz = (rows.iter().map(|row| row.3.powi(2)).sum::<f64>() / n).sqrt();
    let median_snr = finite_median(rows.iter().map(|row| row.0).collect())?;
    Ok(ResidualPhaseStats {
        count: rows.len(),
        phase_std_rad,
        phase_rms_rad,
        bic,
        delay_mad_samples,
        rate_rms_hz,
        median_snr,
    })
}

fn run_frinz_residual_stats(
    frinz: &std::ffi::OsStr,
    merged: &Path,
    fringe_length: usize,
    total_windows: usize,
    model: PhaseModel,
) -> Result<ResidualPhaseStats, DynError> {
    let mut child = Command::new(frinz)
        .arg("--input")
        .arg(merged)
        .arg("--length")
        .arg(fringe_length.to_string())
        .arg("--loop")
        .arg(total_windows.to_string())
        .arg("--search")
        .arg("peak")
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|e| format!("failed to start frinZ residual peak search: {e}"))?;
    let stdout = child
        .stdout
        .take()
        .ok_or("failed to capture frinZ residual peak stdout")?;
    let mut rows = Vec::with_capacity(total_windows);
    for line in BufReader::new(stdout).lines() {
        let line = line?;
        println!("{}", line);
        if let Some(values) = frinz_result_values(&line) {
            rows.push(values);
        }
    }
    let status = child.wait()?;
    if !status.success() {
        return Err(format!("frinZ residual --search peak failed with status {status}").into());
    }
    if rows.len() != total_windows {
        return Err(format!(
            "frinZ residual peak returned {} rows, expected {}",
            rows.len(),
            total_windows
        )
        .into());
    }
    residual_phase_stats(&rows, model.parameter_count())
}

fn cor_sector_count(path: &Path) -> Result<usize, DynError> {
    let mut input = File::open(path)?;
    let size = input.metadata()?.len();
    if size < 256 {
        return Err(format!(
            ".cor file is shorter than its 256-byte header: {}",
            path.display()
        )
        .into());
    }
    input.seek(SeekFrom::Start(28))?;
    let mut raw = [0_u8; 4];
    input.read_exact(&mut raw)?;
    let count = i32::from_le_bytes(raw);
    if count < 0 {
        return Err(format!("negative sector count in {}", path.display()).into());
    }
    Ok(count as usize)
}

const GAIN_PHASECAL_RESUME_FORMAT: &str = "yi-phasedarray-gain-phasecal-resume-v1";
const PHASED_VOLTAGE_MODEL: &str = "pre-fft-fringe-native-lo-v1";

#[derive(Clone, Debug)]
struct GainPhasecalResume {
    fingerprint: String,
    group_delay_bits: Option<u64>,
    candidate_solution: Option<String>,
    final_solution: Option<String>,
    completed: HashSet<String>,
}

fn fnv1a64(bytes: &[u8], mut hash: u64) -> u64 {
    for &byte in bytes {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

fn gain_phasecal_resume_fingerprint(
    schedule: &Path,
    args: &args::Args,
) -> Result<String, DynError> {
    let schedule_bytes = std::fs::read(schedule)?;
    let command_identity = format!("{:?}", args);
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    hash = fnv1a64(GAIN_PHASECAL_RESUME_FORMAT.as_bytes(), hash);
    hash = fnv1a64(&schedule_bytes, hash);
    hash = fnv1a64(command_identity.as_bytes(), hash);
    Ok(format!("{hash:016x}"))
}

fn load_gain_phasecal_resume(
    path: &Path,
    fingerprint: &str,
) -> Result<(GainPhasecalResume, bool), DynError> {
    if !path.exists() {
        return Ok((
            GainPhasecalResume {
                fingerprint: fingerprint.to_string(),
                group_delay_bits: None,
                candidate_solution: None,
                final_solution: None,
                completed: HashSet::new(),
            },
            true,
        ));
    }
    let text = read_to_string(path)?;
    if meta_value(&text, "format") != Some(GAIN_PHASECAL_RESUME_FORMAT) {
        return Err(format!(
            "unsupported/corrupt gain resume file {}; move or delete it to restart",
            path.display()
        )
        .into());
    }
    let stored_fingerprint = meta_value(&text, "fingerprint")
        .ok_or_else(|| format!("gain resume file has no fingerprint: {}", path.display()))?;
    if stored_fingerprint != fingerprint {
        return Err(format!(
            "gain resume conditions changed (stored {}, current {}); move or delete {} to restart safely",
            stored_fingerprint,
            fingerprint,
            path.display()
        )
        .into());
    }
    let group_delay_bits = meta_value(&text, "group_delay_bits")
        .filter(|value| *value != "-")
        .map(|value| u64::from_str_radix(value, 16))
        .transpose()?;
    let candidate_solution = meta_value(&text, "candidate_solution")
        .filter(|value| *value != "-")
        .map(str::to_string);
    let final_solution = meta_value(&text, "final_solution")
        .filter(|value| *value != "-")
        .map(str::to_string);
    let completed = text
        .lines()
        .filter_map(|line| line.strip_prefix("completed="))
        .map(str::trim)
        .filter(|value| !value.is_empty())
        .map(str::to_string)
        .collect();
    Ok((
        GainPhasecalResume {
            fingerprint: fingerprint.to_string(),
            group_delay_bits,
            candidate_solution,
            final_solution,
            completed,
        },
        false,
    ))
}

fn write_gain_phasecal_resume(path: &Path, state: &GainPhasecalResume) -> Result<(), DynError> {
    let partial = PathBuf::from(format!("{}.tmp", path.display()));
    let mut completed = state.completed.iter().collect::<Vec<_>>();
    completed.sort();
    let mut writer = BufWriter::new(File::create(&partial)?);
    writeln!(writer, "format={}", GAIN_PHASECAL_RESUME_FORMAT)?;
    writeln!(writer, "fingerprint={}", state.fingerprint)?;
    writeln!(
        writer,
        "group_delay_bits={}",
        state
            .group_delay_bits
            .map(|bits| format!("{bits:016x}"))
            .unwrap_or_else(|| "-".to_string())
    )?;
    writeln!(
        writer,
        "candidate_solution={}",
        state.candidate_solution.as_deref().unwrap_or("-")
    )?;
    writeln!(
        writer,
        "final_solution={}",
        state.final_solution.as_deref().unwrap_or("-")
    )?;
    for token in completed {
        writeln!(writer, "completed={token}")?;
    }
    writer.flush()?;
    writer.get_ref().sync_all()?;
    drop(writer);
    std::fs::rename(&partial, path)?;
    Ok(())
}

fn fixed_header_ascii(bytes: &[u8]) -> String {
    let end = bytes
        .iter()
        .position(|&byte| byte == 0)
        .unwrap_or(bytes.len());
    String::from_utf8_lossy(&bytes[..end]).trim().to_string()
}

fn product_not_older_than(product: &Path, input: &Path) -> Result<bool, DynError> {
    let product_time = std::fs::metadata(product)?.modified()?;
    let input_time = std::fs::metadata(input)?.modified()?;
    Ok(product_time >= input_time)
}

fn complete_cor_product(
    path: &Path,
    expected_station1: &str,
    expected_station2: &str,
    expected_source: &str,
) -> Result<bool, DynError> {
    let mut input = match File::open(path) {
        Ok(file) => file,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(error) => return Err(error.into()),
    };
    let size = input.metadata()?.len();
    if size < 256 {
        return Ok(false);
    }
    let mut header = [0_u8; 144];
    input.read_exact(&mut header)?;
    if header[0..4] != [0x83, 0xF9, 0xA2, 0x3E]
        || fixed_header_ascii(&header[32..48]) != expected_station1
        || fixed_header_ascii(&header[80..96]) != expected_station2
        || fixed_header_ascii(&header[128..144]) != expected_source
    {
        return Ok(false);
    }
    let fft = i32::from_le_bytes(header[24..28].try_into()?);
    let sectors = i32::from_le_bytes(header[28..32].try_into()?);
    if fft <= 0 || fft % 2 != 0 || sectors <= 0 {
        return Ok(false);
    }
    let sector_bytes = 128_u64
        .checked_add(
            (fft as u64)
                .checked_mul(4)
                .ok_or(".cor FFT size overflow")?,
        )
        .ok_or(".cor sector size overflow")?;
    let expected = 256_u64
        .checked_add(
            (sectors as u64)
                .checked_mul(sector_bytes)
                .ok_or(".cor file size overflow")?,
        )
        .ok_or(".cor file size overflow")?;
    Ok(size == expected)
}

fn complete_phased_raw_product(
    output_dir: &Path,
    phased_name: &str,
    tag: &str,
) -> Result<bool, DynError> {
    let raw = output_dir.join(format!("{phased_name}_{tag}.raw"));
    let meta = raw.with_extension("raw.meta");
    if !raw.is_file() || !meta.is_file() {
        return Ok(false);
    }
    let text = read_to_string(&meta)?;
    if meta_value(&text, "format") != Some("yi-phasedarray-raw-v1")
        || meta_value(&text, "voltage_model") != Some(PHASED_VOLTAGE_MODEL)
        || meta_value(&text, "output_tag") != Some(tag)
        || meta_value(&text, "virtual_station") != Some(phased_name)
    {
        return Ok(false);
    }
    let frames = meta_value(&text, "frames")
        .ok_or("phased metadata has no frames")?
        .parse::<u64>()?;
    let fft = meta_value(&text, "fft")
        .ok_or("phased metadata has no fft")?
        .parse::<u64>()?;
    let bit = meta_value(&text, "bit")
        .ok_or("phased metadata has no bit")?
        .parse::<u64>()?;
    let expected_bits = frames
        .checked_mul(fft)
        .and_then(|value| value.checked_mul(bit))
        .ok_or("phased raw size overflow")?;
    Ok(expected_bits % 8 == 0 && std::fs::metadata(raw)?.len() == expected_bits / 8)
}

fn merge_gain_cor_files(
    inputs: &[PathBuf],
    output: &Path,
    fringe_length: usize,
) -> Result<(usize, usize), DynError> {
    if inputs.is_empty() {
        return Err("cannot merge an empty gain .cor list".into());
    }
    if fringe_length == 0 {
        return Err("--gain-fringe-length must be >= 1".into());
    }
    let mut counts = Vec::with_capacity(inputs.len());
    let mut total_sectors = 0_usize;
    for path in inputs {
        let count = cor_sector_count(path)?;
        if count == 0 {
            return Err(format!("gain .cor contains no sectors: {}", path.display()).into());
        }
        if count % fringe_length != 0 {
            return Err(format!(
                "gain scan {} has {} sectors, not divisible by --gain-fringe-length {}",
                path.display(),
                count,
                fringe_length
            )
            .into());
        }
        total_sectors = total_sectors
            .checked_add(count)
            .ok_or("merged gain sector count overflow")?;
        counts.push(count);
    }
    if total_sectors > i32::MAX as usize {
        return Err("merged gain .cor sector count exceeds format limit".into());
    }
    let total_windows = counts
        .iter()
        .map(|count| count / fringe_length)
        .sum::<usize>();
    if total_windows < 4 {
        return Err(format!(
            "statistical rate/acel comparison needs at least 4 gain windows; got {} (length={} sectors)",
            total_windows, fringe_length
        )
        .into());
    }

    if let Some(parent) = output.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let partial = PathBuf::from(format!("{}.part", output.display()));
    let mut first = File::open(&inputs[0])?;
    let mut header = [0_u8; 256];
    first.read_exact(&mut header)?;
    header[28..32].copy_from_slice(&(total_sectors as i32).to_le_bytes());
    let mut merged = BufWriter::new(File::create(&partial)?);
    merged.write_all(&header)?;
    for path in inputs {
        let mut input = File::open(path)?;
        input.seek(SeekFrom::Start(256))?;
        std::io::copy(&mut input, &mut merged)?;
    }
    merged.flush()?;
    drop(merged);
    std::fs::rename(&partial, output)?;
    Ok((total_sectors, total_windows))
}

fn process_output_tag(process: &ifile::ProcessEntry) -> Result<(i64, String), DynError> {
    if (process.skip_sec - process.skip_sec.round()).abs() > 1.0e-6 {
        return Err(format!(
            "gain phasecal requires integral process skip seconds; got {:.9} at {}",
            process.skip_sec, process.epoch
        )
        .into());
    }
    let (epoch_unix, _) = epoch_to_yyyydddhhmmss(&process.epoch)?;
    let start_unix = epoch_unix + process.skip_sec.round() as i64;
    Ok((start_unix, unix_seconds_to_yyyydddhhmmss(start_unix)?))
}

fn tag_to_xml_epoch(tag: &str) -> Result<String, DynError> {
    if tag.len() != 13 || !tag.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err(format!("invalid YYYYDDDhhmmss tag: {}", tag).into());
    }
    Ok(format!(
        "{}/{} {}:{}:{}",
        &tag[0..4],
        &tag[4..7],
        &tag[7..9],
        &tag[9..11],
        &tag[11..13]
    ))
}

fn propagate_clock_to_epoch(
    clock: &GainClockSignature,
    process_epoch_unix: i64,
) -> Result<xml::ClockPolynomial, DynError> {
    let d = clock.delay_s.unwrap_or(0.0);
    let r = clock.rate_sps.unwrap_or(0.0);
    let a = clock.accel_sps2.unwrap_or(0.0);
    let j = clock.jerk_sps3.unwrap_or(0.0);
    let s = clock.snap_sps4.unwrap_or(0.0);
    let dt = match clock.epoch.as_deref().map(str::trim) {
        None
        | Some("")
        | Some("process")
        | Some("process-epoch")
        | Some("scan")
        | Some("scan-epoch")
        | Some("current") => 0.0,
        Some(epoch) => {
            let (clock_unix, _) = epoch_to_yyyydddhhmmss(epoch)
                .map_err(|e| format!("invalid corrected-station clock epoch '{}': {}", epoch, e))?;
            (process_epoch_unix - clock_unix) as f64
        }
    };
    let dt2 = dt * dt;
    let dt3 = dt2 * dt;
    let dt4 = dt2 * dt2;
    Ok(xml::ClockPolynomial {
        epoch: String::new(),
        delay_s: d + r * dt + 0.5 * a * dt2 + j * dt3 / 6.0 + s * dt4 / 24.0,
        rate_sps: r + a * dt + 0.5 * j * dt2 + s * dt3 / 6.0,
        accel_sps2: a + j * dt + 0.5 * s * dt2,
        jerk_sps3: j + s * dt,
        snap_sps4: s,
    })
}

fn automatic_gain_corr_args(
    args: &args::Args,
    schedule: &Path,
    process_index: usize,
    output_dir: &Path,
    label: &str,
) -> args::Args {
    let mut corr_args = args.clone();
    corr_args.schedule = Some(schedule.to_path_buf());
    corr_args.process_index = Some(process_index);
    corr_args.cor_directory = Some(output_dir.to_path_buf());
    corr_args.ant1 = None;
    corr_args.ant2 = None;
    corr_args.ant1_name_override = None;
    corr_args.ant2_name_override = None;
    corr_args.phased_diagnostics = false;
    corr_args.phased_validation = false;
    corr_args.phased_validation_npz = None;
    corr_args.gain_phasecal = false;
    corr_args.gain_source = None;
    corr_args.phasecal_schedule_output = None;
    corr_args.gain_uncalibrated_schedule = None;
    corr_args.gain_correlation_directory = None;
    corr_args.xcf_only = true;
    corr_args.cor_label_override = Some(label.to_string());
    corr_args.model_diagnostics = false;
    corr_args.model_sweep = false;
    corr_args.fringe = None;
    corr_args.compact_logs = true;
    corr_args
}

fn run_automatic_gain_phasecal_workflow(
    args: args::Args,
    schedule_meta: &ifile::IFileData,
    cpu_threads: usize,
    reader_core: Option<core_affinity::CoreId>,
) -> Result<(), DynError> {
    if args.ant1.is_some()
        || args.ant2.is_some()
        || args.process_index.is_some()
        || args.epoch.is_some()
        || args.ra.is_some()
        || args.dec.is_some()
        || args.length.is_some()
        || args.skip != 0.0
    {
        return Err("--gain-phasecal follows every schedule scan; do not override antennas/process/epoch/source/length/skip on the CLI".into());
    }
    if args.phased_validation || args.gain_uncalibrated_schedule.is_some() {
        return Err(
            "--gain-phasecal cannot be combined with phased validation or manual gain comparison"
                .into(),
        );
    }
    if args.gain_fringe_length == 0 {
        return Err("--gain-fringe-length must be >= 1".into());
    }
    if let Ok(mode) = std::env::var("YI_CLOCK_EPOCH_MODE") {
        match mode.trim().to_ascii_lowercase().as_str() {
            "" | "clock" | "clock-epoch" | "propagate" | "absolute" => {}
            _ => return Err("--gain-phasecal writes an absolute clock epoch; use YI_CLOCK_EPOCH_MODE=clock or unset it".into()),
        }
    }
    let gain_source = args
        .gain_source
        .as_deref()
        .map(str::trim)
        .filter(|name| !name.is_empty())
        .ok_or("--gain-phasecal requires --gain-source matching schedule <object>")?;
    if args.gain_reference_key == args.gain_corrected_key {
        return Err("gain reference and corrected station keys must differ".into());
    }
    let schedule = args
        .schedule
        .as_ref()
        .ok_or("--gain-phasecal requires --schedule")?;

    let mut phase_indices = Vec::new();
    let mut gain_indices = Vec::new();
    for (index, process) in schedule_meta.processes.iter().enumerate() {
        if process_keys(process)?
            == (
                args.gain_reference_key.as_str(),
                args.gain_corrected_key.as_str(),
            )
        {
            phase_indices.push(index);
            if process.object.as_deref().map(str::trim) == Some(gain_source) {
                gain_indices.push(index);
            }
        }
    }
    if phase_indices.is_empty() {
        return Err(format!(
            "schedule contains no ordered {}-{} process",
            args.gain_reference_key, args.gain_corrected_key
        )
        .into());
    }
    if gain_indices.is_empty() {
        return Err(format!(
            "schedule contains no ordered {}-{} process with object '{}'",
            args.gain_reference_key, args.gain_corrected_key, gain_source
        )
        .into());
    }
    gain_indices.sort_by_key(|&index| {
        process_output_tag(&schedule_meta.processes[index])
            .map(|(unix, _)| unix)
            .unwrap_or(i64::MAX)
    });
    phase_indices.sort_by_key(|&index| {
        process_output_tag(&schedule_meta.processes[index])
            .map(|(unix, _)| unix)
            .unwrap_or(i64::MAX)
    });

    let base_output = args
        .cor_directory
        .clone()
        .unwrap_or(std::env::current_dir()?);
    let gain_dir = args
        .gain_correlation_directory
        .clone()
        .unwrap_or_else(|| base_output.join("gain_correlation"));
    std::fs::create_dir_all(&gain_dir)?;
    let resume_path = gain_dir.join("gain_phasecal.resume");
    let resume_fingerprint = gain_phasecal_resume_fingerprint(schedule, &args)?;
    let (mut resume, resume_created) =
        load_gain_phasecal_resume(&resume_path, &resume_fingerprint)?;
    if resume_created {
        write_gain_phasecal_resume(&resume_path, &resume)?;
        println!("[resume] created {}", resume_path.display());
    } else {
        println!("[resume] loaded {}", resume_path.display());
    }
    let first_index = gain_indices[0];
    let first_data = ifile::parse_ifile_for_process(schedule, Some(first_index))?;
    let reference_name = station_name_for_key(&first_data, &args.gain_reference_key)?.to_string();
    let corrected_name = station_name_for_key(&first_data, &args.gain_corrected_key)?.to_string();
    let old_corrected_clock = gain_clock_signature(&first_data, &args.gain_corrected_key)?;
    let obsfreq_hz = first_data
        .obsfreq_mhz
        .ok_or("gain phasecal requires observing frequency in schedule")?
        * 1.0e6;
    if !obsfreq_hz.is_finite() || obsfreq_hz <= 0.0 {
        return Err("gain phasecal observing frequency must be positive".into());
    }
    let (fit_epoch_unix, fit_tag) = process_output_tag(&schedule_meta.processes[first_index])?;
    let fit_epoch = tag_to_xml_epoch(&fit_tag)?;

    println!("[phasecal] automatic gain calibration started");
    println!(
        "[phasecal] source='{}' baseline={}-{} scans={} all-phase-scans={}",
        gain_source,
        args.gain_reference_key,
        args.gain_corrected_key,
        gain_indices.len(),
        phase_indices.len()
    );
    println!("[phasecal] stage 1/7: phasecal-off gain correlations");
    let mut off_products = Vec::with_capacity(gain_indices.len());
    for (position, &index) in gain_indices.iter().enumerate() {
        let process = &schedule_meta.processes[index];
        let (_, tag) = process_output_tag(process)?;
        let product = cor_product_path(
            &gain_dir,
            &reference_name,
            &corrected_name,
            &tag,
            "gain_phasecal_off",
        );
        let token = format!("off:{tag}");
        let product_complete =
            complete_cor_product(&product, &reference_name, &corrected_name, gain_source)?;
        let recorded = resume.completed.contains(&token);
        let adopt_legacy = resume_created
            && !recorded
            && product_complete
            && product_not_older_than(&product, schedule)?;
        if product_complete && (recorded || adopt_legacy) {
            if resume.completed.insert(token.clone()) {
                println!(
                    "[resume] adopted complete legacy phasecal-off scan {}: {}",
                    tag,
                    product.display()
                );
                write_gain_phasecal_resume(&resume_path, &resume)?;
            } else {
                println!("[resume] reuse phasecal-off scan {}", tag);
            }
            off_products.push(product);
            continue;
        }
        if resume.completed.remove(&token) {
            println!(
                "[resume] phasecal-off scan {} is incomplete; recomputing",
                tag
            );
            write_gain_phasecal_resume(&resume_path, &resume)?;
        }
        println!(
            "[phasecal] gain scan {}/{} epoch={} object={}",
            position + 1,
            gain_indices.len(),
            process.epoch,
            process.object.as_deref().unwrap_or("-")
        );
        run_once(
            automatic_gain_corr_args(&args, schedule, index, &gain_dir, "gain_phasecal_off"),
            RunMode::Corr,
            cpu_threads,
            reader_core,
        )?;
        if !complete_cor_product(&product, &reference_name, &corrected_name, gain_source)? {
            return Err(format!("gain XCF is missing/incomplete: {}", product.display()).into());
        }
        resume.completed.insert(token);
        write_gain_phasecal_resume(&resume_path, &resume)?;
        off_products.push(product);
    }

    println!("[phasecal] stage 2/7: merge gain scans and run frinZ --search peak");
    let merged = gain_dir.join(format!(
        "{}_{}_gain_phasecal_merged.cor",
        sanitize_file_token(&reference_name),
        sanitize_file_token(&corrected_name)
    ));
    let (total_sectors, total_windows) =
        merge_gain_cor_files(&off_products, &merged, args.gain_fringe_length)?;
    let sampling_hz = first_data
        .sampling_hz
        .ok_or("gain phasecal requires sampling frequency in schedule")?;
    if !sampling_hz.is_finite() || sampling_hz <= 0.0 {
        return Err("gain phasecal sampling frequency must be positive".into());
    }
    let frinz = std::env::var_os("YI_FRINZ").unwrap_or_else(|| "frinZ".into());
    let peak_delay = run_frinz_peak_delay(&frinz, &merged, args.gain_fringe_length, total_windows)?;
    let group_delay_s = peak_delay.median_samples / sampling_hz;
    println!(
        "[phasecal] peak residual delay: windows={} median={:+.9} sample MAD={:.9} min={:+.9} max={:+.9}",
        peak_delay.samples.len(),
        peak_delay.median_samples,
        peak_delay.mad_samples,
        peak_delay.min_samples,
        peak_delay.max_samples
    );
    let group_delay_bits = peak_delay.median_samples.to_bits();
    if resume.group_delay_bits != Some(group_delay_bits) {
        if resume.group_delay_bits.is_some() {
            println!("[resume] group-delay solution changed; invalidating stages 3-7");
        }
        resume.completed.retain(|token| token.starts_with("off:"));
        resume.group_delay_bits = Some(group_delay_bits);
        resume.candidate_solution = None;
        resume.final_solution = None;
        write_gain_phasecal_resume(&resume_path, &resume)?;
    }

    let corrected_schedule = args.phasecal_schedule_output.clone().unwrap_or_else(|| {
        let stem = schedule
            .file_stem()
            .and_then(|value| value.to_str())
            .unwrap_or("schedule");
        base_output.join(format!("{}_{}_phasecal.xml", stem, args.gain_corrected_key))
    });
    let group_schedule = gain_dir.join(format!(
        "{}_{}_group_delay.xml",
        schedule
            .file_stem()
            .and_then(|value| value.to_str())
            .unwrap_or("schedule"),
        sanitize_file_token(&args.gain_corrected_key)
    ));
    if group_schedule == corrected_schedule {
        return Err(
            "final phasecal XML path must differ from the intermediate group-delay XML".into(),
        );
    }
    let mut group_clock = propagate_clock_to_epoch(&old_corrected_clock, fit_epoch_unix)?;
    let old_at_fit = group_clock.clone();
    group_clock.epoch = fit_epoch.clone();
    group_clock.delay_s += group_delay_s;
    xml::write_schedule_with_clock_polynomial(
        schedule,
        &group_schedule,
        &args.gain_corrected_key,
        &group_clock,
    )?;
    let group_meta = parse_ifile_cached(&group_schedule)?;
    if group_meta.processes.len() != schedule_meta.processes.len() {
        return Err("generated group-delay XML process count changed unexpectedly".into());
    }

    println!("[phasecal] stage 3/7: correlate gain scans with median group delay");
    let mut delay_on_products = Vec::with_capacity(gain_indices.len());
    for (position, &index) in gain_indices.iter().enumerate() {
        let (_, tag) = process_output_tag(&schedule_meta.processes[index])?;
        let product = cor_product_path(
            &gain_dir,
            &reference_name,
            &corrected_name,
            &tag,
            "gain_delay_on",
        );
        let token = format!("delay:{tag}");
        if resume.completed.contains(&token)
            && complete_cor_product(&product, &reference_name, &corrected_name, gain_source)?
        {
            println!("[resume] reuse group-delay scan {}", tag);
            delay_on_products.push(product);
            continue;
        }
        if resume.completed.remove(&token) {
            println!(
                "[resume] group-delay scan {} is incomplete; recomputing",
                tag
            );
            write_gain_phasecal_resume(&resume_path, &resume)?;
        }
        println!(
            "[phasecal] group-delay gain scan {}/{}",
            position + 1,
            gain_indices.len()
        );
        run_once(
            automatic_gain_corr_args(&args, &group_schedule, index, &gain_dir, "gain_delay_on"),
            RunMode::Corr,
            cpu_threads,
            reader_core,
        )?;
        if !complete_cor_product(&product, &reference_name, &corrected_name, gain_source)? {
            return Err(format!(
                "group-delay-corrected gain XCF is missing/incomplete: {}",
                product.display()
            )
            .into());
        }
        resume.completed.insert(token);
        write_gain_phasecal_resume(&resume_path, &resume)?;
        delay_on_products.push(product);
    }

    println!(
        "[phasecal] stage 4/7: solve rate and acceleration candidates, re-correlate, and compare residual statistics"
    );
    let delay_on_merged = gain_dir.join(format!(
        "{}_{}_gain_delay_on_merged.cor",
        sanitize_file_token(&reference_name),
        sanitize_file_token(&corrected_name)
    ));
    let (delay_on_sectors, delay_on_windows) = merge_gain_cor_files(
        &delay_on_products,
        &delay_on_merged,
        args.gain_fringe_length,
    )?;
    if delay_on_sectors != total_sectors || delay_on_windows != total_windows {
        return Err("group-delay-corrected gain merge changed the sector/window count".into());
    }

    println!("[phasecal] frinZ candidate 1/2: --search rate");
    let (rate_fit, rate_fit_path) = run_frinz_phase_solution(
        &frinz,
        &delay_on_merged,
        args.gain_fringe_length,
        total_windows,
        PhaseModel::Rate,
    )?;
    println!("[phasecal] frinZ candidate 2/2: --search acel");
    let (acel_fit, acel_fit_path) = run_frinz_phase_solution(
        &frinz,
        &delay_on_merged,
        args.gain_fringe_length,
        total_windows,
        PhaseModel::Acceleration,
    )?;
    let (rate_phase_delay_s, rate_delta_rate_sps, rate_delta_accel_sps2) =
        frinz_phase_solution_to_clock(rate_fit, obsfreq_hz)?;
    let (acel_phase_delay_s, acel_delta_rate_sps, acel_delta_accel_sps2) =
        frinz_phase_solution_to_clock(acel_fit, obsfreq_hz)?;

    let candidate_solution = format!(
        "frinz-rad-output-v1:{:016x}:{:016x}:{:016x}:{:016x}:{:016x}:{:016x}:{:016x}",
        group_delay_bits,
        rate_fit.c0_rad.to_bits(),
        rate_fit.corrected_rate_hz.to_bits(),
        acel_fit.c0_rad.to_bits(),
        acel_fit.corrected_rate_hz.to_bits(),
        acel_fit.corrected_accel_hz_s.to_bits(),
        obsfreq_hz.to_bits()
    );
    if resume.candidate_solution.as_deref() != Some(candidate_solution.as_str()) {
        if resume.candidate_solution.is_some() {
            println!(
                "[resume] candidate solutions changed; invalidating candidate and final stages"
            );
        }
        resume
            .completed
            .retain(|token| token.starts_with("off:") || token.starts_with("delay:"));
        resume.candidate_solution = Some(candidate_solution.clone());
        resume.final_solution = None;
        write_gain_phasecal_resume(&resume_path, &resume)?;
    }

    let schedule_stem = schedule
        .file_stem()
        .and_then(|value| value.to_str())
        .unwrap_or("schedule");
    let rate_schedule = gain_dir.join(format!(
        "{}_{}_rate_candidate.xml",
        schedule_stem,
        sanitize_file_token(&args.gain_corrected_key)
    ));
    let acel_schedule = gain_dir.join(format!(
        "{}_{}_acel_candidate.xml",
        schedule_stem,
        sanitize_file_token(&args.gain_corrected_key)
    ));
    let mut rate_clock = group_clock.clone();
    rate_clock.delay_s += rate_phase_delay_s;
    rate_clock.rate_sps += rate_delta_rate_sps;
    rate_clock.accel_sps2 += rate_delta_accel_sps2;
    let mut acel_clock = group_clock.clone();
    acel_clock.delay_s += acel_phase_delay_s;
    acel_clock.rate_sps += acel_delta_rate_sps;
    acel_clock.accel_sps2 += acel_delta_accel_sps2;
    xml::write_schedule_with_clock_polynomial(
        schedule,
        &rate_schedule,
        &args.gain_corrected_key,
        &rate_clock,
    )?;
    xml::write_schedule_with_clock_polynomial(
        schedule,
        &acel_schedule,
        &args.gain_corrected_key,
        &acel_clock,
    )?;

    let mut correlate_candidate = |model: PhaseModel,
                                   candidate_schedule: &Path,
                                   label: &str|
     -> Result<Vec<PathBuf>, DynError> {
        let mut products = Vec::with_capacity(gain_indices.len());
        for (position, &index) in gain_indices.iter().enumerate() {
            let (_, tag) = process_output_tag(&schedule_meta.processes[index])?;
            let product =
                cor_product_path(&gain_dir, &reference_name, &corrected_name, &tag, label);
            let token = format!("candidate:{}:{tag}", model.search_name());
            if resume.completed.contains(&token)
                && complete_cor_product(&product, &reference_name, &corrected_name, gain_source)?
            {
                println!(
                    "[resume] reuse {} candidate scan {}",
                    model.search_name(),
                    tag
                );
                products.push(product);
                continue;
            }
            if resume.completed.remove(&token) {
                write_gain_phasecal_resume(&resume_path, &resume)?;
            }
            println!(
                "[phasecal] {} candidate scan {}/{}",
                model.search_name(),
                position + 1,
                gain_indices.len()
            );
            run_once(
                automatic_gain_corr_args(&args, candidate_schedule, index, &gain_dir, label),
                RunMode::Corr,
                cpu_threads,
                reader_core,
            )?;
            if !complete_cor_product(&product, &reference_name, &corrected_name, gain_source)? {
                return Err(format!(
                    "{} candidate XCF is missing/incomplete: {}",
                    model.search_name(),
                    product.display()
                )
                .into());
            }
            resume.completed.insert(token);
            write_gain_phasecal_resume(&resume_path, &resume)?;
            products.push(product);
        }
        Ok(products)
    };

    let rate_products =
        correlate_candidate(PhaseModel::Rate, &rate_schedule, "gain_rate_candidate")?;
    let acel_products = correlate_candidate(
        PhaseModel::Acceleration,
        &acel_schedule,
        "gain_acel_candidate",
    )?;
    let rate_merged = gain_dir.join(format!(
        "{}_{}_gain_rate_candidate_merged.cor",
        sanitize_file_token(&reference_name),
        sanitize_file_token(&corrected_name)
    ));
    let acel_merged = gain_dir.join(format!(
        "{}_{}_gain_acel_candidate_merged.cor",
        sanitize_file_token(&reference_name),
        sanitize_file_token(&corrected_name)
    ));
    let rate_counts = merge_gain_cor_files(&rate_products, &rate_merged, args.gain_fringe_length)?;
    let acel_counts = merge_gain_cor_files(&acel_products, &acel_merged, args.gain_fringe_length)?;
    if rate_counts != (total_sectors, total_windows)
        || acel_counts != (total_sectors, total_windows)
    {
        return Err("candidate gain merge changed the sector/window count".into());
    }

    println!("[phasecal] residual verification 1/2: rate candidate");
    let rate_stats = run_frinz_residual_stats(
        &frinz,
        &rate_merged,
        args.gain_fringe_length,
        total_windows,
        PhaseModel::Rate,
    )?;
    println!("[phasecal] residual verification 2/2: acceleration candidate");
    let acel_stats = run_frinz_residual_stats(
        &frinz,
        &acel_merged,
        args.gain_fringe_length,
        total_windows,
        PhaseModel::Acceleration,
    )?;
    println!(
        "[phasecal] rate residual: phase-std={:.6e} rad BIC={:.6e} rate-rms={:.6e} Hz delay-MAD={:.6e} sample median-SNR={:.3}",
        rate_stats.phase_std_rad, rate_stats.bic, rate_stats.rate_rms_hz,
        rate_stats.delay_mad_samples, rate_stats.median_snr
    );
    println!(
        "[phasecal] acel residual: phase-std={:.6e} rad BIC={:.6e} rate-rms={:.6e} Hz delay-MAD={:.6e} sample median-SNR={:.3}",
        acel_stats.phase_std_rad, acel_stats.bic, acel_stats.rate_rms_hz,
        acel_stats.delay_mad_samples, acel_stats.median_snr
    );

    let selected_model = if acel_stats.bic < rate_stats.bic {
        PhaseModel::Acceleration
    } else {
        PhaseModel::Rate
    };
    let (
        fit,
        phase_delay_s,
        delta_rate_sps,
        delta_accel_sps2,
        selected_clock,
        selected_products,
        selected_fit_path,
        selected_stats,
    ) = match selected_model {
        PhaseModel::Rate => (
            rate_fit,
            rate_phase_delay_s,
            rate_delta_rate_sps,
            rate_delta_accel_sps2,
            rate_clock,
            &rate_products,
            &rate_fit_path,
            &rate_stats,
        ),
        PhaseModel::Acceleration => (
            acel_fit,
            acel_phase_delay_s,
            acel_delta_rate_sps,
            acel_delta_accel_sps2,
            acel_clock,
            &acel_products,
            &acel_fit_path,
            &acel_stats,
        ),
    };
    println!(
        "[phasecal] selected {} model by minimum BIC ({:.6e}); phase-std={:.6e} rad",
        selected_model.search_name(),
        selected_stats.bic,
        selected_stats.phase_std_rad
    );

    let total_delta_delay_s = group_delay_s + phase_delay_s;
    let final_solution = format!(
        "stat-select-v1:{}:{candidate_solution}",
        selected_model.search_name()
    );
    if resume.final_solution.as_deref() != Some(final_solution.as_str()) {
        if resume.final_solution.is_some() {
            println!("[resume] selected final solution changed; invalidating stages 5-7");
        }
        resume.completed.retain(|token| {
            token.starts_with("off:")
                || token.starts_with("delay:")
                || token.starts_with("candidate:")
        });
        resume.final_solution = Some(final_solution);
        write_gain_phasecal_resume(&resume_path, &resume)?;
    }

    let updated_clock = selected_clock;
    xml::write_schedule_with_clock_polynomial(
        schedule,
        &corrected_schedule,
        &args.gain_corrected_key,
        &updated_clock,
    )?;
    let corrected_meta = parse_ifile_cached(&corrected_schedule)?;
    if corrected_meta.processes.len() != schedule_meta.processes.len() {
        return Err("generated phasecal XML process count changed unexpectedly".into());
    }

    let solution_path = gain_dir.join("gain_phasecal_solution.txt");
    let mut solution = BufWriter::new(File::create(&solution_path)?);
    writeln!(solution, "format=yi-phasedarray-gain-phasecal-v4")?;
    writeln!(solution, "gain_source={}", gain_source)?;
    writeln!(
        solution,
        "baseline={}-{}",
        args.gain_reference_key, args.gain_corrected_key
    )?;
    writeln!(solution, "reference_station={}", reference_name)?;
    writeln!(solution, "corrected_station={}", corrected_name)?;
    writeln!(solution, "fit_epoch_utc={}", fit_epoch)?;
    writeln!(solution, "sampling_hz={:+.17e}", sampling_hz)?;
    writeln!(solution, "phase_reference_hz={:+.17e}", obsfreq_hz)?;
    writeln!(solution, "gain_scans={}", gain_indices.len())?;
    writeln!(solution, "merged_sectors={}", total_sectors)?;
    writeln!(
        solution,
        "fringe_length_sectors={}",
        args.gain_fringe_length
    )?;
    writeln!(solution, "fringe_windows={}", total_windows)?;
    writeln!(solution, "peak_delay_count={}", peak_delay.samples.len())?;
    writeln!(
        solution,
        "peak_delay_samples_median={:+.17e}",
        peak_delay.median_samples
    )?;
    writeln!(
        solution,
        "peak_delay_samples_mad={:+.17e}",
        peak_delay.mad_samples
    )?;
    writeln!(
        solution,
        "peak_delay_samples_min={:+.17e}",
        peak_delay.min_samples
    )?;
    writeln!(
        solution,
        "peak_delay_samples_max={:+.17e}",
        peak_delay.max_samples
    )?;
    writeln!(
        solution,
        "peak_delay_samples_all={}",
        peak_delay
            .samples
            .iter()
            .map(|value| format!("{:+.9e}", value))
            .collect::<Vec<_>>()
            .join(",")
    )?;
    writeln!(solution, "group_delay_s={:+.17e}", group_delay_s)?;
    writeln!(solution, "phase_unit=radian")?;
    writeln!(solution, "selected_model={}", selected_model.search_name())?;
    writeln!(solution, "phase_c0_rad={:+.17e}", fit.c0_rad)?;
    writeln!(
        solution,
        "frinz_corrected_rate_hz={:+.17e}",
        fit.corrected_rate_hz
    )?;
    writeln!(
        solution,
        "frinz_corrected_accel_hz_s={:+.17e}",
        fit.corrected_accel_hz_s
    )?;
    writeln!(solution, "phase_delay_s={:+.17e}", phase_delay_s)?;
    writeln!(
        solution,
        "total_delta_delay_s={:+.17e}",
        total_delta_delay_s
    )?;
    writeln!(solution, "delta_rate_sps={:+.17e}", delta_rate_sps)?;
    writeln!(solution, "delta_accel_sps2={:+.17e}", delta_accel_sps2)?;
    writeln!(solution, "old_delay_at_fit_s={:+.17e}", old_at_fit.delay_s)?;
    writeln!(
        solution,
        "old_rate_at_fit_sps={:+.17e}",
        old_at_fit.rate_sps
    )?;
    writeln!(
        solution,
        "old_accel_at_fit_sps2={:+.17e}",
        old_at_fit.accel_sps2
    )?;
    writeln!(
        solution,
        "group_delay_clock_at_fit_s={:+.17e}",
        group_clock.delay_s
    )?;
    writeln!(
        solution,
        "new_delay_at_fit_s={:+.17e}",
        updated_clock.delay_s
    )?;
    writeln!(
        solution,
        "new_rate_at_fit_sps={:+.17e}",
        updated_clock.rate_sps
    )?;
    writeln!(
        solution,
        "new_accel_at_fit_sps2={:+.17e}",
        updated_clock.accel_sps2
    )?;
    writeln!(
        solution,
        "phase_delay_ambiguity_s={:+.17e}",
        1.0 / obsfreq_hz
    )?;
    writeln!(solution, "input_schedule={}", schedule.display())?;
    writeln!(
        solution,
        "group_delay_schedule={}",
        group_schedule.display()
    )?;
    writeln!(
        solution,
        "corrected_schedule={}",
        corrected_schedule.display()
    )?;
    writeln!(solution, "peak_merged_cor={}", merged.display())?;
    writeln!(solution, "acel_merged_cor={}", delay_on_merged.display())?;
    writeln!(solution, "rate_frinz_fit={}", rate_fit_path.display())?;
    writeln!(solution, "acel_frinz_fit={}", acel_fit_path.display())?;
    writeln!(
        solution,
        "selected_frinz_fit={}",
        selected_fit_path.display()
    )?;
    writeln!(
        solution,
        "rate_candidate_merged_cor={}",
        rate_merged.display()
    )?;
    writeln!(
        solution,
        "acel_candidate_merged_cor={}",
        acel_merged.display()
    )?;
    for (name, stats) in [("rate", &rate_stats), ("acel", &acel_stats)] {
        writeln!(solution, "{name}_residual_count={}", stats.count)?;
        writeln!(
            solution,
            "{name}_phase_std_rad={:+.17e}",
            stats.phase_std_rad
        )?;
        writeln!(
            solution,
            "{name}_phase_rms_rad={:+.17e}",
            stats.phase_rms_rad
        )?;
        writeln!(solution, "{name}_bic={:+.17e}", stats.bic)?;
        writeln!(
            solution,
            "{name}_delay_mad_samples={:+.17e}",
            stats.delay_mad_samples
        )?;
        writeln!(solution, "{name}_rate_rms_hz={:+.17e}", stats.rate_rms_hz)?;
        writeln!(solution, "{name}_median_snr={:+.17e}", stats.median_snr)?;
    }
    writeln!(solution, "resume_file={}", resume_path.display())?;
    solution.flush()?;
    println!(
        "[phasecal] selected {} frinZ output: c0={:+.6e} rad corrected-rate={:+.6e} Hz corrected-acel={:+.6e} Hz/s",
        selected_model.search_name(), fit.c0_rad, fit.corrected_rate_hz,
        fit.corrected_accel_hz_s
    );
    println!(
        "[phasecal] add to {}: group-delay={:+.9e}s phase-delay={:+.9e}s total-delay={:+.9e}s rate={:+.9e}s/s accel={:+.9e}s/s^2",
        args.gain_corrected_key,
        group_delay_s,
        phase_delay_s,
        total_delta_delay_s,
        delta_rate_sps,
        delta_accel_sps2
    );
    println!(
        "[phasecal] intermediate schedule: {}",
        group_schedule.display()
    );
    println!(
        "[phasecal] corrected schedule: {}",
        corrected_schedule.display()
    );

    println!("[phasecal] stage 5/7: final phasecal-on gain correlations");
    for (position, &index) in gain_indices.iter().enumerate() {
        let (_, tag) = process_output_tag(&schedule_meta.processes[index])?;
        let product = cor_product_path(
            &gain_dir,
            &reference_name,
            &corrected_name,
            &tag,
            "gain_phasecal_on",
        );
        let token = format!("on:{tag}");
        if resume.completed.contains(&token)
            && complete_cor_product(&product, &reference_name, &corrected_name, gain_source)?
        {
            println!("[resume] reuse phasecal-on scan {}", tag);
            continue;
        }
        if resume.completed.remove(&token) {
            println!(
                "[resume] phasecal-on scan {} is incomplete; recomputing",
                tag
            );
            write_gain_phasecal_resume(&resume_path, &resume)?;
        }
        println!(
            "[phasecal] publish selected {} candidate as phasecal-on scan {}/{}",
            selected_model.search_name(),
            position + 1,
            gain_indices.len()
        );
        std::fs::copy(&selected_products[position], &product)?;
        if !complete_cor_product(&product, &reference_name, &corrected_name, gain_source)? {
            return Err(format!(
                "phasecal-on gain XCF is missing/incomplete: {}",
                product.display()
            )
            .into());
        }
        resume.completed.insert(token);
        write_gain_phasecal_resume(&resume_path, &resume)?;
    }

    println!("[phasecal] stage 6/7: synthesize corrected target and gain scans");
    for (position, &index) in phase_indices.iter().enumerate() {
        let process = &corrected_meta.processes[index];
        let (_, tag) = process_output_tag(process)?;
        let token = format!("phased:{tag}");
        if resume.completed.contains(&token)
            && complete_phased_raw_product(&base_output, &args.phased_name, &tag)?
        {
            println!("[resume] reuse phased scan {}", tag);
            continue;
        }
        if resume.completed.remove(&token) {
            println!("[resume] phased scan {} is incomplete; recomputing", tag);
            write_gain_phasecal_resume(&resume_path, &resume)?;
        }
        println!(
            "[phasecal] phased scan {}/{} epoch={} object={}",
            position + 1,
            phase_indices.len(),
            process.epoch,
            process.object.as_deref().unwrap_or("-")
        );
        let mut phased_args = args.clone();
        phased_args.schedule = Some(corrected_schedule.clone());
        phased_args.process_index = Some(index);
        phased_args.gain_phasecal = false;
        phased_args.gain_source = None;
        phased_args.phasecal_schedule_output = None;
        phased_args.gain_uncalibrated_schedule = Some(schedule.clone());
        phased_args.gain_correlation_directory = Some(gain_dir.clone());
        phased_args.xcf_only = false;
        phased_args.cor_label_override = None;
        phased_args.compact_logs = position > 0;
        run_once(phased_args, RunMode::PhasedArray, cpu_threads, reader_core)?;
        if !complete_phased_raw_product(&base_output, &args.phased_name, &tag)? {
            return Err(format!("phased raw is missing/incomplete for scan {}", tag).into());
        }
        resume.completed.insert(token);
        write_gain_phasecal_resume(&resume_path, &resume)?;
    }
    resume.completed.insert("workflow:complete".to_string());
    write_gain_phasecal_resume(&resume_path, &resume)?;
    println!("[phasecal] stage 7/7: complete");
    println!("[phasecal] solution file: {}", solution_path.display());
    println!("[phasecal] phasecal-off/on .cor: {}", gain_dir.display());
    println!("[phasecal] resume file: {}", resume_path.display());
    Ok(())
}

fn run_gain_correlation_pair(
    args: &args::Args,
    calibrated_meta: &ifile::IFileData,
    cpu_threads: usize,
    reader_core: Option<core_affinity::CoreId>,
) -> Result<(), DynError> {
    if args.ant1.is_some() || args.ant2.is_some() {
        return Err(
            "gain correlation comparison requires schedule/raw-directory auto-resolution; do not set --ant1/--ant2"
                .into(),
        );
    }
    let uncalibrated_schedule = args
        .gain_uncalibrated_schedule
        .as_ref()
        .ok_or("internal error: missing uncalibrated gain schedule")?;
    let calibrated_schedule = args
        .schedule
        .as_ref()
        .ok_or("gain correlation comparison requires --schedule")?;
    if uncalibrated_schedule == calibrated_schedule {
        return Err("uncalibrated and calibrated gain schedule paths must differ".into());
    }
    let uncalibrated_meta = parse_ifile_cached(uncalibrated_schedule)?;
    let indices = if let Some(index) = args.process_index {
        vec![index]
    } else {
        (0..calibrated_meta.processes.len()).collect::<Vec<_>>()
    };
    if indices.is_empty() {
        return Err("calibrated gain schedule contains no process entries".into());
    }
    if args.process_index.is_none()
        && calibrated_meta.processes.len() != uncalibrated_meta.processes.len()
    {
        return Err("gain comparison XMLs contain different process counts".into());
    }
    for &index in &indices {
        if index >= calibrated_meta.processes.len() || index >= uncalibrated_meta.processes.len() {
            return Err(format!(
                "gain process index {} is absent from one comparison XML",
                index
            )
            .into());
        }
    }

    let output_dir = if let Some(path) = args.gain_correlation_directory.clone() {
        path
    } else {
        args.cor_directory
            .clone()
            .unwrap_or(std::env::current_dir()?)
            .join("gain_correlation")
    };
    std::fs::create_dir_all(&output_dir)?;
    println!("[gain-corr] phase-reference gain comparison enabled");
    println!(
        "[gain-corr] reference={} fixed; corrected={} receives delay calibration; scans={}",
        args.gain_reference_key,
        args.gain_corrected_key,
        indices.len()
    );
    println!(
        "[gain-corr] phasecal-off XML: {}",
        uncalibrated_schedule.display()
    );
    println!(
        "[gain-corr] phasecal-on  XML: {}",
        calibrated_schedule.display()
    );

    for (position, &index) in indices.iter().enumerate() {
        let uncal = ifile::parse_ifile_for_process(uncalibrated_schedule, Some(index))?;
        let calibrated = ifile::parse_ifile_for_process(calibrated_schedule, Some(index))?;
        let (reference_name, corrected_name, clock_off, clock_on) = validate_gain_comparison_scan(
            &uncalibrated_meta.processes[index],
            &calibrated_meta.processes[index],
            &uncal,
            &calibrated,
            &args.gain_reference_key,
            &args.gain_corrected_key,
        )?;
        println!(
            "[gain-corr] scan {}/{} {}-{} epoch={} L-clock off={:?} on={:?}",
            position + 1,
            indices.len(),
            reference_name,
            corrected_name,
            calibrated_meta.processes[index].epoch,
            clock_off,
            clock_on
        );

        for (schedule, label, state) in [
            (
                uncalibrated_schedule,
                "gain_phasecal_off",
                "without gain delay calibration",
            ),
            (
                calibrated_schedule,
                "gain_phasecal_on",
                "with gain delay calibration",
            ),
        ] {
            println!(
                "[gain-corr] scan {}/{}: correlate {}",
                position + 1,
                indices.len(),
                state
            );
            let mut corr_args = args.clone();
            corr_args.schedule = Some(schedule.clone());
            corr_args.process_index = Some(index);
            corr_args.cor_directory = Some(output_dir.clone());
            corr_args.ant1 = None;
            corr_args.ant2 = None;
            corr_args.ant1_name_override = None;
            corr_args.ant2_name_override = None;
            corr_args.phased_diagnostics = false;
            corr_args.phased_validation = false;
            corr_args.phased_validation_npz = None;
            corr_args.gain_uncalibrated_schedule = None;
            corr_args.gain_correlation_directory = None;
            corr_args.xcf_only = true;
            corr_args.cor_label_override = Some(label.to_string());
            corr_args.model_diagnostics = false;
            corr_args.model_sweep = false;
            corr_args.fringe = None;
            corr_args.compact_logs = true;
            run_once(corr_args, RunMode::Corr, cpu_threads, reader_core)?;
        }
    }
    println!(
        "[gain-corr] complete: phasecal-off/on reference-corrected XCF products in {}",
        output_dir.display()
    );
    Ok(())
}

fn run_phased_validation_workflow(
    args: args::Args,
    schedule_meta: &ifile::IFileData,
    cpu_threads: usize,
    reader_core: Option<core_affinity::CoreId>,
) -> Result<(), DynError> {
    let schedule = args
        .schedule
        .as_ref()
        .ok_or("--phased-validation requires --schedule")?;
    if schedule_meta.processes.len() < 3 {
        return Err("--phased-validation requires a three-baseline closure process".into());
    }

    let phase_index = if let Some(index) = args.process_index {
        if index >= schedule_meta.processes.len() {
            return Err(format!(
                "--process-index {} out of range (0..{})",
                index,
                schedule_meta.processes.len().saturating_sub(1)
            )
            .into());
        }
        index
    } else {
        let mut shortest = None::<(usize, f64)>;
        for index in 0..schedule_meta.processes.len() {
            let data = ifile::parse_ifile_for_process(schedule, Some(index))?;
            let xyz1 = data
                .ant1_ecef_m
                .ok_or("validation station 1 is missing ECEF coordinates")?;
            let xyz2 = data
                .ant2_ecef_m
                .ok_or("validation station 2 is missing ECEF coordinates")?;
            let length = ((xyz2[0] - xyz1[0]).powi(2)
                + (xyz2[1] - xyz1[1]).powi(2)
                + (xyz2[2] - xyz1[2]).powi(2))
            .sqrt();
            if shortest.is_none_or(|(_, best)| length < best) {
                shortest = Some((index, length));
            }
        }
        shortest
            .map(|(index, _)| index)
            .ok_or("no validation baseline found")?
    };

    let phase_process = &schedule_meta.processes[phase_index];
    let scan_indices = schedule_meta
        .processes
        .iter()
        .enumerate()
        .filter_map(|(index, process)| {
            same_validation_scan(phase_process, process).then_some(index)
        })
        .collect::<Vec<_>>();
    if scan_indices.len() != 3 {
        return Err(format!(
            "--phased-validation requires exactly three closure baselines in one scan; found {}",
            scan_indices.len()
        )
        .into());
    }
    let mut station_keys = HashSet::new();
    for &index in &scan_indices {
        let (a, b) = process_keys(&schedule_meta.processes[index])?;
        station_keys.insert(a.to_string());
        station_keys.insert(b.to_string());
    }
    if station_keys.len() != 3 {
        return Err(format!(
            "--phased-validation requires exactly three stations; found {}",
            station_keys.len()
        )
        .into());
    }

    let (phase_key1, phase_key2) = process_keys(phase_process)?;
    let validation_key = station_keys
        .iter()
        .find(|key| key.as_str() != phase_key1 && key.as_str() != phase_key2)
        .cloned()
        .ok_or("could not identify independent validation station")?;
    let long1_index = find_process_pair(
        &schedule_meta.processes,
        &scan_indices,
        phase_key1,
        &validation_key,
    )?;
    let long2_index = find_process_pair(
        &schedule_meta.processes,
        &scan_indices,
        phase_key2,
        &validation_key,
    )?;

    let phase_data = ifile::parse_ifile_for_process(schedule, Some(phase_index))?;
    if phase_data.inband.unwrap_or(1) != 1 {
        return Err("--phased-validation currently requires stream/inband=1".into());
    }
    let phase_name1 = station_name_for_key(&phase_data, phase_key1)?.to_string();
    let phase_name2 = station_name_for_key(&phase_data, phase_key2)?.to_string();
    let validation_data = ifile::parse_ifile_for_process(schedule, Some(long1_index))?;
    let validation_name = station_name_for_key(&validation_data, &validation_key)?.to_string();

    let xyz1 = phase_data
        .ant1_ecef_m
        .ok_or("phased station 1 is missing ECEF coordinates")?;
    let xyz2 = phase_data
        .ant2_ecef_m
        .ok_or("phased station 2 is missing ECEF coordinates")?;
    let short_length_m =
        ((xyz2[0] - xyz1[0]).powi(2) + (xyz2[1] - xyz1[1]).powi(2) + (xyz2[2] - xyz1[2]).powi(2))
            .sqrt();
    println!("[validation] unattended three-station workflow enabled");
    println!(
        "[validation] phased pair: {}-{} (keys {}{}, {:.3} m); independent station: {} ({})",
        phase_name1,
        phase_name2,
        phase_key1,
        phase_key2,
        short_length_m,
        validation_name,
        validation_key
    );
    let python = std::env::var("YI_PYTHON").unwrap_or_else(|_| "python3".to_string());
    let numpy_status = Command::new(&python)
        .args(["-c", "import numpy"])
        .status()
        .map_err(|e| format!("failed to start NPZ Python executable '{python}': {e}"))?;
    if !numpy_status.success() {
        return Err(format!(
            "--phased-validation requires NumPy in {} (set YI_PYTHON to another executable)",
            python
        )
        .into());
    }
    println!("[validation] NPZ preflight: {} + NumPy available", python);

    let (_, raw_tag) = epoch_to_yyyydddhhmmss(&phase_process.epoch)?;
    let (epoch_unix, _) = epoch_to_yyyydddhhmmss(&phase_process.epoch)?;
    let total_skip_s = phase_process.skip_sec + args.skip;
    let output_tag = unix_seconds_to_yyyydddhhmmss(epoch_unix + total_skip_s.round() as i64)?;
    let output_dir = args
        .cor_directory
        .clone()
        .unwrap_or(std::env::current_dir()?);
    std::fs::create_dir_all(&output_dir)?;
    let phased_name = sanitize_file_token(&args.phased_name);
    let phased_raw = output_dir.join(format!("{phased_name}_{output_tag}.raw"));

    println!("[validation] stage 1/4: synthesize phased raw and short-baseline diagnostics");
    let mut synth_args = args.clone();
    synth_args.process_index = Some(phase_index);
    synth_args.phased_validation = false;
    synth_args.phased_validation_npz = None;
    synth_args.phased_diagnostics = true;
    synth_args.compact_logs = false;
    run_once(synth_args, RunMode::PhasedArray, cpu_threads, reader_core)?;

    let phased_meta_path = phased_raw.with_extension("raw.meta");
    let phased_meta = read_to_string(&phased_meta_path)?;
    let reference_name = meta_value(&phased_meta, "reference_station")
        .ok_or("phased metadata is missing reference_station")?;
    let reference_key = if reference_name == phase_name1 {
        phase_key1
    } else if reference_name == phase_name2 {
        phase_key2
    } else {
        return Err(format!(
            "phased reference station '{}' does not match {} or {}",
            reference_name, phase_name1, phase_name2
        )
        .into());
    };
    let weight1 = meta_value(&phased_meta, "weight_ant1")
        .ok_or("phased metadata is missing weight_ant1")?
        .parse::<f64>()?;
    let weight2 = meta_value(&phased_meta, "weight_ant2")
        .ok_or("phased metadata is missing weight_ant2")?
        .parse::<f64>()?;

    let validation_dir = output_dir.join("phased_validation");
    std::fs::create_dir_all(&validation_dir)?;
    println!(
        "[validation] stage 2/4: correlate both component stations with {}",
        validation_name
    );
    for &index in &[long1_index, long2_index] {
        let mut corr_args = args.clone();
        corr_args.process_index = Some(index);
        corr_args.phased_validation = false;
        corr_args.phased_validation_npz = None;
        corr_args.phased_diagnostics = false;
        corr_args.cor_directory = Some(validation_dir.clone());
        corr_args.ant1 = None;
        corr_args.ant2 = None;
        corr_args.ant1_name_override = None;
        corr_args.ant2_name_override = None;
        corr_args.compact_logs = true;
        run_once(corr_args, RunMode::Corr, cpu_threads, reader_core)?;
    }

    println!(
        "[validation] stage 3/4: correlate {} with {}",
        phased_name, validation_name
    );
    let reference_long_index = find_process_pair(
        &schedule_meta.processes,
        &scan_indices,
        reference_key,
        &validation_key,
    )?;
    let reference_long_data = ifile::parse_ifile_for_process(schedule, Some(reference_long_index))?;
    let raw_dir = args
        .raw_directory
        .as_ref()
        .ok_or("--phased-validation requires --raw-directory")?;
    let validation_raw = raw_dir.join(format!("{}_{}.raw", validation_name, raw_tag));
    if !validation_raw.is_file() {
        return Err(format!(
            "validation-station raw file not found: {}",
            validation_raw.display()
        )
        .into());
    }
    let reference_is_ant1 = reference_long_data.ant1_station_key.as_deref() == Some(reference_key);
    let mut phased_corr_args = args.clone();
    phased_corr_args.process_index = Some(reference_long_index);
    phased_corr_args.phased_validation = false;
    phased_corr_args.phased_validation_npz = None;
    phased_corr_args.phased_diagnostics = false;
    phased_corr_args.cor_directory = Some(validation_dir.clone());
    phased_corr_args.compact_logs = true;
    if reference_is_ant1 {
        phased_corr_args.ant1 = Some(phased_raw.clone());
        phased_corr_args.ant2 = Some(validation_raw);
        phased_corr_args.ant1_name_override = Some(phased_name.clone());
        phased_corr_args.ant2_name_override = None;
    } else {
        phased_corr_args.ant1 = Some(validation_raw);
        phased_corr_args.ant2 = Some(phased_raw.clone());
        phased_corr_args.ant1_name_override = None;
        phased_corr_args.ant2_name_override = Some(phased_name.clone());
    }
    // The reference station supplies coordinates and clock. The recorder LO,
    // sideband, levels and bit order belong to the station selected for output.
    let prefix = if reference_is_ant1 { "ant1" } else { "ant2" };
    use_phased_recording_format(&mut phased_corr_args, prefix, &phased_meta, true)?;
    run_once(phased_corr_args, RunMode::Corr, cpu_threads, reader_core)?;

    let stream_label = phase_data.stream_label.as_deref().unwrap_or("phasedarray");
    let long1_data = ifile::parse_ifile_for_process(schedule, Some(long1_index))?;
    let long2_data = ifile::parse_ifile_for_process(schedule, Some(long2_index))?;
    let long1_left = long1_data
        .ant1_station_name
        .as_deref()
        .ok_or("long baseline 1 missing ant1 name")?;
    let long1_right = long1_data
        .ant2_station_name
        .as_deref()
        .ok_or("long baseline 1 missing ant2 name")?;
    let long2_left = long2_data
        .ant1_station_name
        .as_deref()
        .ok_or("long baseline 2 missing ant1 name")?;
    let long2_right = long2_data
        .ant2_station_name
        .as_deref()
        .ok_or("long baseline 2 missing ant2 name")?;
    let beam_left = if reference_is_ant1 {
        phased_name.as_str()
    } else {
        validation_name.as_str()
    };
    let beam_right = if reference_is_ant1 {
        validation_name.as_str()
    } else {
        phased_name.as_str()
    };
    let short_xcf = cor_product_path(
        &output_dir,
        &phase_name1,
        &phase_name2,
        &output_tag,
        "phasedarray",
    );
    let short_acf1 = cor_product_path(
        &output_dir,
        &phase_name1,
        &phase_name1,
        &output_tag,
        "phasedarray",
    );
    let short_acf2 = cor_product_path(
        &output_dir,
        &phase_name2,
        &phase_name2,
        &output_tag,
        "phasedarray",
    );
    let beam_prequant_acf = cor_product_path(
        &output_dir,
        &phased_name,
        &phased_name,
        &output_tag,
        "phasedarray",
    );
    let long1_xcf = cor_product_path(
        &validation_dir,
        long1_left,
        long1_right,
        &output_tag,
        stream_label,
    );
    let long2_xcf = cor_product_path(
        &validation_dir,
        long2_left,
        long2_right,
        &output_tag,
        stream_label,
    );
    let h_acf = cor_product_path(
        &validation_dir,
        &validation_name,
        &validation_name,
        &output_tag,
        stream_label,
    );
    let beam_xcf = cor_product_path(
        &validation_dir,
        beam_left,
        beam_right,
        &output_tag,
        stream_label,
    );
    let beam_acf = cor_product_path(
        &validation_dir,
        &phased_name,
        &phased_name,
        &output_tag,
        stream_label,
    );

    println!("[validation] stage 4/4: build complete visibility NPZ");
    let npz_path = args.phased_validation_npz.clone().unwrap_or_else(|| {
        output_dir.join(format!(
            "{}_{}_visibility_validation.npz",
            phased_name, output_tag
        ))
    });
    if let Some(parent) = npz_path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let validator_path = validation_dir.join(".phased_visibility_validation.py");
    std::fs::write(
        &validator_path,
        include_str!("../tools/phased_visibility_validation.py"),
    )?;
    let status = Command::new(&python)
        .arg(&validator_path)
        .arg("--y32-y34")
        .arg(&short_xcf)
        .arg("--y32-h")
        .arg(&long1_xcf)
        .arg("--y34-h")
        .arg(&long2_xcf)
        .arg("--y66-h")
        .arg(&beam_xcf)
        .arg("--y32-acf")
        .arg(&short_acf1)
        .arg("--y34-acf")
        .arg(&short_acf2)
        .arg("--h-acf")
        .arg(&h_acf)
        .arg("--y66-acf")
        .arg(&beam_acf)
        .arg("--y66-prequant-acf")
        .arg(&beam_prequant_acf)
        .arg("--output")
        .arg(&npz_path)
        .arg("--y32-name")
        .arg(&phase_name1)
        .arg("--y34-name")
        .arg(&phase_name2)
        .arg("--h-name")
        .arg(&validation_name)
        .arg("--y66-name")
        .arg(&phased_name)
        .arg("--weight-y32")
        .arg(weight1.to_string())
        .arg("--weight-y34")
        .arg(weight2.to_string())
        .status()?;
    let _ = std::fs::remove_file(&validator_path);
    if !status.success() {
        return Err(format!("NPZ validator exited with status {status}").into());
    }
    println!(
        "[validation] complete: raw={} cor-dir={} npz={}",
        phased_raw.display(),
        validation_dir.display(),
        npz_path.display()
    );
    Ok(())
}

fn run_once(
    args: args::Args,
    run_mode: RunMode,
    cpu_threads: usize,
    reader_core: Option<core_affinity::CoreId>,
) -> Result<(), DynError> {
    run_once_prepared(args, run_mode, cpu_threads, reader_core, None)
}

fn run_once_prepared(
    mut args: args::Args,
    run_mode: RunMode,
    cpu_threads: usize,
    reader_core: Option<core_affinity::CoreId>,
    schedule: Option<Arc<ifile::IFileData>>,
) -> Result<(), DynError> {
    let run_started = Instant::now();
    let concise_console = matches!(run_mode, RunMode::Corr) && runtime_log::is_active();
    if concise_console {
        // Console routing is independent of detail collection: keep every scan complete.
        args.compact_logs = false;
    }
    let fringe_interval_s = args.fringe;
    if let Some(v) = fringe_interval_s {
        if !v.is_finite() || v <= 0.0 {
            return Err("--fringe interval must be a positive finite number of seconds".into());
        }
        if !matches!(run_mode, RunMode::Corr) {
            return Err("--fringe requires yi-corr because it uses XCF spectra".into());
        }
    }
    let write_raw = matches!(run_mode, RunMode::PhasedArray);
    // Phased diagnostics preserve the complete input-pair visibility set from
    // the very same aligned FFTs used to form the virtual station. This makes
    // the phasing result independently testable without re-correlating the
    // short baseline in a separate yi-corr run.
    let phased_diagnostics = write_raw && args.phased_diagnostics;
    let write_acf_cor = (matches!(run_mode, RunMode::Corr) && !args.xcf_only) || phased_diagnostics;
    let write_xcf_cor = matches!(run_mode, RunMode::Corr) || phased_diagnostics;
    let if_d = if schedule.is_some() {
        schedule
    } else if let Some(p) = &args.schedule {
        let is_xml = p
            .extension()
            .and_then(|s| s.to_str())
            .map(|s| s.eq_ignore_ascii_case("xml"))
            .unwrap_or(false);
        if !is_xml {
            return Err("--schedule must point to a .xml file".into());
        }
        Some(parse_schedule_args(&args, args.process_index)?)
    } else {
        None
    };
    let selected_process = if let Some(meta) = if_d.as_ref() {
        if let Some(idx) = args.process_index {
            Some(meta.processes.get(idx).cloned().ok_or_else(|| {
                format!(
                    "--process-index {} out of range (0..{})",
                    idx,
                    meta.processes.len().saturating_sub(1)
                )
            })?)
        } else {
            meta.processes.first().cloned()
        }
    } else {
        None
    };
    if let (Some(idx), Some(p)) = (args.process_index, selected_process.as_ref()) {
        println!(
            "[info] Selected process index {}: epoch={} skip={} length={}",
            idx,
            p.epoch,
            p.skip_sec,
            p.length_sec
                .map(|v| format!("{v:.3}"))
                .unwrap_or_else(|| "-".to_string())
        );
    }
    let fft_len = args
        .fft
        .or_else(|| if_d.as_ref().and_then(|d| d.fft))
        .unwrap_or(args::DEFAULT_FFT);

    let ep_i = args
        .epoch
        .clone()
        .or_else(|| selected_process.as_ref().map(|p| p.epoch.clone()))
        .or_else(|| if_d.as_ref().and_then(|d| d.epoch.clone()))
        .unwrap_or("2000".into());
    let (a1p, a2p, _, input_tag) = resolve_input_paths(&args, &ep_i, if_d.as_deref())?;
    let phased_inputs = [phased_input_metadata(&a1p)?, phased_input_metadata(&a2p)?];
    for (meta, prefix) in phased_inputs.iter().zip(["ant1", "ant2"]) {
        if let Some(meta) = meta {
            use_phased_recording_format(&mut args, prefix, meta, false)?;
        }
    }
    let bit_a = args.bin.clone();
    let bit1_def = if_d.as_ref().and_then(|d| d.ant1_bit).unwrap_or(2);
    let bit2_def = if_d.as_ref().and_then(|d| d.ant2_bit).unwrap_or(2);
    let (bit1, bit2): (usize, usize) =
        resolve_per_antenna_config_with_defaults(&bit_a, bit1_def, bit2_def, |s: &str| {
            Ok(s.parse()?)
        })?;
    if [bit1, bit2]
        .iter()
        .any(|&b| !(1..=32).contains(&b) || b >= usize::BITS as usize)
    {
        return Err("invalid bit depth for 32-bit input words".into());
    }
    let level_src = args.level.clone();
    let level_args = normalize_level_args(&level_src, bit1, bit2)?;
    let lv1_def = if_d
        .as_ref()
        .and_then(|d| d.ant1_level.clone())
        .unwrap_or("-1.5,-0.5,0.5,1.5".into());
    let lv2_def = if_d
        .as_ref()
        .and_then(|d| d.ant2_level.clone())
        .unwrap_or("-1.5,-0.5,0.5,1.5".into());
    let (lv1_s, lv2_s): (String, String) =
        resolve_per_antenna_config_with_defaults(&level_args, lv1_def, lv2_def, |s: &str| {
            Ok(s.to_string())
        })?;
    let (levels1, levels2) = (
        Arc::new(parse_levels(bit1, &lv1_s)?),
        Arc::new(parse_levels(bit2, &lv2_s)?),
    );
    let level_power1 = quantization_mean_power(levels1.as_ref(), "ant1")?;
    let level_power2 = quantization_mean_power(levels2.as_ref(), "ant2")?;
    let ds_s = DEFAULT_SHUFFLE_IN
        .iter()
        .map(|v| v.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let shuffle_src = args.shuffle_in.clone();
    let shuffle_args = normalize_shuffle_args(&shuffle_src)?;
    let sh1_def = if_d
        .as_ref()
        .and_then(|d| d.ant1_shuffle.clone())
        .unwrap_or(ds_s.clone());
    let sh2_def = if_d
        .as_ref()
        .and_then(|d| d.ant2_shuffle.clone())
        .unwrap_or(ds_s);
    let (sh1_s, sh2_s): (String, String) =
        resolve_per_antenna_config_with_defaults(&shuffle_args, sh1_def, sh2_def, |s: &str| {
            Ok(s.to_string())
        })?;
    let (sh1, sh2) = (
        Arc::new(parse_shuffle(&sh1_s)?),
        Arc::new(parse_shuffle(&sh2_s)?),
    );
    let sh1_ext: Vec<usize> = sh1_s
        .split(',')
        .map(|v| v.trim().parse::<usize>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| format!("invalid ant1 shuffle display map: {e}"))?;
    let sh2_ext: Vec<usize> = sh2_s
        .split(',')
        .map(|v| v.trim().parse::<usize>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| format!("invalid ant2 shuffle display map: {e}"))?;

    let sb_a = args.sideband.clone();
    let sb1_def = if_d
        .as_ref()
        .and_then(|d| d.ant1_sideband.clone())
        .unwrap_or("USB".into());
    let sb2_def = if_d
        .as_ref()
        .and_then(|d| d.ant2_sideband.clone())
        .unwrap_or("USB".into());
    let (sb1_s, sb2_s): (String, String) =
        resolve_per_antenna_config_with_defaults(&sb_a, sb1_def, sb2_def, |s: &str| {
            Ok(s.to_uppercase())
        })?;
    let (lsb1_raw, lsb2_raw) = (sb1_s.as_str() == "LSB", sb2_s.as_str() == "LSB");
    let lsb1 = ant_lsb_override(lsb1_raw, "YI_ANT1_LSB_TO_USB");
    let lsb2 = ant_lsb_override(lsb2_raw, "YI_ANT2_LSB_TO_USB");
    let (tsys1, tsys2) = resolve_per_antenna_config(&args.tsys, 1.0, |s| Ok(s.parse()?))?;
    let (dia1, dia2) = resolve_per_antenna_config(&args.diameter, 0.0, |s| Ok(s.parse()?))?;
    let (eta1, eta2) = resolve_per_antenna_config(&args.eta, 0.65, |s| Ok(s.parse()?))?;
    let (gain1, gain2) = resolve_per_antenna_config(&args.gain, 1.0, |s| Ok(s.parse()?))?;
    let (sefd1, sefd2) = resolve_per_antenna_config(&args.sefd, 0.0, |s| Ok(s.parse()?))?;

    let common_fs = if_d
        .as_ref()
        .and_then(|d| d.sampling_hz)
        .unwrap_or(args.sampling * 1e6);
    let fs1 = if_d
        .as_ref()
        .and_then(|d| d.ant1_sampling_hz)
        .unwrap_or(common_fs);
    let fs2 = if_d
        .as_ref()
        .and_then(|d| d.ant2_sampling_hz)
        .unwrap_or(common_fs);
    let band_plan = bandpass::BandPlan::new(fft_len, [fs1, fs2], [fs1 / 2.0, fs2 / 2.0])?;
    let fs = band_plan.output_sampling_hz;
    let [fft_len1, fft_len2] = band_plan.fft;
    if band_plan.unequal() && matches!(run_mode, RunMode::PhasedArray) {
        return Err("unequal station sampling is currently supported by yi-corr only; phased raw synthesis requires equal station sampling".into());
    }
    if let Ok(value) = std::env::var("YI_ANT2_GRID_OFFSET") {
        if !value.trim().is_empty() && value.trim().parse::<isize>() != Ok(0) {
            return Err("YI_ANT2_GRID_OFFSET is obsolete; unset it and specify measured RF origins with the schedule frequency and station rotations in Hz".into());
        }
    }
    let obs_mhz = if_d
        .as_ref()
        .and_then(|d| d.obsfreq_mhz)
        .unwrap_or(args.obsfreq);
    let input_source = selected_process
        .as_ref()
        .and_then(|process| process.object.as_deref())
        .or_else(|| if_d.as_ref().and_then(|data| data.source.as_deref()))
        .unwrap_or("-");
    println!(
        "[info] Input files: source={} epoch={} tag={} ANT1={} ANT2={}",
        input_source,
        ep_i,
        input_tag,
        a1p.display(),
        a2p.display()
    );
    let (sector_epoch_s, sector_epoch_fraction) = cor::epoch_seconds_parts(&ep_i)?;
    let epoch = (sector_epoch_s, sector_epoch_fraction);
    let first_samples = [
        phased_input_origin(phased_inputs[0].as_deref(), epoch, fs1)?,
        phased_input_origin(phased_inputs[1].as_deref(), epoch, fs2)?,
    ];
    let c_unix_base = sector_epoch_s + sector_epoch_fraction.round() as i64;
    let process_epoch_tag = unix_seconds_to_yyyydddhhmmss(c_unix_base)?;
    let ant1_ecef = if_d
        .as_ref()
        .and_then(|d| d.ant1_ecef_m)
        .unwrap_or(geom::YAMAGU32_ECEF);
    let ant2_ecef = if_d
        .as_ref()
        .and_then(|d| d.ant2_ecef_m)
        .unwrap_or(geom::YAMAGU34_ECEF);

    let schedule_param_source_xml = if_d.is_some();
    let model_time_offset_s = if schedule_param_source_xml {
        if_d.as_ref()
            .and_then(|d| d.model_time_offset_s)
            .unwrap_or(args::DEFAULT_MODEL_TIME_OFFSET_S)
    } else {
        args.model_time_offset
    };
    let dut1_s = if schedule_param_source_xml {
        if_d.as_ref().and_then(|d| d.dut1_s).unwrap_or(0.0)
    } else {
        args.dut1
    };
    let tt_utc_s = if schedule_param_source_xml {
        if_d.as_ref().and_then(|d| d.tt_utc_s).unwrap_or(69.184)
    } else {
        args.tt_utc
    };
    let xp_arcsec = if schedule_param_source_xml {
        if_d.as_ref().and_then(|d| d.xp_arcsec).unwrap_or(0.0)
    } else {
        args.xp
    };
    let yp_arcsec = if schedule_param_source_xml {
        if_d.as_ref().and_then(|d| d.yp_arcsec).unwrap_or(0.0)
    } else {
        args.yp
    };

    let explicit_xml_eop = if schedule_param_source_xml {
        if_d.as_ref().is_some_and(|d| {
            d.dut1_s.is_some()
                || d.tt_utc_s.is_some()
                || d.xp_arcsec.is_some()
                || d.yp_arcsec.is_some()
        })
    } else {
        false
    };
    let explicit_env_eop = ["YI_DUT1_S", "YI_TT_UTC_S", "YI_XP_ARCSEC", "YI_YP_ARCSEC"]
        .iter()
        .all(|name| std::env::var_os(name).is_some());
    let eop_mode = std::env::var("YI_EOP_MODE")
        .unwrap_or_else(|_| "auto".to_string())
        .to_ascii_lowercase();
    if !matches!(eop_mode.as_str(), "auto" | "strict" | "none") {
        return Err(format!("invalid YI_EOP_MODE='{eop_mode}' (use auto, strict, or none)").into());
    }
    let mut dut1_s = dut1_s;
    let mut tt_utc_s = tt_utc_s;
    let mut xp_arcsec = xp_arcsec;
    let mut yp_arcsec = yp_arcsec;
    if !explicit_xml_eop && !explicit_env_eop && eop_mode != "none" {
        let eop_path = if_d
            .as_ref()
            .and_then(|d| d.eop_file.clone())
            .or_else(|| std::env::var_os("YI_EOP_FILE").map(PathBuf::from))
            .or_else(|| {
                let default = PathBuf::from("data/eop/finals2000A.data");
                default.exists().then_some(default)
            });
        if let Some(path) = eop_path {
            match eop::interpolate_finals2000a(&path, geom::parse_epoch_to_mjd(&ep_i)?) {
                Ok(v) => {
                    dut1_s = v.dut1_s;
                    tt_utc_s = v.tt_utc_s;
                    xp_arcsec = v.xp_arcsec;
                    yp_arcsec = v.yp_arcsec;
                    println!(
                        "[info] EOP file: {} MJD {:.1}..{:.1} {}..{} -> DUT1={:+.6}s TT-UTC={:+.6}s xp={:+.6}arcsec yp={:+.6}arcsec",
                        v.source,
                        v.mjd0,
                        v.mjd1,
                        v.kind0.as_str(),
                        v.kind1.as_str(),
                        dut1_s,
                        tt_utc_s,
                        xp_arcsec,
                        yp_arcsec
                    );
                }
                Err(e) if eop_mode == "strict" => return Err(e),
                Err(e) => {
                    println!(
                        "[warn] EOP file unavailable for this epoch ({e}); using fallback DUT1/TT-UTC/xp/yp"
                    );
                }
            }
        } else if eop_mode == "strict" {
            return Err("YI_EOP_MODE=strict requires XML <eop file=...>, YI_EOP_FILE, or data/eop/finals2000A.data".into());
        } else {
            println!(
                "[warn] no EOP file specified/found; using fallback DUT1/TT-UTC/xp/yp (YI_EOP_MODE=auto)"
            );
        }
    }

    let dut1_s = env_f64_override("YI_DUT1_S", dut1_s)?;
    let tt_utc_s = env_f64_override("YI_TT_UTC_S", tt_utc_s)?;
    let xp_arcsec = env_f64_override("YI_XP_ARCSEC", xp_arcsec)?;
    let yp_arcsec = env_f64_override("YI_YP_ARCSEC", yp_arcsec)?;

    let mut gdi: Option<GDI> = None;
    struct GDI {
        ra: f64,
        dec: f64,
        ra_raw: f64,
        dec_raw: f64,
        ra_header: f64,
        dec_header: f64,
        mjd: f64,
    }
    let (mut gd0, mut gr0, mut ga0) = (0.0, 0.0, 0.0);
    let ra_in = args
        .ra
        .clone()
        .or_else(|| selected_process.as_ref().and_then(|p| p.ra.clone()))
        .or_else(|| if_d.as_ref().map(|d| d.ra.clone()));
    let dec_in = args
        .dec
        .clone()
        .or_else(|| selected_process.as_ref().and_then(|p| p.dec.clone()))
        .or_else(|| if_d.as_ref().map(|d| d.dec.clone()));
    let earth_orientation = geom::EarthOrientation {
        dut1_s,
        tt_minus_utc_s: tt_utc_s,
        xp_arcsec,
        yp_arcsec,
    };
    let delay_model = std::env::var("YI_GEOM_DELAY_MODE").unwrap_or_default();
    let geom_delay_mode = match delay_model.trim().to_ascii_lowercase().as_str() {
        "" | "default" | "vlbi-minus" | "barycentric-minus" | "first-order-minus" => {
            geom::GeometricDelayMode::VlbiMinus
        }
        "anchored" | "mixed" => geom::GeometricDelayMode::Anchored,
        "bary" | "barycentric" | "absolute-barycentric" => geom::GeometricDelayMode::Barycentric,
        "vlbi-plus" | "barycentric-plus" | "first-order-plus" | "vlbi" => {
            geom::GeometricDelayMode::VlbiPlus
        }
        "geo" | "geocentric" | "absolute-geocentric" => geom::GeometricDelayMode::Geocentric,
        other => {
            return Err(format!(
                "invalid YI_GEOM_DELAY_MODE='{other}' (use anchored, barycentric, vlbi-minus, vlbi-plus, or geocentric)"
            )
            .into());
        }
    };
    let source_model = std::env::var("YI_SOURCE_VECTOR_MODE").unwrap_or_default();
    let source_vector_mode = match source_model.trim().to_ascii_lowercase().as_str() {
        "" | "default" | "pnm" | "pnm-gast" | "true-gast" => geom::SourceVectorMode::PnmGast,
        "mean" | "mean-gast" | "precess-gast" => geom::SourceVectorMode::MeanGast,
        "pnm-era" | "era" | "c2t" | "c2t-era" => geom::SourceVectorMode::PnmEra,
        other => {
            return Err(format!(
                "invalid YI_SOURCE_VECTOR_MODE='{other}' (use mean-gast, pnm-gast, or pnm-era)"
            )
            .into());
        }
    };
    if let (Some(ra_s), Some(dec_s)) = (ra_in, dec_in) {
        let (ra_raw, dec_raw, mjd) = (
            geom::parse_ra(&ra_s)?,
            geom::parse_dec(&dec_s)?,
            geom::parse_epoch_to_mjd(&ep_i)?,
        );
        // Input sky coordinates are J2000; precess to date for the delay model.
        // Keep the original J2000 coordinates for .cor headers separately.
        let mjd_tt = mjd + tt_utc_s / 86400.0;
        let (ra, dec) = geom::precess_j2000_to_mean_of_date(ra_raw, dec_raw, mjd_tt);
        let (ra_model, dec_model) = match source_vector_mode {
            geom::SourceVectorMode::MeanGast => (ra, dec),
            geom::SourceVectorMode::PnmGast | geom::SourceVectorMode::PnmEra => (ra_raw, dec_raw),
        };
        let (_, _, gd, gr, ga) = geom::calculate_geometric_delay_and_derivatives_full_with_eop(
            ant1_ecef,
            ant2_ecef,
            ra_model,
            dec_model,
            mjd,
            mjd,
            earth_orientation,
            geom_delay_mode,
            source_vector_mode,
        );
        gdi = Some(GDI {
            ra,
            dec,
            ra_raw,
            dec_raw,
            ra_header: ra_raw,
            dec_header: dec_raw,
            mjd,
        });
        (gd0, gr0, ga0) = (gd, gr, ga);
    }
    let clock_delay_rel_legacy_s = if_d.as_ref().and_then(|d| d.clock_delay_s).unwrap_or(0.0);
    let clock_rate_rel_legacy_sps = if_d.as_ref().and_then(|d| d.clock_rate_sps).unwrap_or(0.0);
    let clock_accel_rel_legacy_sps2 = if_d
        .as_ref()
        .and_then(|d| d.clock_accel_sps2)
        .unwrap_or(0.0);
    let clock_jerk_rel_legacy_sps3 = if_d.as_ref().and_then(|d| d.clock_jerk_sps3).unwrap_or(0.0);
    let clock_snap_rel_legacy_sps4 = if_d.as_ref().and_then(|d| d.clock_snap_sps4).unwrap_or(0.0);
    let clock1_delay_base_s = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_delay_s)
        .unwrap_or(0.0);
    let clock2_delay_base_s = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_delay_s)
        .unwrap_or(clock1_delay_base_s + clock_delay_rel_legacy_s);
    let clock1_rate_sps = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_rate_sps)
        .unwrap_or(0.0);
    let clock2_rate_sps = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_rate_sps)
        .unwrap_or(clock1_rate_sps + clock_rate_rel_legacy_sps);
    let clock1_rate_raw_sps = clock1_rate_sps;
    let clock2_rate_raw_sps = clock2_rate_sps;
    let clock1_accel_sps2_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_accel_sps2)
        .unwrap_or(0.0);
    let clock2_accel_sps2_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_accel_sps2)
        .unwrap_or(clock1_accel_sps2_from_meta + clock_accel_rel_legacy_sps2);
    let clock1_jerk_sps3_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_jerk_sps3)
        .unwrap_or(0.0);
    let clock2_jerk_sps3_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_jerk_sps3)
        .unwrap_or(clock1_jerk_sps3_from_meta + clock_jerk_rel_legacy_sps3);
    let clock1_snap_sps4_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_snap_sps4)
        .unwrap_or(0.0);
    let clock2_snap_sps4_from_meta = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_snap_sps4)
        .unwrap_or(clock1_snap_sps4_from_meta + clock_snap_rel_legacy_sps4);
    let clock1_accel_raw_sps2 = clock1_accel_sps2_from_meta;
    let clock2_accel_raw_sps2 = clock2_accel_sps2_from_meta;
    let clock1_jerk_raw_sps3 = clock1_jerk_sps3_from_meta;
    let clock2_jerk_raw_sps3 = clock2_jerk_sps3_from_meta;
    let clock1_snap_raw_sps4 = clock1_snap_sps4_from_meta;
    let clock2_snap_raw_sps4 = clock2_snap_sps4_from_meta;
    let clock1_epoch = if_d
        .as_ref()
        .and_then(|d| d.ant1_clock_epoch.as_deref())
        .map(|s| s.to_string());
    let clock2_epoch = if_d
        .as_ref()
        .and_then(|d| d.ant2_clock_epoch.as_deref())
        .map(|s| s.to_string());
    let parse_clock_epoch_offset = |station: &str,
                                    ep: Option<&str>|
     -> Result<Option<f64>, DynError> {
        let Some(ep) = ep else {
            return Ok(None);
        };
        let ep_trim = ep.trim();
        match ep_trim.to_ascii_lowercase().as_str() {
            "" | "process" | "process-epoch" | "scan" | "scan-epoch" | "current" => Ok(Some(0.0)),
            _ => {
                let (clock_unix, clock_fraction) = cor::epoch_seconds_parts(ep_trim)
                    .map_err(|e| format!("invalid {station} clock epoch '{}': {}", ep_trim, e))?;
                Ok(Some(
                    (sector_epoch_s - clock_unix) as f64 + (sector_epoch_fraction - clock_fraction),
                ))
            }
        }
    };
    let clock1_epoch_offset_s = parse_clock_epoch_offset("ant1", clock1_epoch.as_deref())?;
    let clock2_epoch_offset_s = parse_clock_epoch_offset("ant2", clock2_epoch.as_deref())?;
    let clock_epoch_mode = match std::env::var("YI_CLOCK_EPOCH_MODE") {
        Ok(v) => match v.trim().to_ascii_lowercase().as_str() {
            "" | "process" | "process-epoch" | "frinz" | "residual" => "process",
            "clock" | "clock-epoch" | "propagate" | "absolute" => "clock",
            other => {
                return Err(
                    format!("invalid YI_CLOCK_EPOCH_MODE='{other}' (use process or clock)").into(),
                )
            }
        },
        Err(_) => "clock",
    };
    let propagate_clock_epoch = clock_epoch_mode == "clock";

    // XML clock terms are defined at their own clock epoch.  Propagate them to
    // the process epoch before per-frame evaluation.  Use
    // YI_CLOCK_EPOCH_MODE=process only for empirical frinZ residual corrections
    // that have already been solved at the process epoch.
    let clock1_dt0 = if propagate_clock_epoch {
        clock1_epoch_offset_s.unwrap_or(0.0)
    } else {
        0.0
    };
    let clock2_dt0 = if propagate_clock_epoch {
        clock2_epoch_offset_s.unwrap_or(0.0)
    } else {
        0.0
    };
    let clock1_dt0_2 = clock1_dt0 * clock1_dt0;
    let clock1_dt0_3 = clock1_dt0_2 * clock1_dt0;
    let clock1_dt0_4 = clock1_dt0_2 * clock1_dt0_2;
    let clock2_dt0_2 = clock2_dt0 * clock2_dt0;
    let clock2_dt0_3 = clock2_dt0_2 * clock2_dt0;
    let clock2_dt0_4 = clock2_dt0_2 * clock2_dt0_2;
    let clock1_delay_s = clock1_delay_base_s
        + clock1_rate_sps * clock1_dt0
        + 0.5 * clock1_accel_sps2_from_meta * clock1_dt0_2
        + (1.0 / 6.0) * clock1_jerk_sps3_from_meta * clock1_dt0_3
        + (1.0 / 24.0) * clock1_snap_sps4_from_meta * clock1_dt0_4;
    let clock2_delay_s = clock2_delay_base_s
        + clock2_rate_sps * clock2_dt0
        + 0.5 * clock2_accel_sps2_from_meta * clock2_dt0_2
        + (1.0 / 6.0) * clock2_jerk_sps3_from_meta * clock2_dt0_3
        + (1.0 / 24.0) * clock2_snap_sps4_from_meta * clock2_dt0_4;
    let clock1_rate_sps = clock1_rate_sps
        + clock1_accel_sps2_from_meta * clock1_dt0
        + 0.5 * clock1_jerk_sps3_from_meta * clock1_dt0_2
        + (1.0 / 6.0) * clock1_snap_sps4_from_meta * clock1_dt0_3;
    let clock2_rate_sps = clock2_rate_sps
        + clock2_accel_sps2_from_meta * clock2_dt0
        + 0.5 * clock2_jerk_sps3_from_meta * clock2_dt0_2
        + (1.0 / 6.0) * clock2_snap_sps4_from_meta * clock2_dt0_3;
    let clock1_accel_sps2_from_meta = clock1_accel_sps2_from_meta
        + clock1_jerk_sps3_from_meta * clock1_dt0
        + 0.5 * clock1_snap_sps4_from_meta * clock1_dt0_2;
    let clock2_accel_sps2_from_meta = clock2_accel_sps2_from_meta
        + clock2_jerk_sps3_from_meta * clock2_dt0
        + 0.5 * clock2_snap_sps4_from_meta * clock2_dt0_2;
    let clock1_jerk_sps3_from_meta =
        clock1_jerk_sps3_from_meta + clock1_snap_sps4_from_meta * clock1_dt0;
    let clock2_jerk_sps3_from_meta =
        clock2_jerk_sps3_from_meta + clock2_snap_sps4_from_meta * clock2_dt0;
    // Optional relative clock polynomial offsets for engineering tests.
    // Production clock acceleration should be supplied in XML / ifile metadata.
    // These offsets are applied with t=0 at the process epoch and
    // t=skip+local_time in per-frame evaluation.
    let parse_env_f64 = |name: &str, default: f64| -> Result<f64, DynError> {
        match std::env::var(name) {
            Ok(v) => v
                .trim()
                .parse::<f64>()
                .map_err(|e| format!("invalid {name}='{v}': {e}").into()),
            Err(_) => Ok(default),
        }
    };
    let rel_clock_delay_offset_s = parse_env_f64("YI_REL_CLOCK_DELAY_S", 0.0)?;
    let rel_clock_rate_offset_sps = parse_env_f64("YI_REL_CLOCK_RATE_SPS", 0.0)?;
    let rel_clock_accel_sps2 = parse_env_f64("YI_REL_CLOCK_ACCEL_SPS2", 0.0)?;
    let rel_clock_jerk_sps3 = parse_env_f64("YI_REL_CLOCK_JERK_SPS3", 0.0)?;
    let rel_clock_snap_sps4 = parse_env_f64("YI_REL_CLOCK_SNAP_SPS4", 0.0)?;
    let clock1_accel_sps2 =
        clock1_accel_sps2_from_meta + parse_env_f64("YI_CLOCK1_ACCEL_SPS2", 0.0)?;
    let clock2_accel_sps2 = clock2_accel_sps2_from_meta
        + parse_env_f64("YI_CLOCK2_ACCEL_SPS2", 0.0)?
        + rel_clock_accel_sps2;
    let clock1_jerk_sps3 = clock1_jerk_sps3_from_meta + parse_env_f64("YI_CLOCK1_JERK_SPS3", 0.0)?;
    let clock2_jerk_sps3 = clock2_jerk_sps3_from_meta
        + parse_env_f64("YI_CLOCK2_JERK_SPS3", 0.0)?
        + rel_clock_jerk_sps3;
    let clock1_snap_sps4 = clock1_snap_sps4_from_meta + parse_env_f64("YI_CLOCK1_SNAP_SPS4", 0.0)?;
    let clock2_snap_sps4 = clock2_snap_sps4_from_meta
        + parse_env_f64("YI_CLOCK2_SNAP_SPS4", 0.0)?
        + rel_clock_snap_sps4;
    let clock1_delay_s = clock1_delay_s;
    let clock2_delay_s = clock2_delay_s + rel_clock_delay_offset_s;
    let clock1_rate_sps = clock1_rate_sps;
    let clock2_rate_sps = clock2_rate_sps + rel_clock_rate_offset_sps;
    let clock_delay_s = clock2_delay_s - clock1_delay_s;
    let clock_rate_sps = clock2_rate_sps - clock1_rate_sps;
    let clock_accel_sps2 = clock2_accel_sps2 - clock1_accel_sps2;
    let clock_jerk_sps3 = clock2_jerk_sps3 - clock1_jerk_sps3;
    let clock_snap_sps4 = clock2_snap_sps4 - clock1_snap_sps4;
    let coarse_delay_s = args.coarse.unwrap_or(DEFAULT_COARSE_DELAY_S);
    let delay_user_samples = args.delay + args.resdelay;
    let rate_user_hz = args.rate + args.resrate;
    let accel_user_hzps = args.resacel;
    let accel_user_sps2 = accel_user_hzps / (obs_mhz * 1e6);
    let rot1_regular = if_d
        .as_ref()
        .and_then(|d| d.ant1_rotation_hz)
        .unwrap_or(0.0);
    let rot2_regular = if_d
        .as_ref()
        .and_then(|d| d.ant2_rotation_hz)
        .unwrap_or(0.0);
    let rot1_hermitian = if_d.as_ref().and_then(|d| d.ant1_rotation2_hz);
    let rot2_hermitian = if_d.as_ref().and_then(|d| d.ant2_rotation2_hz);
    let rotation_hermitian_mode = rot1_hermitian.is_some() || rot2_hermitian.is_some();
    if args.spectral_line && rotation_hermitian_mode {
        return Err(
            "--spectral-line requires measured band overlap; use rotation instead of rotation2"
                .into(),
        );
    }
    let mut rot1 = rot1_hermitian.unwrap_or(rot1_regular);
    let mut rot2 = rot2_hermitian.unwrap_or(rot2_regular);
    for entry in &args.rotation {
        if entry.contains("ant1:") || entry.contains("ant2:") {
            let parts: Vec<&str> = entry
                .split(|c: char| c == ',' || c == ' ')
                .filter(|s| !s.is_empty())
                .collect();
            for part in parts {
                if let Some(v) = part.strip_prefix("ant1:") {
                    rot1 = v.trim().parse::<f64>()?;
                } else if let Some(v) = part.strip_prefix("ant2:") {
                    rot2 = v.trim().parse::<f64>()?;
                }
            }
        } else {
            let v = entry.trim().parse::<f64>()?;
            rot1 = v;
            rot2 = v;
        }
    }
    if !rot1.is_finite() || !rot2.is_finite() || !obs_mhz.is_finite() {
        return Err("RF frequency and station rotations must be finite".into());
    }
    let bw = fs / 2e6;
    let bw1 = fs1 / 2e6;
    let bw2 = fs2 / 2e6;
    let a1_data_low = obs_mhz + rot1 / 1e6;
    let a2_data_low = obs_mhz + rot2 / 1e6;
    // The narrower station defines the output RF origin. Rebase only the
    // spectral grid; the XML/user rate reference and physical LO values remain unchanged.
    let output_offset_hz = if band_plan.unequal() {
        if fs1 <= fs2 {
            rot1
        } else {
            rot2
        }
    } else {
        0.0
    };
    let output_obs_mhz = obs_mhz + output_offset_hz / 1e6;
    let raw_ba = if band_plan.unequal() {
        // Native spectra can be larger than the output grid. Use RF lower
        // edges, not centre-frequency differences, for unequal bandwidths.
        let shift = ((a1_data_low - a2_data_low) * 1e6 / (fs / fft_len as f64)).round() as isize;
        let first = 0isize.max(-shift);
        let end = (fft_len1 as isize / 2).min(fft_len2 as isize / 2 - shift);
        if end <= first {
            return Err("No RF band overlap between unequal-rate inputs".into());
        }
        BandAlignment {
            shift_bins: shift,
            a1s: first as usize,
            a1e: end as usize,
            a2s: (first + shift) as usize,
        }
    } else {
        compute_band_alignment(
            fft_len,
            fs,
            a1_data_low + 0.5 * bw,
            a2_data_low + 0.5 * bw,
            bw,
            bw,
        )?
    };
    let df_hz = fs / fft_len as f64;
    let rotation_bins1 = ((rot1 - output_offset_hz) / df_hz).round() as isize;
    let rotation_bins2 = ((rot2 - output_offset_hz) / df_hz).round() as isize;
    // Mix the sub-bin part of each physical LO onto the common grid before
    // its FFT. An LO mismatch changes the voltage phase, not the sample delay.
    let residual_hz = |rotation: f64, bins: isize| {
        let offset = rotation - output_offset_hz;
        let residual = offset - bins as f64 * df_hz;
        if residual.abs() <= 4.0 * f64::EPSILON * offset.abs().max(df_hz) {
            0.0
        } else {
            residual
        }
    };
    let sub_bin_hz = [
        residual_hz(rot1, rotation_bins1),
        residual_hz(rot2, rotation_bins2),
    ];
    if band_plan.unequal() || args.spectral_line {
        for (i, rotation) in [rot1 - output_offset_hz, rot2 - output_offset_hz]
            .into_iter()
            .enumerate()
        {
            let bins = rotation / (fs / fft_len as f64);
            if (bins - bins.round()).abs() > 1e-7 {
                return Err(format!("antenna {} RF edge is not on the common FFT grid: offset {rotation} Hz, df={} Hz. Choose an FFT length giving integral RF offsets.", i+1, fs/fft_len as f64).into());
            }
        }
    }
    let a1_corr_low = a1_data_low - rot1 / 1e6;
    let a2_corr_low = a2_data_low - rot2 / 1e6;
    let fringe_stop_freq_mode = FringeStopFreqMode::from_env()?;
    if args.spectral_line && !matches!(fringe_stop_freq_mode, FringeStopFreqMode::Low) {
        return Err("spectral-line correlation requires YI_FRINGE_STOP_FREQ_MODE=low for the physical RF grid".into());
    }
    if band_plan.unequal()
        && (rotation_hermitian_mode || !matches!(fringe_stop_freq_mode, FringeStopFreqMode::Low))
    {
        return Err("unequal sampling requires the physical low-RF carrier and the normal frequency grid (rotation2 is unsupported)".into());
    }
    let lo1_mhz = fringe_stop_freq_mode.carrier_mhz(a1_data_low, bw1, obs_mhz, lsb1_raw);
    let lo2_mhz = fringe_stop_freq_mode.carrier_mhz(a2_data_low, bw2, obs_mhz, lsb2_raw);
    let lo1_hz = lo1_mhz * 1e6;
    let lo2_hz = lo2_mhz * 1e6;
    let ba = if rotation_hermitian_mode {
        compute_band_alignment(
            fft_len,
            fs,
            a1_corr_low + 0.5 * bw,
            a2_corr_low + 0.5 * bw,
            bw,
            bw,
        )?
    } else {
        let half_bins = fft_len / 2;
        // A measured band includes its lower RF edge and excludes its upper edge.
        let first1 = rotation_bins1 + isize::from(sub_bin_hz[0] > 0.0);
        let first2 = rotation_bins2 + isize::from(sub_bin_hz[1] > 0.0);
        let valid_start1 = first1.max(0) as usize;
        let valid_start2 = first2.max(0) as usize;
        let valid_end1 = first1
            .saturating_add((fft_len1 / 2) as isize)
            .clamp(0, half_bins as isize) as usize;
        let valid_end2 = first2
            .saturating_add((fft_len2 / 2) as isize)
            .clamp(0, half_bins as isize) as usize;
        let start = valid_start1.max(valid_start2);
        let end = valid_end1.min(valid_end2);
        if end <= start {
            return Err("No real signal band overlap after rotation".into());
        }
        BandAlignment {
            shift_bins: raw_ba.shift_bins,
            a1s: start,
            a1e: end,
            a2s: start,
        }
    };
    let raw_phase_bins = [
        (ba.a1s as isize - rotation_bins1) as f64 - sub_bin_hz[0] / df_hz,
        (ba.a2s as isize - rotation_bins2) as f64 - sub_bin_hz[1] / df_hz,
    ];
    let out_grid = if (band_plan.unequal() && fs1 <= fs2)
        || (!band_plan.unequal() && rot1.abs() <= rot2.abs())
    {
        OutputGrid::Ant1
    } else {
        OutputGrid::Ant2
    };
    let common_low_hz = output_obs_mhz * 1e6 + ba.a1s as f64 * (fs / fft_len as f64);
    let common_end_hz = output_obs_mhz * 1e6 + ba.a1e as f64 * (fs / fft_len as f64);
    let fringe_reference_hz = args
        .line_frequency_hz
        .unwrap_or((common_low_hz + common_end_hz) * 0.5);
    if args.spectral_line && !(common_low_hz..common_end_hz).contains(&fringe_reference_hz) {
        return Err(format!("line frequency {fringe_reference_hz} Hz is outside the common RF band [{common_low_hz}, {common_end_hz}) Hz").into());
    }
    // The phased raw is returned to the native packed-data representation of
    // the selected output-grid antenna. Bit depth, levels, shuffle, sideband,
    // and rotation are one format bundle and must not be mixed between
    // stations.
    let (
        bit_out,
        levels_out,
        level_power_out,
        output_shuffle,
        output_shuffle_ext,
        output_sideband,
        output_lsb_restore,
        output_rotation_hz,
    ) = match out_grid {
        OutputGrid::Ant1 => (
            bit1,
            Arc::clone(&levels1),
            level_power1,
            sh1.as_ref().clone(),
            sh1_ext.clone(),
            sb1_s.clone(),
            lsb1,
            rot1,
        ),
        OutputGrid::Ant2 => (
            bit2,
            Arc::clone(&levels2),
            level_power2,
            sh2.as_ref().clone(),
            sh2_ext.clone(),
            sb2_s.clone(),
            lsb2,
            rot2,
        ),
    };

    let frame_bytes = |len: usize, bits: usize| {
        len.checked_mul(bits)
            .map(|n| n.div_ceil(8))
            .ok_or("packed FFT frame size overflow")
    };
    let bpf1 = frame_bytes(fft_len1, bit1)?;
    let bpf2 = frame_bytes(fft_len2, bit2)?;
    let bpf_o = frame_bytes(fft_len, bit_out)?;
    let fft_cross_norm = if fft_len1 == fft_len2 {
        (fft_len1 as f64).powi(2)
    } else {
        fft_len1 as f64 * fft_len2 as f64
    };
    let bytes_per_frame_pair = bpf1 + bpf2;
    let io_chunk_frames = if args.razoku5bay {
        let forced = ((0.5_f64 * fs) / fft_len as f64).round().max(1.0) as usize;
        if args.chunk_frames.is_some() {
            println!(
                "[info] --razoku5bay is enabled: overriding --chunk-frames with {}",
                forced
            );
        } else {
            println!(
                "[info] --razoku5bay is enabled: forcing chunk size to {} frames (~0.5 s)",
                forced
            );
        }
        forced
    } else {
        match args.chunk_frames {
            Some(0) => return Err("--chunk-frames must be >= 1".into()),
            Some(v) => v,
            None => auto_chunk_frames(cpu_threads, bytes_per_frame_pair),
        }
    };
    let io_pipeline_depth = match args.pipeline_depth {
        Some(0) => return Err("--pipeline-depth must be >= 1".into()),
        Some(v) => v,
        None => auto_pipeline_depth(cpu_threads),
    };
    let f1_m = std::fs::metadata(&a1p)?;
    let f2_m = std::fs::metadata(&a2p)?;

    if !args.skip.is_finite() || args.skip < 0.0 {
        return Err("--skip must be finite and >= 0".into());
    }
    if let Some(length_sec) = args.length {
        if !length_sec.is_finite() || length_sec < 0.0 {
            return Err("--length must be finite and >= 0".into());
        }
    }
    let xml_skip_sec = selected_process
        .as_ref()
        .map(|p| p.skip_sec)
        .or_else(|| if_d.as_ref().and_then(|d| d.process_skip_sec))
        .unwrap_or(0.0);
    let xml_length_sec = selected_process
        .as_ref()
        .and_then(|p| p.length_sec)
        .or_else(|| if_d.as_ref().and_then(|d| d.process_length_sec));
    if !xml_skip_sec.is_finite() || xml_skip_sec < 0.0 {
        return Err("XML process/skip must be finite and >= 0".into());
    }
    if let Some(length_sec) = xml_length_sec {
        if !length_sec.is_finite() || length_sec < 0.0 {
            return Err("XML process/length must be finite and >= 0".into());
        }
    }
    let cli_skip_sec = args.skip;
    let requested_start = xml_skip_sec + cli_skip_sec;
    let process_window_sec = args.process_end(requested_start, xml_length_sec);
    let total_skip_sec = requested_start
        .max(first_samples[0] as f64 / fs1)
        .max(first_samples[1] as f64 / fs2);
    let c_unix = c_unix_base
        .checked_add(total_skip_sec.round() as i64)
        .ok_or("process start time overflow")?;
    let c_tag = unix_seconds_to_yyyydddhhmmss(c_unix)?;
    let (o_dir, o_path) = resolve_output_layout(&args, &c_tag, run_mode)?;
    let file_samples = [
        (f1_m.len() * 8) / bit1 as u64,
        (f2_m.len() * 8) / bit2 as u64,
    ];
    // Delay models and RF oscillators use the scan epoch. A cropped virtual
    // recording has its own file origin on that same sample timeline.
    let total_samples1 = u64::try_from((first_samples[0] + file_samples[0] as i128).max(0))?;
    let total_samples2 = u64::try_from((first_samples[1] + file_samples[1] as i128).max(0))?;
    let atmosphere_eval_first_s = total_skip_sec + model_time_offset_s.min(0.0);
    let atmosphere_eval_last_s = process_window_sec
        .unwrap_or((total_samples1 as f64 / fs1).min(total_samples2 as f64 / fs2))
        .min((total_samples1 as f64 / fs1).min(total_samples2 as f64 / fs2))
        .max(total_skip_sec)
        + model_time_offset_s.max(0.0);

    let mut atmosphere_config = if_d
        .as_ref()
        .map(|d| d.atmosphere.clone())
        .unwrap_or_default();
    if let Some(path) = args.atmosphere_file.as_ref() {
        atmosphere_config.file = Some(path.clone());
        atmosphere_config.stations = [None, None];
    } else if let Some(path) = atmosphere_config.file.as_mut() {
        if path.is_relative() {
            if let Some(parent) = args.schedule.as_ref().and_then(|p| p.parent()) {
                *path = parent.join(&*path);
            }
        }
    }
    atmosphere_config.ionosphere = args.ionosphere.or(atmosphere_config.ionosphere);
    atmosphere_config.troposphere = args.troposphere.or(atmosphere_config.troposphere);
    atmosphere_config.shell_height_km = args
        .ionosphere_shell_height_km
        .or(atmosphere_config.shell_height_km);
    atmosphere_config.min_elevation_deg = args
        .atmosphere_min_elevation_deg
        .or(atmosphere_config.min_elevation_deg);
    let atmosphere = atmosphere::AtmosphereRuntime::new(
        &atmosphere_config,
        [
            if_d.as_ref()
                .and_then(|d| d.ant1_station_key.clone())
                .unwrap_or_else(|| "ant1".into()),
            if_d.as_ref()
                .and_then(|d| d.ant2_station_key.clone())
                .unwrap_or_else(|| "ant2".into()),
        ],
        [ant1_ecef, ant2_ecef],
        gdi.is_some(),
    )?;
    if atmosphere.has_input() && gdi.is_none() {
        return Err(
            "atmosphere input requires a source position and observation epoch for the delay model"
                .into(),
        );
    }
    let ionosphere_start_bin = match out_grid {
        OutputGrid::Ant1 => ba.a1s,
        OutputGrid::Ant2 => ba.a2s,
    };
    let ionosphere_end_bin = ionosphere_start_bin + ba.a1e - ba.a1s;
    let ionosphere_reference_hz = output_obs_mhz * 1e6
        + (ionosphere_start_bin as f64 + (ba.a1e - ba.a1s - 1) as f64 * 0.5) * fs / fft_len as f64;
    let ionosphere_phase_basis = if atmosphere.ionosphere == atmosphere::IonosphereMode::Input {
        if !matches!(fringe_stop_freq_mode, FringeStopFreqMode::Low) {
            return Err(
                "ionosphere input requires YI_FRINGE_STOP_FREQ_MODE=low (the physical RF carrier)"
                    .into(),
            );
        }
        if rotation_hermitian_mode {
            return Err("ionosphere input is not supported with experimental rotation2/Hermitian frequency grids".into());
        }
        let mut basis = vec![0.0; fft_len / 2 + 1];
        for (bin, value) in basis
            .iter_mut()
            .enumerate()
            .take(ionosphere_end_bin)
            .skip(ionosphere_start_bin)
        {
            let frequency = output_obs_mhz * 1e6 + bin as f64 * fs / fft_len as f64;
            if !frequency.is_finite()
                || frequency <= 0.0
                || !ionosphere_reference_hz.is_finite()
                || ionosphere_reference_hz <= 0.0
            {
                return Err("ionosphere correction requires positive finite physical RF throughout the overlap".into());
            }
            *value = atmosphere::ionosphere_phase_basis(frequency, ionosphere_reference_hz);
        }
        Some(basis)
    } else {
        None
    };
    let ionosphere_bin_phase = |d: FrameDelayEntry, bin: usize| {
        ionosphere_phase_basis
            .as_ref()
            .map_or(Complex::new(1.0, 0.0), |basis| {
                atmosphere::ionosphere_phase(d.ionosphere_s_hz2, basis[bin])
            })
    };
    let eval_atmosphere_at_elapsed =
        |elapsed_s: f64| -> Result<atmosphere::AtmosphereSample, DynError> {
            if !atmosphere.has_input() {
                return Ok(atmosphere::AtmosphereSample::default());
            }
            let v = gdi.as_ref().ok_or("atmosphere requires source geometry")?;
            let mjd_t = v.mjd + elapsed_s / 86400.0;
            let (ra_t, dec_t) = match source_vector_mode {
                geom::SourceVectorMode::MeanGast => geom::precess_j2000_to_mean_of_date(
                    v.ra_raw,
                    v.dec_raw,
                    mjd_t + tt_utc_s / 86400.0,
                ),
                _ => (v.ra_raw, v.dec_raw),
            };
            let elevation = if atmosphere.needs_elevation() {
                [ant1_ecef, ant2_ecef].map(|xyz| {
                    geom::source_az_el_with_eop_mode(
                        xyz,
                        ra_t,
                        dec_t,
                        mjd_t,
                        earth_orientation,
                        source_vector_mode,
                    )
                    .1
                })
            } else {
                [0.0; 2]
            };
            atmosphere.evaluate(mjd_t, elevation)
        };
    atmosphere.log_inputs(geom::parse_epoch_to_mjd(&ep_i)? + total_skip_sec / 86400.0);
    if gdi.is_some() && atmosphere.troposphere == atmosphere::TroposphereMode::Nominal {
        println!("[info] Nominal troposphere enabled (height-dependent dry path + 0.1 m zenith wet path), applied to sample delay and fringe phase");
    }
    if atmosphere.ionosphere == atmosphere::IonosphereMode::Input {
        println!("[atmosphere:ionosphere] first-order cold plasma; reference_RF_hz={:.9}; group_delay=+D/f_ref^2, phase_delay=-D/f^2; D=40.3*(STEC2-STEC1)*1e16/c; XCF extra_phase_rad=+2*pi*D*(1/f+f/f_ref^2); no bin shifts", ionosphere_reference_hz);
    }

    let eval_geom_at_elapsed = |elapsed_s: f64| -> Result<(f64, f64, f64), DynError> {
        if let Some(v) = gdi.as_ref() {
            let mjd_t = v.mjd + elapsed_s / 86400.0;
            let mjd_tt_t = mjd_t + tt_utc_s / 86400.0;
            let (ra_t, dec_t) = match source_vector_mode {
                geom::SourceVectorMode::MeanGast => {
                    geom::precess_j2000_to_mean_of_date(v.ra_raw, v.dec_raw, mjd_tt_t)
                }
                geom::SourceVectorMode::PnmGast | geom::SourceVectorMode::PnmEra => {
                    (v.ra_raw, v.dec_raw)
                }
            };
            let (_, _, gd_t, gr_t, ga_t) =
                geom::calculate_geometric_delay_and_derivatives_full_with_eop(
                    ant1_ecef,
                    ant2_ecef,
                    ra_t,
                    dec_t,
                    mjd_t,
                    v.mjd,
                    earth_orientation,
                    geom_delay_mode,
                    source_vector_mode,
                );
            let neutral_delay = |m| {
                if atmosphere.troposphere == atmosphere::TroposphereMode::Nominal {
                    geom::nominal_troposphere_delay(
                        ant1_ecef,
                        ant2_ecef,
                        ra_t,
                        dec_t,
                        m,
                        earth_orientation,
                        source_vector_mode,
                    )
                } else {
                    0.0
                }
            };
            let input_group = |t| -> Result<f64, DynError> {
                let a = eval_atmosphere_at_elapsed(t)?;
                Ok(a.troposphere_delay_s
                    + if a.ionosphere_s_hz2 == 0.0 {
                        0.0
                    } else {
                        atmosphere::ionosphere_group_delay(
                            a.ionosphere_s_hz2,
                            ionosphere_reference_hz,
                        )
                    })
            };
            let at = neutral_delay(mjd_t);
            let am = neutral_delay(mjd_t - 1.0 / 86400.0);
            let ap = neutral_delay(mjd_t + 1.0 / 86400.0);
            let input_at = input_group(elapsed_s)?;
            // These derivatives describe the read-align/start diagnostics. The
            // actual FX path evaluates the separate atmosphere knots per frame.
            // Keep probes inside the requested observation, including short scans.
            let h = ((atmosphere_eval_last_s - atmosphere_eval_first_s) * 0.5).min(1.0);
            let (input_rate, input_accel) = if atmosphere.has_input() && h > 1e-9 {
                let center =
                    elapsed_s.clamp(atmosphere_eval_first_s + h, atmosphere_eval_last_s - h);
                let gm = input_group(center - h)?;
                let g0 = input_group(center)?;
                let gp = input_group(center + h)?;
                let accel = (gp - 2.0 * g0 + gm) / (h * h);
                ((gp - gm) / (2.0 * h) + accel * (elapsed_s - center), accel)
            } else {
                (0.0, 0.0)
            };
            Ok((
                gd_t + at + input_at,
                gr_t + (ap - am) / 2.0 + input_rate,
                ga_t + ap - 2.0 * at + am + input_accel,
            ))
        } else {
            Ok((
                gd0 + gr0 * elapsed_s + 0.5 * ga0 * elapsed_s * elapsed_s,
                gr0 + ga0 * elapsed_s,
                ga0,
            ))
        }
    };
    let (geom_delay_at_start_s, geom_rate_at_start_sps, geom_accel_at_start_sps2) =
        eval_geom_at_elapsed(total_skip_sec)?;
    let net_d_rel_no_clock0 = geom_delay_at_start_s + coarse_delay_s + delay_user_samples / fs;
    let net_d0 = net_d_rel_no_clock0 + clock_delay_s;

    // Choose a fixed read-align delay for the whole processed window.
    //
    // Older paths used round(net_d0*fs), i.e. the delay at the process start.
    // That removed sector-to-sector read-start jumps, but it could leave the
    // whole scan on the neighboring one-sample delay branch when the model delay
    // drifted across a half-sample point shortly after the start.  This was seen
    // as yi-corr residual delays being about one sample larger than KLH/frinZ4
    // on the 2025/302 08:15 NRAO530 test.
    //
    // Use the midpoint of the requested processing window as the read-align
    // reference instead.  The read start is still fixed for the whole process,
    // so the 0.5-sample sector-boundary problem does not come back, but the
    // chosen branch minimizes the residual delay over the scan rather than only
    // at its first frame.
    let requested_sec_for_align = process_window_sec
        .map(|window_sec| (window_sec - total_skip_sec).max(0.0))
        .unwrap_or(0.0);
    let fx_start_cumulative_seek = std::env::var("YI_FX_START_SEEK")
        .map(|v| {
            let v = v.trim().to_ascii_lowercase();
            !(v.is_empty() || v == "0" || v == "false" || v == "off" || v == "no")
        })
        .unwrap_or(false);
    let read_align_ref_local_s = if fx_start_cumulative_seek {
        total_skip_sec
    } else {
        total_skip_sec + 0.5 * requested_sec_for_align
    };
    let read_align_ref_label = if fx_start_cumulative_seek {
        "start"
    } else {
        "midpoint"
    };
    if fx_start_cumulative_seek {
        println!("[info] FX integer seek mode: start-based cumulative sample seek enabled (YI_FX_START_SEEK=1)");
    }
    let extra_delay_rate_sps = rate_user_hz / (obs_mhz * 1e6);
    let (geom_delay_at_align_s, _geom_rate_at_align_sps, _geom_accel_at_align_sps2) =
        eval_geom_at_elapsed(read_align_ref_local_s)?;
    let align_t2 = read_align_ref_local_s * read_align_ref_local_s;
    let align_t3 = align_t2 * read_align_ref_local_s;
    let align_t4 = align_t2 * align_t2;
    let clock1_align_s = clock1_delay_s
        + clock1_rate_sps * read_align_ref_local_s
        + 0.5 * clock1_accel_sps2 * align_t2
        + (1.0 / 6.0) * clock1_jerk_sps3 * align_t3
        + (1.0 / 24.0) * clock1_snap_sps4 * align_t4;
    let clock2_align_s = clock2_delay_s
        + clock2_rate_sps * read_align_ref_local_s
        + 0.5 * clock2_accel_sps2 * align_t2
        + (1.0 / 6.0) * clock2_jerk_sps3 * align_t3
        + (1.0 / 24.0) * clock2_snap_sps4 * align_t4;
    let read_align_delay_s = geom_delay_at_align_s
        + coarse_delay_s
        + delay_user_samples / fs
        + extra_delay_rate_sps * read_align_ref_local_s
        + 0.5 * accel_user_sps2 * read_align_ref_local_s * read_align_ref_local_s
        + (clock2_align_s - clock1_align_s);
    let read_align_delay_samples = read_align_delay_s * fs;
    // Directed read-align branch selection.
    //
    // The read-align integer is also the one-sample branch used to decode the
    // packed raw stream. Nearest rounding can select the adjacent low-SNR branch
    // even when the later XCF phase correction is continuous. Select the integer
    // sample on the delayed side of the continuous model delay: ceil for positive
    // relative delay, floor for negative relative delay.
    //
    // The shared frame model splits the remaining displacement into an
    // integer sample selection and a fractional spectral phase slope.
    let init_delay_samples = if read_align_delay_samples >= 0.0 {
        read_align_delay_samples.ceil() as i64
    } else {
        read_align_delay_samples.floor() as i64
    };
    let read_align_residual_samples = read_align_delay_samples - init_delay_samples as f64;
    println!(
        "[info] Read-align reference: {} t={:.6}s, delay={:+.6} sample, fixed integer={} sample, residual={:+.6} sample (directed branch)",
        read_align_ref_label,
        read_align_ref_local_s,
        read_align_delay_samples,
        init_delay_samples,
        read_align_residual_samples
    );
    let init_seek_s1 = if init_delay_samples < 0 {
        if band_plan.unequal() {
            (-read_align_delay_s * fs1).ceil() as u64
        } else {
            (-init_delay_samples) as u64
        }
    } else {
        0
    };
    let init_seek_s2 = if init_delay_samples > 0 {
        if band_plan.unequal() {
            (read_align_delay_s * fs2).ceil() as u64
        } else {
            init_delay_samples as u64
        }
    } else {
        0
    };
    let total_skip_samples = (total_skip_sec * fs).round() as u64;
    let skip_samples1 = (total_skip_sec * fs1).round() as u64;
    let skip_samples2 = (total_skip_sec * fs2).round() as u64;
    let start_s1 = init_seek_s1.saturating_add(skip_samples1);
    let start_s2 = init_seek_s2.saturating_add(skip_samples2);
    let avail_samples1 = total_samples1.saturating_sub(start_s1);
    let avail_samples2 = total_samples2.saturating_sub(start_s2);
    let available_sec = (avail_samples1 as f64 / fs1).min(avail_samples2 as f64 / fs2);
    // An explicitly requested process window remains on the original scan time
    // grid. Do not shorten it merely because coarse read-alignment starts one
    // physical input a few samples later. The readers already pad EOF, so only
    // the unavailable boundary samples are affected. With no explicit process
    // window, yi-corr retains the conservative common-overlap duration while a
    // phased raw keeps the nominal virtual-station scan duration.
    let nominal_samples1 = total_samples1.saturating_sub(skip_samples1);
    let nominal_samples2 = total_samples2.saturating_sub(skip_samples2);
    let nominal_available_sec = (nominal_samples1 as f64 / fs1).min(nominal_samples2 as f64 / fs2);
    let requested_sec = if let Some(window_sec) = process_window_sec {
        (window_sec - total_skip_sec).max(0.0)
    } else {
        if matches!(run_mode, RunMode::PhasedArray) {
            nominal_available_sec
        } else {
            available_sec
        }
    };
    let preserve_requested_window =
        process_window_sec.is_some() || matches!(run_mode, RunMode::PhasedArray);
    let total_sec = if preserve_requested_window {
        requested_sec.min(nominal_available_sec)
    } else {
        requested_sec.min(available_sec)
    };
    let frame_sec = fft_len as f64 / fs;
    let frame_override = args
        .integration_frames
        .filter(|_| args.integration_rate_override.is_none());
    let rate_source = if args.integration_rate_override.is_some() {
        "solution override"
    } else if frame_override.is_some() {
        "--integration-frames"
    } else {
        "XML"
    };
    let output_hz = args
        .integration_rate_override
        .or_else(|| frame_override.map(|n| 1.0 / (n.get() as f64 * frame_sec)))
        .or_else(|| if_d.as_ref().and_then(|d| d.output_sec))
        .unwrap_or(1.0);
    if !output_hz.is_finite() || output_hz <= 0.0 {
        return Err(
            format!("stream/output must be positive finite rate [Hz], got {output_hz}").into(),
        );
    }
    let output_sec = 1.0 / output_hz;
    let integration_plan = integration::IntegrationPlan::new(
        total_sec,
        fs,
        fft_len,
        output_sec,
        frame_override.map(|n| n.get()),
        band_plan.unequal(),
    )?;
    let total_f = integration_plan.frames;
    let processed_sec = integration_plan.samples as f64 / fs;
    if (args.duration.is_some() || args.integration_frames.is_some() || args.spectral_line)
        && total_f == 0
    {
        return Err(format!(
            "selected interval contains no complete FFT frame ({} s at FFT={fft_len})",
            fft_len as f64 / fs
        )
        .into());
    }
    if atmosphere.has_input() {
        let base_mjd = geom::parse_epoch_to_mjd(&ep_i)?;
        atmosphere.validate_span(
            base_mjd + (total_skip_sec + model_time_offset_s.min(0.0)) / 86400.0,
            base_mjd + (total_skip_sec + processed_sec + model_time_offset_s.max(0.0)) / 86400.0,
        )?;
    }
    if total_sec > available_sec {
        let [output_samples1, output_samples2] = band_plan
            .ratios
            .map(|ratio| integration_plan.samples.saturating_mul(ratio as u64));
        let eof_pad1 = start_s1
            .saturating_add(output_samples1)
            .saturating_sub(total_samples1);
        let eof_pad2 = start_s2
            .saturating_add(output_samples2)
            .saturating_sub(total_samples2);
        println!(
            "[info] Requested scan-length preservation: mode={} {:.9}s output; EOF boundary padding ant1={} sample, ant2={} sample",
            run_mode.label(),
            processed_sec,
            eof_pad1,
            eof_pad2
        );
    }

    let (weight1_raw, _, _, _) = resolve_weight(
        tsys1,
        gain1,
        if sefd1 > 0.0 { Some(sefd1) } else { None },
        if dia1 > 0.0 { Some(dia1) } else { None },
        eta1,
        "A1",
    )?;
    let (weight2_raw, _, _, _) = resolve_weight(
        tsys2,
        gain2,
        if sefd2 > 0.0 { Some(sefd2) } else { None },
        if dia2 > 0.0 { Some(dia2) } else { None },
        eta2,
        "A2",
    )?;
    // Absolute SEFD weights can be very small. Normalize their common scale so
    // independent receiver noise occupies the output quantizer power while
    // preserving the scientifically meaningful weight ratio.
    let (w1, w2, beam_voltage_scale) = normalized_beam_weights(
        weight1_raw,
        weight2_raw,
        level_power1,
        level_power2,
        level_power_out,
    )?;
    let a1_name_owned = args
        .ant1_name_override
        .clone()
        .or_else(|| if_d.as_ref().and_then(|d| d.ant1_station_name.clone()))
        .unwrap_or_else(|| "YAMAGU32".to_string());
    let a2_name_owned = args
        .ant2_name_override
        .clone()
        .or_else(|| if_d.as_ref().and_then(|d| d.ant2_station_name.clone()))
        .unwrap_or_else(|| "YAMAGU34".to_string());
    let a1_name = a1_name_owned.as_str();
    let a2_name = a2_name_owned.as_str();
    let output_format_name = match out_grid {
        OutputGrid::Ant1 => a1_name,
        OutputGrid::Ant2 => a2_name,
    };
    let phased_name = sanitize_file_token(&args.phased_name);
    let a1_key_opt = if_d.as_ref().and_then(|d| d.ant1_station_key.as_deref());
    let a2_key_opt = if_d.as_ref().and_then(|d| d.ant2_station_key.as_deref());
    let a1_key = a1_key_opt.unwrap_or("-");
    let a2_key = a2_key_opt.unwrap_or("-");
    let a1_code = a1_key_opt
        .and_then(|k| k.as_bytes().first().copied())
        .or_else(|| a1_name.as_bytes().first().copied())
        .unwrap_or(b'1');
    let a2_code = a2_key_opt
        .and_then(|k| k.as_bytes().first().copied())
        .or_else(|| a2_name.as_bytes().first().copied())
        .unwrap_or(b'2');
    let schedule_mode = if_d.is_some();
    let correction_sign = -1.0f64; // Correct ant1 toward ant2 while geometric model is (ant2 - ant1).
    let geometric_rate_hz = correction_sign * geom_rate_at_start_sps * obs_mhz * 1e6;
    let clock_rate_hz = clock_rate_sps * obs_mhz * 1e6;
    let rotation_delta_hz = rot1 - rot2; // ant1 - ant2
    let rotation_shift_hz = (rotation_bins1 - rotation_bins2) as f64 * df_hz;
    let rotation_residual_hz = sub_bin_hz[0] - sub_bin_hz[1];
    let rotation_fringe_hz = -rotation_residual_hz;
    let total_rate_hz = geometric_rate_hz + clock_rate_hz + rotation_fringe_hz + rate_user_hz;
    let overlap_bins = ba.a1e - ba.a1s;
    let bin_mhz = fs / fft_len as f64 / 1e6;
    let overlap_mhz = overlap_bins as f64 * bin_mhz;
    let rotation_mode_desc = if rotation_hermitian_mode {
        "rotation2 Hermitian-completion mode"
    } else {
        "rotation real-overlap mode"
    };
    let band_align_desc = format!(
        "{}: native band separation {} bins (rounded), integrate RF grid [{}..{})",
        rotation_mode_desc, raw_ba.shift_bins, ba.a1s, ba.a1e
    );
    let rotation_shift_desc = format!(
        "{a1_name} {rotation_bins1:+} bins {:+.6} Hz, {a2_name} {rotation_bins2:+} bins {:+.6} Hz",
        sub_bin_hz[0], sub_bin_hz[1]
    );
    let delay_model = "per-frame midpoint delay + integer/fractional correction";

    if schedule_mode {
        if let (Some(sch), Some(meta)) = (&args.schedule, &if_d) {
            let gv = ScheduleGlobalView {
                source_frame: "J2000 catalog; delay model precessed to date",
                process_skip_sec: Some(xml_skip_sec),
                process_length_sec: xml_length_sec,
                geom_delay_s: geom_delay_at_start_s,
                geom_rate_sps: geom_rate_at_start_sps,
                geom_accel_sps2: geom_accel_at_start_sps2,
                geom_eval_offset_s: total_skip_sec,
                read_align_ref_offset_s: read_align_ref_local_s,
                geom_rate_hz_at_obs: geom_rate_at_start_sps * obs_mhz * 1e6,
                rel_clock_delay_s: clock_delay_s,
                rel_clock_rate_sps: clock_rate_sps,
                clock_epoch_mode,
                coarse_delay_s,
                coarse_delay_samples: coarse_delay_s * fs,
                res_delay_input_samples: delay_user_samples,
                read_align_delay_samples: read_align_delay_s * fs,
                read_align_delay_s,
                delay_model,
                model_time_offset_s: model_time_offset_s,
                dut1_s,
                tt_utc_s: tt_utc_s,
                xp_arcsec,
                yp_arcsec,
                delay_rate_hz: total_rate_hz,
                delay_rate_geom_hz: geometric_rate_hz,
                delay_rate_clock_hz: clock_rate_hz,
                delay_rate_rot_hz: rotation_fringe_hz,
                delay_rate_user_hz: rate_user_hz,
                obsfreq_mhz: obs_mhz,
                bw_mhz: bw,
                sampling_mhz: fs / 1e6,
                band_align_desc: band_align_desc.clone(),
                band_overlap_bins: overlap_bins,
                band_overlap_mhz: overlap_mhz,
                band_bin_mhz: bin_mhz,
                rotation_shift_desc: rotation_shift_desc.clone(),
                rotation_delta_hz,
                rotation_shift_hz,
                rotation_residual_hz,
                output_grid: match out_grid {
                    OutputGrid::Ant1 => a1_name,
                    OutputGrid::Ant2 => a2_name,
                },
            };
            let a1v = ScheduleAntennaView {
                name: a1_name,
                key: a1_key,
                path: &a1p,
                size_bytes: f1_m.len(),
                est_obs_sec: (f1_m.len() * 8) as f64 / bit1 as f64 / fs1,
                ecef_m: ant1_ecef,
                bit: bit1,
                levels: &levels1,
                shuffle_ext: &sh1_ext,
                sideband: &sb1_s,
                rotation_hz: rot1,
                clock_epoch: clock1_epoch.as_deref(),
                clock_epoch_dt_s: clock1_epoch_offset_s,
                clock_delay_raw_s: clock1_delay_base_s,
                clock_rate_raw_sps: clock1_rate_raw_sps,
                clock_accel_raw_sps2: clock1_accel_raw_sps2,
                clock_jerk_raw_sps3: clock1_jerk_raw_sps3,
                clock_snap_raw_sps4: clock1_snap_raw_sps4,
                clock_delay_s: clock1_delay_s,
                clock_rate_sps: clock1_rate_sps,
                clock_accel_sps2: clock1_accel_sps2,
                clock_jerk_sps3: clock1_jerk_sps3,
                clock_snap_sps4: clock1_snap_sps4,
                center_mhz: meta.ant1_center_mhz,
                bw_mhz: meta.ant1_bw_mhz,
            };
            let a2v = ScheduleAntennaView {
                name: a2_name,
                key: a2_key,
                path: &a2p,
                size_bytes: f2_m.len(),
                est_obs_sec: (f2_m.len() * 8) as f64 / bit2 as f64 / fs2,
                ecef_m: ant2_ecef,
                bit: bit2,
                levels: &levels2,
                shuffle_ext: &sh2_ext,
                sideband: &sb2_s,
                rotation_hz: rot2,
                clock_epoch: clock2_epoch.as_deref(),
                clock_epoch_dt_s: clock2_epoch_offset_s,
                clock_delay_raw_s: clock2_delay_base_s,
                clock_rate_raw_sps: clock2_rate_raw_sps,
                clock_accel_raw_sps2: clock2_accel_raw_sps2,
                clock_jerk_raw_sps3: clock2_jerk_raw_sps3,
                clock_snap_raw_sps4: clock2_snap_raw_sps4,
                clock_delay_s: clock2_delay_s,
                clock_rate_sps: clock2_rate_sps,
                clock_accel_sps2: clock2_accel_sps2,
                clock_jerk_sps3: clock2_jerk_sps3,
                clock_snap_sps4: clock2_snap_sps4,
                center_mhz: meta.ant2_center_mhz,
                bw_mhz: meta.ant2_bw_mhz,
            };
            print_schedule_summary(sch, meta, &gv, &a1v, &a2v, !args.compact_logs);
            print_mk_xml_handoff(&args, run_mode, delay_user_samples, rate_user_hz);
        }
    }

    let is_phased_mode = matches!(run_mode, RunMode::PhasedArray);
    if args.compact_logs {
        println!(
            "[info] process summary: mode={} epoch={} fft={} frames={} length={:.6}s",
            run_mode.label(),
            ep_i,
            fft_len,
            total_f,
            processed_sec
        );
    } else if is_phased_mode {
        println!("Starting phased array processing with the following arguments:");
    } else {
        println!("Starting correlation processing with the following arguments:");
    }
    if !args.compact_logs {
        println!("--------------------------------------------------");
    }
    if !args.compact_logs {
        println!("  mode:       {}", run_mode.label());
    }
    if !schedule_mode {
        println!(
            "  {}:  {} (Size: {} bytes, Estimated Obs Time: {:.2}s)",
            a1_name,
            a1p.display(),
            f1_m.len(),
            (f1_m.len() * 8) as f64 / bit1 as f64 / fs1
        );
        println!(
            "  {}:  {} (Size: {} bytes, Estimated Obs Time: {:.2}s)",
            a2_name,
            a2p.display(),
            f2_m.len(),
            (f2_m.len() * 8) as f64 / bit2 as f64 / fs2
        );
    }
    if !schedule_mode {
        if let Some(info) = &gdi {
            println!(
                "  ra/dec:     {:.6} / {:.6}",
                info.ra.to_degrees(),
                info.dec.to_degrees()
            );
            println!("  source-frame: J2000 catalog; delay model precessed to date");
            println!("  epoch:      {}", ep_i);
            println!(
                "  geom-eval:  start t={:+.3}s, read-align t={:+.3}s",
                total_skip_sec, read_align_ref_local_s
            );
            println!(
                "  geom-delay: {:.6e} s ({} - {})",
                geom_delay_at_start_s, a2_name, a1_name
            );
            println!(
                "  geom-rate:  {:.6e} s/s ({} - {}) => {:.6} Hz @ obsfreq",
                geom_rate_at_start_sps,
                a2_name,
                a1_name,
                geom_rate_at_start_sps * obs_mhz * 1e6
            );
            println!(
                "  geom-accel: {:.6e} s/s^2 ({} - {})",
                geom_accel_at_start_sps2, a2_name, a1_name
            );
        }
        println!(
            "  coarse-delay fixed: {:.6e} s (relative pre-align) => applied {:.3} samples",
            coarse_delay_s,
            coarse_delay_s * fs
        );
        println!(
            "  clock-delay {}: {:.6e} s => applied {:.3} samples",
            a1_name,
            clock1_delay_s,
            clock1_delay_s * fs
        );
        println!(
            "  clock-delay {}: {:.6e} s => applied {:.3} samples",
            a2_name,
            clock2_delay_s,
            clock2_delay_s * fs
        );
        println!("  clock-rate  {}: {:.6e} s/s", a1_name, clock1_rate_sps);
        println!("  clock-rate  {}: {:.6e} s/s", a2_name, clock2_rate_sps);
        if let Some(ep) = clock1_epoch.as_deref() {
            println!(
                "  clock-epoch {}: {} (to process epoch: {:+.3} s)",
                a1_name,
                ep,
                clock1_epoch_offset_s.unwrap_or(0.0)
            );
        }
        if let Some(ep) = clock2_epoch.as_deref() {
            println!(
                "  clock-epoch {}: {} (to process epoch: {:+.3} s)",
                a2_name,
                ep,
                clock2_epoch_offset_s.unwrap_or(0.0)
            );
        }
    }
    if !schedule_mode {
        println!(
            "  res-delay input: {} samples (relative pre-align)",
            delay_user_samples
        );
        println!(
            "  read-align delay: {:.3} samples ({:.3e} s)",
            read_align_delay_s * fs,
            read_align_delay_s
        );
        println!("  delay-model: {delay_model}");
        println!(
            "  delay-rate: {:.6} Hz (geom {:.6} + clock {:.6} + rot-res {:.6} + user {:.6})",
            total_rate_hz, geometric_rate_hz, clock_rate_hz, rotation_fringe_hz, rate_user_hz
        );
    }
    if !schedule_mode {
        println!("  obsfreq:    {:.3} MHz (Reference)", obs_mhz);
        println!(
            "  rotation:   {:.3} MHz ({}), {:.3} MHz ({})",
            rot1 / 1e6,
            a1_name,
            rot2 / 1e6,
            a2_name
        );
        println!(
            "  phase-freq: {:.3} MHz ({}) / {:.3} MHz ({}) mode={} (carrier phase at FFT midpoint)",
            lo1_mhz,
            a1_name,
            lo2_mhz,
            a2_name,
            fringe_stop_freq_mode.label()
        );
        println!("  bw:         {:.3} MHz", bw);
        println!(
            "  {}-param: key={} sideband={} obsfreq_mhz={:.3} rotation_mhz={:.3} ref_band_low_mhz={:.3} data_band_low_mhz={:.3} data_band_center_mhz={:.3} bw_mhz={:.3}",
            a1_name, a1_key, sb1_s, obs_mhz, rot1 / 1e6, obs_mhz, a1_data_low, a1_data_low + 0.5 * bw, bw
        );
        println!(
            "  {}-param: key={} sideband={} obsfreq_mhz={:.3} rotation_mhz={:.3} ref_band_low_mhz={:.3} data_band_low_mhz={:.3} data_band_center_mhz={:.3} bw_mhz={:.3}",
            a2_name, a2_key, sb2_s, obs_mhz, rot2 / 1e6, obs_mhz, a2_data_low, a2_data_low + 0.5 * bw, bw
        );
        println!("  sampling:   {:.0} Hz ({:.3} MHz)", fs, fs / 1e6);
    }
    if !args.compact_logs {
        println!("  samples/s:  {:.0}", fs);
        println!("  frames/s:   {:.6}", fs / fft_len as f64);
        println!("  fft:        {}", fft_len);
        println!("  debug:      {}", args.debug);
    }
    if !schedule_mode {
        println!(
            "  bit:        {}={} {}={} -> out={}",
            a1_name, bit1, a2_name, bit2, bit_out
        );
        println!(
            "  bit-code:   {}=({}) {}=({})",
            a1_name,
            format_bit_codes(bit1),
            a2_name,
            format_bit_codes(bit2)
        );
        println!("  level:      {}={:?}", a1_name, levels1);
        println!("  level:      {}={:?}", a2_name, levels2);
        println!(
            "  level-map:  {}={}",
            a1_name,
            format_level_map(bit1, &levels1)
        );
        println!(
            "  level-map:  {}={}",
            a2_name,
            format_level_map(bit2, &levels2)
        );
        println!(
            "  cor-normalization: inv = 1 / (0.5 * P * nf * fft^2), P11={:.6}, P22={:.6}, P12={:.6}",
            level_power1,
            level_power2,
            (level_power1 * level_power2).sqrt()
        );
        println!("  shuffle-in: {}={:?}", a1_name, sh1_ext);
        println!("  shuffle-in: {}={:?}", a2_name, sh2_ext);
        println!("  sideband:   {}={} {}={}", a1_name, sb1_s, a2_name, sb2_s);
        println!(
            "  sideband-normalize: {}={} {}={} (internal USB domain)",
            a1_name,
            if lsb1 { "LSB->USB" } else { "USB" },
            a2_name,
            if lsb2 { "LSB->USB" } else { "USB" }
        );
        println!(
            "  sideband-output: {} ({} raw; inverse normalization={})",
            output_sideband,
            phased_name,
            if output_lsb_restore {
                "odd-sample sign restore"
            } else {
                "none"
            }
        );
        println!(
            "  phased-output-format: {} bit, {}-compatible packed order, level={:?}",
            bit_out, output_format_name, levels_out
        );
        println!(
            "  shuffle-out: {}={:?} (from {})",
            phased_name, output_shuffle_ext, output_format_name
        );
        println!(
            "  phased-diagnostics: {}",
            if args.phased_diagnostics {
                "enabled"
            } else {
                "disabled (raw only)"
            }
        );
        println!(
            "  obs-band:   {:.3} .. {:.3} MHz",
            output_obs_mhz,
            output_obs_mhz + bw
        );
    }
    if !schedule_mode {
        println!("  band-align: {band_align_desc}");
        println!(
            "  band-overlap: {} bins ({:.3} MHz, {:.3} MHz/bin)",
            overlap_bins, overlap_mhz, bin_mhz
        );
        println!("  rotation-shift: {rotation_shift_desc}");
        println!(
            "  rotation-fringestop: delta_hz={:.6} shift_hz={:.6} residual_hz={:.6}",
            rotation_delta_hz, rotation_shift_hz, rotation_residual_hz
        );
        println!(
            "  output-grid: {}",
            match out_grid {
                OutputGrid::Ant1 => a1_name,
                OutputGrid::Ant2 => a2_name,
            }
        );
        println!(
            "  ant-fixed:  {}={:?}, {}={:?}",
            a1_name, ant1_ecef, a2_name, ant2_ecef
        );
    }
    if !args.compact_logs {
        println!(
            "  cpu:        compute-threads={} I/O CPU={}",
            cpu_threads,
            reader_core
                .map(|c| c.id.to_string())
                .unwrap_or_else(|| "unbound".to_string())
        );
        let build_cpu = build_logical_cpus()
            .map(|v| v.to_string())
            .unwrap_or_else(|| "n/a".to_string());
        let build_l3 = build_l3_cache_bytes()
            .map(|b| format!("{:.1} MiB", b as f64 / (1024.0 * 1024.0)))
            .unwrap_or_else(|| "n/a".to_string());
        println!(
            "  build-host: logical-cpu={} l3-cache={}",
            build_cpu, build_l3
        );
        if let Some(seconds) = args.buffer_seconds {
            println!(
                "  io:         chunk={} frames (pair-bytes={}), RAM target={:.3} observation s",
                io_chunk_frames, bytes_per_frame_pair, seconds
            );
        } else {
            println!(
                "  io:         chunk={} frames (pair-bytes={}), pipeline={} chunks",
                io_chunk_frames, bytes_per_frame_pair, io_pipeline_depth
            );
        }
        println!(
            "  skip:       {:.6}s (xml {:.6}s + cli {:.6}s, {} samples)",
            total_skip_sec, xml_skip_sec, cli_skip_sec, total_skip_samples
        );
        if let Some(window_sec) = process_window_sec {
            println!(
                "  process-window: {:.6}s from epoch (post-skip request {:.6}s)",
                window_sec, requested_sec
            );
        }
    }
    if !args.compact_logs {
        println!(
            "  length:     {:.6}s requested, {:.6}s processed",
            requested_sec, processed_sec
        );
        if is_phased_mode {
            println!(
                "  tsys:       {} ({}), {} ({})",
                tsys1, a1_name, tsys2, a2_name
            );
            println!(
                "  eta:        {} ({}), {} ({})",
                eta1, a1_name, eta2, a2_name
            );
            println!(
                "  gain:       {} ({}), {} ({})",
                gain1, a1_name, gain2, a2_name
            );
            println!(
                "  weight-raw: {:.9e} ({}), {:.9e} ({})",
                weight1_raw, a1_name, weight2_raw, a2_name
            );
            println!(
                "  weight-effective: {:.9e} ({}), {:.9e} ({}) voltage-scale={:.9e}",
                w1, a1_name, w2, a2_name, beam_voltage_scale
            );
            println!("  results:    {}", o_dir.display());
            println!("  output:     {}", o_path.display());
        } else {
            println!("  cor-dir:    {}", o_dir.display());
        }
        println!("--------------------------------------------------");
    } else if !is_phased_mode {
        println!("[info] cor-dir: {}", o_dir.display());
    }

    let fx_read_offset_samples = fx_read_offset_samples();
    let start_s1_samples = start_s1;
    let start_s2_nominal_samples = start_s2;
    let start_s2_with_offset = start_s2_nominal_samples as i128 + fx_read_offset_samples as i128;
    if start_s2_with_offset < 0 {
        return Err(format!(
            "YI_FX_READ_OFFSET_SAMPLE={} makes ant2 input start negative (nominal={})",
            fx_read_offset_samples, start_s2_nominal_samples
        )
        .into());
    }
    let start_s2_samples = start_s2_with_offset as u64;
    if fx_read_offset_samples != 0 {
        println!(
            "[info] FX user read offset: ant2 raw input start {:+} sample(s): nominal {} -> {}",
            fx_read_offset_samples, start_s2_nominal_samples, start_s2_samples
        );
        println!(
            "[info] FX user read offset: phase-delay correction is NOT changed by this offset"
        );
    }
    let samples_per_word1 = 32_u64
        .checked_div(bit1 as u64)
        .ok_or("invalid bit1 for word alignment")?;
    let samples_per_word2 = 32_u64
        .checked_div(bit2 as u64)
        .ok_or("invalid bit2 for word alignment")?;
    if samples_per_word1 == 0 || samples_per_word2 == 0 {
        return Err("invalid samples-per-word while decoding input".into());
    }
    // VSREC shuffle is defined on the original physical 32-bit word boundary.
    // Never bit-shift/repack the physical stream before applying that shuffle:
    // doing so redefines the word boundary and creates four spectral images.
    // Decode from the preceding native word, then select the requested
    // sample inside the decoded word.
    let start_s1_actual_samples = start_s1_samples / samples_per_word1 * samples_per_word1;
    let start_s2_actual_samples = start_s2_samples / samples_per_word2 * samples_per_word2;
    let start_s1_residual_samples = start_s1_samples as i128 - start_s1_actual_samples as i128;
    let start_s2_residual_samples = start_s2_samples as i128 - start_s2_actual_samples as i128;
    let start_s1_bits = sample_to_total_bits(start_s1_actual_samples, bit1)?;
    let start_s2_bits = sample_to_total_bits(start_s2_actual_samples, bit2)?;
    let start_s1_byte = start_s1_bits / 8;
    let start_s2_byte = start_s2_bits / 8;
    let start_s1_bit = (start_s1_bits % 8) as u8;
    let start_s2_bit = (start_s2_bits % 8) as u8;
    println!(
        "[info] Input start ant1: desired sample {} -> native word byte {} + bit {} (word starts at sample {}, offset {} samples)",
        start_s1_samples, start_s1_byte, start_s1_bit, start_s1_actual_samples, start_s1_residual_samples
    );
    println!(
        "[info] Input start ant2: desired sample {} -> native word byte {} + bit {} (word starts at sample {}, offset {} samples)",
        start_s2_samples, start_s2_byte, start_s2_bit, start_s2_actual_samples, start_s2_residual_samples
    );
    if start_s1_residual_samples != 0 || start_s2_residual_samples != 0 {
        println!(
            "[info] Bit-exact seek residual: ant1={} sample(s), ant2={} sample(s)",
            start_s1_residual_samples, start_s2_residual_samples
        );
    }
    // Only the physical reads are word-aligned. Both FFTs and their LO
    // phases start at the requested samples, including inside a packed word.
    let (origin1, origin2) = (start_s1_samples, start_s2_samples);
    let d_seek = band_plan.time_difference(origin1, origin2);
    let d_seek_samples = if band_plan.unequal() {
        (d_seek * fs).round() as i128
    } else {
        origin2 as i128 - origin1 as i128
    };

    let frame_dt = frame_sec;
    // Keep integer/fractional shifts on baseline-relative delay only.
    let residual_on_ant2 = init_delay_samples >= 0;
    println!(
        "[info] Residual delay correction target: {}",
        if residual_on_ant2 { "ant2" } else { "ant1" }
    );
    println!(
        "[info] Fringe-stop carrier frequency: mode={} {}={:.6} MHz {}={:.6} MHz",
        fringe_stop_freq_mode.label(),
        a1_name,
        lo1_mhz,
        a2_name,
        lo2_mhz
    );
    let residual_base = net_d_rel_no_clock0 + clock_delay_s - d_seek;
    println!(
        "[info] Delay residual after read-align: {:+.6} samples ({:+.9e} s)",
        residual_base * fs,
        residual_base
    );
    let geom_delay_table_1s: Option<Arc<[GeomDelaySample]>> = gdi.as_ref().map(|v| {
        let total_duration_sec = processed_sec + model_time_offset_s.abs();

        // Need extra guard points because rate/accel/jerk/snap are obtained
        // by finite differences from the 1-s geometric-delay grid.
        let n_update_secs = total_duration_sec.ceil().max(1.0) as usize;
        let n_points = n_update_secs + 5;

        // delay_grid[i] is evaluated at:
        //   t_abs = total_skip_sec + i [s]
        //
        // The grid spacing is exactly 1 s, so finite-difference denominators
        // are unity in SI units.
        // Keep guard points on both sides so rate/accel/jerk/snap are
        // evaluated by a local quartic fit even at the process edges.
        let guard = 10isize;
        let mut delay_grid = Vec::with_capacity(n_points + 2 * guard as usize);
        for sec in -guard..(n_points as isize + guard) {
            let t_abs_sec = total_skip_sec + sec as f64;
            let mjd_t = v.mjd + t_abs_sec / 86400.0;
            let mjd_tt_t = mjd_t + tt_utc_s / 86400.0;
            let (ra_t, dec_t) = match source_vector_mode {
                geom::SourceVectorMode::MeanGast => {
                    geom::precess_j2000_to_mean_of_date(v.ra_raw, v.dec_raw, mjd_tt_t)
                }
                geom::SourceVectorMode::PnmGast | geom::SourceVectorMode::PnmEra => {
                    (v.ra_raw, v.dec_raw)
                }
            };
            let gd_t = geom::calculate_geometric_delay_full_with_eop(
                ant1_ecef,
                ant2_ecef,
                ra_t,
                dec_t,
                mjd_t,
                v.mjd,
                earth_orientation,
                geom_delay_mode,
                source_vector_mode,
            );
            let nominal_atmosphere =
                if atmosphere.troposphere == atmosphere::TroposphereMode::Nominal {
                    geom::nominal_troposphere_delay(
                        ant1_ecef,
                        ant2_ecef,
                        ra_t,
                        dec_t,
                        mjd_t,
                        earth_orientation,
                        source_vector_mode,
                    )
                } else {
                    0.0
                };
            delay_grid.push(gd_t + nominal_atmosphere);
        }

        let sample = |i: usize, offset: isize| -> f64 {
            let idx = i as isize + guard + offset;
            delay_grid[idx as usize]
        };

        let fit_radius = guard as usize;
        let mut table = Vec::with_capacity(n_points);
        for i in 0..n_points {
            let center_idx = i + guard as usize;
            let (rate_sps, accel_sps2, jerk_sps3, snap_sps4) =
                model_diag::local_quartic_derivatives(&delay_grid, center_idx, fit_radius);
            table.push(GeomDelaySample {
                delay_s: sample(i, 0),
                rate_sps,
                accel_sps2,
                jerk_sps3,
                snap_sps4,
            });
        }

        Arc::from(table.into_boxed_slice())
    });
    let atmosphere_table_1s = if atmosphere.has_input() {
        let duration = processed_sec;
        let first_s = model_time_offset_s.min(0.0);
        let last_s = duration + model_time_offset_s.max(0.0);
        let mut times = vec![first_s, last_s];
        times.extend((first_s.ceil() as i64..last_s.ceil() as i64).map(|i| i as f64));
        let epoch_mjd = geom::parse_epoch_to_mjd(&ep_i)?;
        times.extend(
            atmosphere
                .input_epochs()
                .into_iter()
                .map(|mjd| (mjd - epoch_mjd) * 86400.0 - total_skip_sec)
                .filter(|t| *t > first_s && *t < last_s),
        );
        times.sort_by(f64::total_cmp);
        times.dedup();
        let mut table = Vec::with_capacity(times.len());
        for local_s in times {
            let t = total_skip_sec + local_s;
            let value = eval_atmosphere_at_elapsed(t)?;
            println!("[atmosphere:table] elapsed_s={:+.9} troposphere_delay_s={:+.17e} ionosphere_D_s_hz2={:+.17e} ionosphere_group_s={:+.17e}", t, value.troposphere_delay_s, value.ionosphere_s_hz2, atmosphere::ionosphere_group_delay(value.ionosphere_s_hz2, ionosphere_reference_hz));
            table.push(atmosphere::AtmosphereKnot {
                elapsed_s: local_s,
                sample: value,
            });
        }
        Some(Arc::from(table.into_boxed_slice()))
    } else {
        None
    };
    let extra_delay_accel_sps2 = accel_user_sps2;
    let geom_poly_order = match std::env::var("YI_GEOM_POLY_ORDER") {
        Ok(v) => {
            let order = v
                .trim()
                .parse::<u8>()
                .map_err(|e| format!("invalid YI_GEOM_POLY_ORDER='{v}': {e}"))?;
            if !(1..=4).contains(&order) {
                return Err(format!(
                    "invalid YI_GEOM_POLY_ORDER='{v}': expected 1..4 (1=rate, 2=accel, 3=jerk, 4=snap)"
                )
                .into());
            }
            order
        }
        Err(_) => 4,
    };
    if geom_delay_table_1s.is_some() {
        println!(
            "[info] Delay model refinement: 1-second geometric-delay/rate/accel/jerk/snap table enabled (per-frame eval order {}, process scope, {} entries, model-time offset {:+.3} s)",
            geom_poly_order,
            geom_delay_table_1s.as_ref().map(|t| t.len()).unwrap_or(0),
            model_time_offset_s
        );
        println!(
            "[info] Earth orientation model: DUT1={:+.6}s TT-UTC={:+.6}s xp={:+.6}arcsec yp={:+.6}arcsec source-vector={} delay-mode={}",
            dut1_s,
            tt_utc_s,
            xp_arcsec,
            yp_arcsec,
            source_vector_mode.label(),
            geom_delay_mode.label()
        );
        println!(
            "[info] Delay model time-offset equivalent: {:+.6} s -> geom-rate {:+.6} sample",
            model_time_offset_s,
            model_time_offset_s * geom_rate_at_start_sps * fs
        );
    }
    let delay_cfg = DelayEvalConfig {
        frame_dt,
        model_time_offset_s: model_time_offset_s,
        fs,
        native_fs: [fs1, fs2],
        time_offset_s: total_skip_sec,
        geom_delay_table_1s,
        atmosphere_table_1s,
        ionosphere_reference_hz,
        geom_poly_order,
        coarse_delay_s,
        delay_user_samples,
        extra_delay_rate_sps,
        extra_delay_accel_sps2,
        clock1_delay_s,
        clock1_rate_sps,
        clock1_accel_sps2,
        clock1_jerk_sps3,
        clock1_snap_sps4,
        clock2_delay_s,
        clock2_rate_sps,
        clock2_accel_sps2,
        clock2_jerk_sps3,
        clock2_snap_sps4,
        d_seek,
        residual_on_ant2,
        fx_start_cumulative_seek,
        lo1_hz,
        lo2_hz,
        fx_integer_delay: fx_integer_delay_enabled(),
    };
    println!("[info] Delay model cache: per-sector streaming evaluation");
    let source_name = selected_process
        .as_ref()
        .and_then(|p| p.object.clone())
        .or_else(|| if_d.as_ref().and_then(|d| d.source.clone()))
        .unwrap_or_else(|| "UNKNOWN".into());
    let cor_label_raw = if let Some(label) = args.cor_label_override.as_ref() {
        label.clone()
    } else if matches!(run_mode, RunMode::PhasedArray) {
        "phasedarray".to_string()
    } else {
        if_d.as_ref()
            .and_then(|d| d.stream_label.clone())
            .unwrap_or_else(|| "phasedarray".to_string())
    };
    let cor_label = sanitize_file_token(&cor_label_raw);
    let ant1_name_file = sanitize_file_token(a1_name);
    let ant2_name_file = sanitize_file_token(a2_name);

    if args.model_diagnostics {
        if let Some(source) = gdi.as_ref() {
            let diagnostic_path = o_dir.join(format!(
                "model_diagnostics_{}_{}_{}.tsv",
                ant1_name_file, ant2_name_file, c_tag
            ));
            let carrier_hz = if residual_on_ant2 { lo2_hz } else { lo1_hz };
            let geometry = model_diag::GeometryContext {
                ant1_ecef_m: ant1_ecef,
                ant2_ecef_m: ant2_ecef,
                ra_j2000_rad: source.ra_raw,
                dec_j2000_rad: source.dec_raw,
                reference_mjd_utc: source.mjd,
            };
            let clock_coefficients = model_diag::DelayDerivatives {
                delay_s: clock_delay_s,
                rate_sps: clock_rate_sps,
                accel_sps2: clock_accel_sps2,
                jerk_sps3: clock_jerk_sps3,
                snap_sps4: clock_snap_sps4,
            };
            let other_coefficients = model_diag::DelayDerivatives {
                delay_s: coarse_delay_s + delay_user_samples / fs,
                rate_sps: extra_delay_rate_sps,
                accel_sps2: extra_delay_accel_sps2,
                jerk_sps3: 0.0,
                snap_sps4: 0.0,
            };
            let residual_target = if residual_on_ant2 { a2_name } else { a1_name };
            let diagnostic_input = model_diag_output::DiagnosticInput {
                ant1_name: a1_name.to_string(),
                ant2_name: a2_name.to_string(),
                epoch: ep_i.clone(),
                geometry,
                active_source_mode: source_vector_mode,
                active_delay_mode: geom_delay_mode,
                active_eop: earth_orientation,
                start_elapsed_process_s: total_skip_sec + model_time_offset_s,
                total_skip_s: total_skip_sec,
                model_time_offset_s,
                duration_s: processed_sec,
                frame_dt_s: frame_dt,
                total_frames: total_f,
                fs_hz: fs,
                obs_hz: obs_mhz * 1.0e6,
                carrier_hz,
                clock_epoch_coefficients: clock_coefficients,
                other_epoch_coefficients: other_coefficients,
                read_align_reference_s: read_align_ref_local_s,
                d_seek_s: d_seek,
                residual_target: residual_target.to_string(),
            };
            let baseline = [
                ant2_ecef[0] - ant1_ecef[0],
                ant2_ecef[1] - ant1_ecef[1],
                ant2_ecef[2] - ant1_ecef[2],
            ];
            let baseline_length_m =
                (baseline[0] * baseline[0] + baseline[1] * baseline[1] + baseline[2] * baseline[2])
                    .sqrt();
            println!(
                "[geom-diag:begin] one_run=true raw_fft_runs=1 full_model_variants=16 per_second_tsv={} duration_s={:.9}",
                diagnostic_path.display(),
                processed_sec
            );
            println!(
                "[geom-diag:context] epoch={} reference_mjd_utc={:.12} total_skip_s={:+.17e} model_time_offset_s={:+.17e} frame_dt_s={:.17e} frames={} fs_hz={:.9} obs_hz={:.9} carrier_hz={:.9}",
                ep_i,
                source.mjd,
                total_skip_sec,
                model_time_offset_s,
                frame_dt,
                total_f,
                fs,
                obs_mhz * 1.0e6,
                carrier_hz
            );
            println!(
                "[geom-diag:source] ra_j2000_rad={:+.17e} dec_j2000_rad={:+.17e} ra_j2000_deg={:+.12} dec_j2000_deg={:+.12} source_mode={} delay_mode={} poly_order={}",
                source.ra_raw,
                source.dec_raw,
                source.ra_raw.to_degrees(),
                source.dec_raw.to_degrees(),
                source_vector_mode.label(),
                geom_delay_mode.label(),
                geom_poly_order
            );
            println!(
                "[geom-diag:baseline] ant1={} xyz_m={:+.9},{:+.9},{:+.9} ant2={} xyz_m={:+.9},{:+.9},{:+.9} baseline_2minus1_m={:+.9},{:+.9},{:+.9} length_m={:.9}",
                a1_name,
                ant1_ecef[0], ant1_ecef[1], ant1_ecef[2],
                a2_name,
                ant2_ecef[0], ant2_ecef[1], ant2_ecef[2],
                baseline[0], baseline[1], baseline[2], baseline_length_m
            );
            println!(
                "[geom-diag:eop] dut1_s={:+.17e} tt_minus_utc_s={:+.17e} xp_arcsec={:+.17e} yp_arcsec={:+.17e}",
                dut1_s, tt_utc_s, xp_arcsec, yp_arcsec
            );
            println!(
                "[geom-diag:clock-raw] ant1_epoch={} delay_s={:+.17e} rate_sps={:+.17e} accel_sps2={:+.17e} jerk_sps3={:+.17e} snap_sps4={:+.17e} ant2_epoch={} delay_s={:+.17e} rate_sps={:+.17e} accel_sps2={:+.17e} jerk_sps3={:+.17e} snap_sps4={:+.17e}",
                clock1_epoch.as_deref().unwrap_or("process"),
                clock1_delay_base_s,
                clock1_rate_raw_sps,
                clock1_accel_raw_sps2,
                clock1_jerk_raw_sps3,
                clock1_snap_raw_sps4,
                clock2_epoch.as_deref().unwrap_or("process"),
                clock2_delay_base_s,
                clock2_rate_raw_sps,
                clock2_accel_raw_sps2,
                clock2_jerk_raw_sps3,
                clock2_snap_raw_sps4
            );
            println!(
                "[geom-diag:clock-effective] epoch_mode={} ant1_delay_s={:+.17e} ant1_rate_sps={:+.17e} ant1_accel_sps2={:+.17e} ant1_jerk_sps3={:+.17e} ant1_snap_sps4={:+.17e} ant2_delay_s={:+.17e} ant2_rate_sps={:+.17e} ant2_accel_sps2={:+.17e} ant2_jerk_sps3={:+.17e} ant2_snap_sps4={:+.17e}",
                clock_epoch_mode,
                clock1_delay_s,
                clock1_rate_sps,
                clock1_accel_sps2,
                clock1_jerk_sps3,
                clock1_snap_sps4,
                clock2_delay_s,
                clock2_rate_sps,
                clock2_accel_sps2,
                clock2_jerk_sps3,
                clock2_snap_sps4
            );
            println!(
                "[geom-diag:nongeom] coarse_delay_s={:+.17e} user_delay_sample={:+.17e} rotation_residual_hz={:+.17e} user_rate_hz={:+.17e} extra_delay_rate_sps={:+.17e} user_accel_hz_s={:+.17e} extra_delay_accel_sps2={:+.17e} read_align_ref_s={:+.17e} d_seek_s={:+.17e} residual_target={}",
                coarse_delay_s,
                delay_user_samples,
                rotation_fringe_hz,
                rate_user_hz,
                extra_delay_rate_sps,
                accel_user_hzps,
                extra_delay_accel_sps2,
                read_align_ref_local_s,
                d_seek,
                residual_target
            );
            println!(
                "[geom-diag:phase-convention] correction_cycles=-frequency_hz*delay_s rate_hz=-f*tau1 accel_hz_s=-f*tau2 jerk_hz_s2=-f*tau3 polynomial_deg=c0+c1*dt+c2*dt2+c3*dt3+c4*dt4"
            );
            println!(
                "[geom-diag:not-modeled] {}{}solid-earth-tide ocean-loading pole-tide station-velocity axis-offset gravitational-delay",
                if atmosphere.troposphere == atmosphere::TroposphereMode::Off { "troposphere " } else { "" },
                if atmosphere.ionosphere == atmosphere::IonosphereMode::Off { "ionosphere " } else { "" }
            );
            if atmosphere.troposphere != atmosphere::TroposphereMode::Off || atmosphere.has_input()
            {
                println!("[geom-diag:atmosphere] {}; applied delays include atmosphere group delay at reference RF; geometric variant comparisons exclude atmosphere; ionospheric spectral phase is logged separately", atmosphere.label());
            }
            println!(
                "[geom-diag:warning] pnm-era-engineering is a sign-control path, not standard CIO-plus-ERA"
            );
            let report = model_diag_output::generate_model_diagnostics(
                &diagnostic_input,
                &diagnostic_path,
                |i| integration_plan.frame_midpoint(i, fft_len) * frame_dt,
            )?;
            println!(
                "[geom-diag:time-origin] scan_elapsed_s=0_is_first_data_timestamp frame_midpoint_is_model_evaluation_only data_and_model_times_are_reported_separately"
            );
            println!(
                "[geom-diag:derivative-stencil] {}",
                model_diag::diagnostic_derivative_stencil_label()
            );
            println!(
                "[geom-diag:file] path={} rows={} variants={} correlation_numerics_changed=false",
                report.path.display(),
                report.rows,
                report.variants
            );
            for checkpoint in &report.checkpoints {
                let total_phase_obs = checkpoint.total.phase_derivatives(obs_mhz * 1.0e6);
                let total_phase_carrier = checkpoint.total.phase_derivatives(carrier_hz);
                let phase_coeff = checkpoint.total.phase_polynomial_deg(obs_mhz * 1.0e6);
                let applied = compute_frame_delay_entry(
                    integration_plan.frame_midpoint(checkpoint.frame_idx, fft_len),
                    &delay_cfg,
                    delay_cfg.d_seek,
                );
                let applied_minus_exact_s = applied.full_rel_s - checkpoint.total.delay_s;
                println!(
                    "[geom-diag:checkpoint] point={} frame_idx={} scan_elapsed_s={:.9} data_elapsed_process_s={:.9} data_mjd_utc={:.12} model_elapsed_process_s={:.9} model_mjd_utc={:.12} geom_sample={:+.17e} geom_rate_sample_s={:+.17e} geom_accel_sample_s2={:+.17e} geom_jerk_sample_s3={:+.17e} geom_snap_sample_s4={:+.17e}",
                    checkpoint.label,
                    checkpoint.frame_idx,
                    checkpoint.scan_elapsed_s,
                    checkpoint.data_elapsed_process_s,
                    checkpoint.data_mjd_utc,
                    checkpoint.model_elapsed_process_s,
                    checkpoint.model_mjd_utc,
                    checkpoint.geom.delay_s * fs,
                    checkpoint.geom.rate_sps * fs,
                    checkpoint.geom.accel_sps2 * fs,
                    checkpoint.geom.jerk_sps3 * fs,
                    checkpoint.geom.snap_sps4 * fs
                );
                println!(
                    "[geom-diag:components] point={} clock_delay_sample={:+.17e} clock_rate_sample_s={:+.17e} clock_accel_sample_s2={:+.17e} clock_jerk_sample_s3={:+.17e} clock_snap_sample_s4={:+.17e} other_delay_sample={:+.17e} other_rate_sample_s={:+.17e} other_accel_sample_s2={:+.17e}",
                    checkpoint.label,
                    checkpoint.clock.delay_s * fs,
                    checkpoint.clock.rate_sps * fs,
                    checkpoint.clock.accel_sps2 * fs,
                    checkpoint.clock.jerk_sps3 * fs,
                    checkpoint.clock.snap_sps4 * fs,
                    checkpoint.other.delay_s * fs,
                    checkpoint.other.rate_sps * fs,
                    checkpoint.other.accel_sps2 * fs
                );
                println!(
                    "[geom-diag:total] point={} delay_sample={:+.17e} rate_sample_s={:+.17e} accel_sample_s2={:+.17e} jerk_sample_s3={:+.17e} snap_sample_s4={:+.17e} obs_phase_rate_hz={:+.17e} obs_phase_accel_hz_s={:+.17e} obs_phase_jerk_hz_s2={:+.17e} carrier_phase_rate_hz={:+.17e} carrier_phase_accel_hz_s={:+.17e} carrier_phase_jerk_hz_s2={:+.17e} c1_deg_s={:+.17e} c2_deg_s2={:+.17e} c3_deg_s3={:+.17e} c4_deg_s4={:+.17e}",
                    checkpoint.label,
                    checkpoint.total.delay_s * fs,
                    checkpoint.total.rate_sps * fs,
                    checkpoint.total.accel_sps2 * fs,
                    checkpoint.total.jerk_sps3 * fs,
                    checkpoint.total.snap_sps4 * fs,
                    total_phase_obs.rate_sps,
                    total_phase_obs.accel_sps2,
                    total_phase_obs.jerk_sps3,
                    total_phase_carrier.rate_sps,
                    total_phase_carrier.accel_sps2,
                    total_phase_carrier.jerk_sps3,
                    phase_coeff[1], phase_coeff[2], phase_coeff[3], phase_coeff[4]
                );
                println!(
                    "[geom-diag:applied] point={} full_rel_sample={:+.17e} residual_sample={:+.17e} int1={} int2={} frac1_sample={:+.17e} frac2_sample={:+.17e} applied_minus_exact_sample={:+.17e} applied_minus_exact_phase_deg={:+.17e}",
                    checkpoint.label,
                    applied.full_rel_s * fs,
                    applied.residual_s * fs,
                    applied.int1,
                    applied.int2,
                    applied.frac1 * fs,
                    applied.frac2 * fs,
                    applied_minus_exact_s * fs,
                    -360.0 * obs_mhz * 1.0e6 * applied_minus_exact_s
                );
                let csc_delta_valid = checkpoint.ant1_csc_el_valid && checkpoint.ant2_csc_el_valid;
                let csc_delta = if csc_delta_valid {
                    checkpoint.ant2_csc_el - checkpoint.ant1_csc_el
                } else {
                    0.0
                };
                println!(
                    "[geom-diag:azel] point={} ant1={} az_deg={:.9} el_deg={:.9} csc_el={:+.17e} csc_valid={} ant2={} az_deg={:.9} el_deg={:.9} csc_el={:+.17e} csc_valid={} csc_delta_2minus1={:+.17e} csc_delta_valid={} u_lambda={:+.17e} v_lambda={:+.17e} w_lambda={:+.17e} troposphere_mode={}",
                    checkpoint.label,
                    a1_name,
                    checkpoint.ant1_az_deg,
                    checkpoint.ant1_el_deg,
                    checkpoint.ant1_csc_el,
                    checkpoint.ant1_csc_el_valid,
                    a2_name,
                    checkpoint.ant2_az_deg,
                    checkpoint.ant2_el_deg,
                    checkpoint.ant2_csc_el,
                    checkpoint.ant2_csc_el_valid,
                    csc_delta,
                    csc_delta_valid,
                    checkpoint.u_lambda,
                    checkpoint.v_lambda,
                    checkpoint.w_lambda,
                    atmosphere.troposphere.label()
                );
                for variant in &checkpoint.variants {
                    let geom_phase = variant.geom.phase_derivatives(obs_mhz * 1.0e6);
                    let delta_phase = variant.delta.phase_derivatives(obs_mhz * 1.0e6);
                    println!(
                        "[geom-diag:variant] point={} model={} geom_delay_sample={:+.17e} geom_rate_hz={:+.17e} geom_accel_hz_s={:+.17e} geom_jerk_hz_s2={:+.17e} delta_delay_sample={:+.17e} delta_rate_hz={:+.17e} delta_accel_hz_s={:+.17e} delta_jerk_hz_s2={:+.17e} delta_phase_from_start_deg={:+.17e} delta_phase_after_linear_deg={:+.17e} delta_phase_after_quadratic_deg={:+.17e}",
                        checkpoint.label,
                        variant.key,
                        variant.geom.delay_s * fs,
                        geom_phase.rate_sps,
                        geom_phase.accel_sps2,
                        geom_phase.jerk_sps3,
                        variant.delta.delay_s * fs,
                        delta_phase.rate_sps,
                        delta_phase.accel_sps2,
                        delta_phase.jerk_sps3,
                        variant.delta_phase_from_start_deg,
                        variant.delta_phase_after_linear_deg,
                        variant.delta_phase_after_quadratic_deg
                    );
                }
            }
            println!(
                "[geom-diag:end] collect={} and stdout log; no additional correlation is required for parameter comparison",
                report.path.display()
            );
        } else {
            return Err(
                "--model-diagnostics requires source coordinates; no diagnostic TSV was written"
                    .into(),
            );
        }
    }

    let dump_delay_model = args.model_diagnostics
        || std::env::var("YI_DUMP_DELAY_MODEL")
            .map(|v| {
                let v = v.trim().to_ascii_lowercase();
                !(v.is_empty() || v == "0" || v == "false" || v == "off" || v == "no")
            })
            .unwrap_or(false);
    if dump_delay_model {
        std::fs::create_dir_all(&o_dir)?;
        let dump_path = o_dir.join(format!(
            "delay_model_{}_{}_{}.tsv",
            ant1_name_file, ant2_name_file, c_tag
        ));
        let mut w = BufWriter::new(File::create(&dump_path)?);
        writeln!(
            w,
            "# t_sec\tfull_rel_sample\tresidual_sample\tmodel_rate_sample_s\tmodel_accel_sample_s2\tmodel_jerk_sample_s3\tmodel_snap_sample_s4\tu_lambda\tv_lambda\tw_lambda\tphase_dra_cycles_per_rad\tphase_ddec_cycles_per_rad\tphase_dbx_cycles_per_m\tphase_dby_cycles_per_m\tphase_dbz_cycles_per_m\ttau1_sample\ttau2_sample\tint1\tint2\tfrac1_sample\tfrac2_sample\tfringe_phase_cycles_xmlfreq\tfringe_phase_deg_wrapped\tcarrier_hz\tcarrier_phase_cycles\tcarrier_phase_deg_wrapped"
        )?;
        let dump_secs = processed_sec.ceil().max(1.0) as usize;
        for sec in 0..=dump_secs {
            let midpoint = if total_f > 0 {
                let frame_idx =
                    integration_plan.frame_near_sample((sec as f64 * fs).round() as u64, fft_len);
                integration_plan.frame_midpoint(frame_idx, fft_len)
            } else {
                0.5
            };
            let d = compute_frame_delay_entry(midpoint, &delay_cfg, delay_cfg.d_seek);
            let model_sec = (d.t_mid_s - total_skip_sec).floor().max(0.0) as usize;
            let (model_rate, model_accel, model_jerk, model_snap) = if let Some(table) =
                delay_cfg.geom_delay_table_1s.as_deref()
            {
                let idx = model_sec.min(table.len().saturating_sub(1));
                let g = table[idx];
                (
                    (g.rate_sps
                        + delay_cfg.extra_delay_rate_sps
                        + delay_cfg.extra_delay_accel_sps2 * d.t_mid_s
                        + (delay_cfg.clock2_rate_sps - delay_cfg.clock1_rate_sps)
                        + (delay_cfg.clock2_accel_sps2 - delay_cfg.clock1_accel_sps2) * d.t_mid_s
                        + 0.5
                            * (delay_cfg.clock2_jerk_sps3 - delay_cfg.clock1_jerk_sps3)
                            * d.t_mid_s
                            * d.t_mid_s
                        + (1.0 / 6.0)
                            * (delay_cfg.clock2_snap_sps4 - delay_cfg.clock1_snap_sps4)
                            * d.t_mid_s
                            * d.t_mid_s
                            * d.t_mid_s)
                        * fs,
                    (g.accel_sps2
                        + delay_cfg.extra_delay_accel_sps2
                        + (delay_cfg.clock2_accel_sps2 - delay_cfg.clock1_accel_sps2)
                        + (delay_cfg.clock2_jerk_sps3 - delay_cfg.clock1_jerk_sps3) * d.t_mid_s
                        + 0.5
                            * (delay_cfg.clock2_snap_sps4 - delay_cfg.clock1_snap_sps4)
                            * d.t_mid_s
                            * d.t_mid_s)
                        * fs,
                    (g.jerk_sps3
                        + (delay_cfg.clock2_jerk_sps3 - delay_cfg.clock1_jerk_sps3)
                        + (delay_cfg.clock2_snap_sps4 - delay_cfg.clock1_snap_sps4) * d.t_mid_s)
                        * fs,
                    (g.snap_sps4 + (delay_cfg.clock2_snap_sps4 - delay_cfg.clock1_snap_sps4)) * fs,
                )
            } else {
                (0.0, 0.0, 0.0, 0.0)
            };
            let basis = if let Some(v) = gdi.as_ref() {
                let mjd_t = v.mjd + d.t_mid_s / 86400.0;
                let mjd_tt_t = mjd_t + tt_utc_s / 86400.0;
                let (ra_t, dec_t) = match source_vector_mode {
                    geom::SourceVectorMode::MeanGast => {
                        geom::precess_j2000_to_mean_of_date(v.ra_raw, v.dec_raw, mjd_tt_t)
                    }
                    geom::SourceVectorMode::PnmGast | geom::SourceVectorMode::PnmEra => {
                        (v.ra_raw, v.dec_raw)
                    }
                };
                geom::baseline_phase_basis(
                    ant1_ecef,
                    ant2_ecef,
                    ra_t,
                    dec_t,
                    mjd_t,
                    earth_orientation,
                    source_vector_mode,
                    obs_mhz * 1.0e6,
                )
            } else {
                geom::BaselinePhaseBasis {
                    u_lambda: 0.0,
                    v_lambda: 0.0,
                    w_lambda: 0.0,
                    phase_dra_cycles_per_rad: 0.0,
                    phase_ddec_cycles_per_rad: 0.0,
                    phase_dbx_cycles_per_m: 0.0,
                    phase_dby_cycles_per_m: 0.0,
                    phase_dbz_cycles_per_m: 0.0,
                }
            };
            let phase_cycles = -obs_mhz * 1.0e6 * d.full_rel_s;
            let wrapped = ((phase_cycles.rem_euclid(1.0) + 0.5).rem_euclid(1.0) - 0.5) * 360.0;
            let carrier_hz = if residual_on_ant2 { lo2_hz } else { lo1_hz };
            let carrier_phase_cycles = -carrier_hz * d.full_rel_s;
            let carrier_wrapped =
                ((carrier_phase_cycles.rem_euclid(1.0) + 0.5).rem_euclid(1.0) - 0.5) * 360.0;
            writeln!(
                w,
                "{:.6}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.6}\t{:.6}\t{:.6}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{:.12}\t{}\t{}\t{:.12}\t{:.12}\t{:.12}\t{:.6}\t{:.6}\t{:.12}\t{:.6}",
                sec as f64,
                d.full_rel_s * fs,
                d.residual_s * fs,
                model_rate,
                model_accel,
                model_jerk,
                model_snap,
                basis.u_lambda,
                basis.v_lambda,
                basis.w_lambda,
                basis.phase_dra_cycles_per_rad,
                basis.phase_ddec_cycles_per_rad,
                basis.phase_dbx_cycles_per_m,
                basis.phase_dby_cycles_per_m,
                basis.phase_dbz_cycles_per_m,
                d.tau1_s * fs,
                d.tau2_s * fs,
                d.int1,
                d.int2,
                d.frac1 * fs,
                d.frac2 * fs,
                phase_cycles,
                wrapped,
                carrier_hz,
                carrier_phase_cycles,
                carrier_wrapped,
            )?;
        }
        w.flush()?;
        println!("[info] Delay model dump: {}", dump_path.display());
    }

    if total_f > 0 {
        if is_phased_mode {
            println!("[info] Synthesising output...");
        } else {
            println!("[info] Integrating correlation sectors...");
        }
        let raw_partial_path = o_path.with_extension("raw.part");
        let mut wr: Option<BufWriter<File>> = if write_raw {
            Some(BufWriter::new(File::create(&raw_partial_path)?))
        } else {
            None
        };
        let mut dbg_writer: Option<BufWriter<File>> = if args.debug {
            let debug_base_dir = args
                .schedule
                .as_ref()
                .and_then(|p| p.parent().map(PathBuf::from))
                .unwrap_or_else(|| o_dir.clone());
            let debug_dir = debug_base_dir.join("debug_yi-corr");
            std::fs::create_dir_all(&debug_dir)?;
            let dbg_path = debug_dir.join(format!("debug_{}.log", c_tag));
            println!("[info] Debug log: {}", dbg_path.display());
            let mut w = BufWriter::new(File::create(&dbg_path)?);
            writeln!(w, "# phased_array debug log")?;
            writeln!(
                w,
                "# schedule_mode={schedule_mode} fft={fft_len} fs_hz={fs:.3}"
            )?;
            writeln!(
                w,
                "# process_window: start={} end_floor={} end_offset_s={:.6} length_req_s={:.6} length_proc_s={:.6}",
                c_tag,
                unix_seconds_to_yyyydddhhmmss(c_unix + display_whole_seconds(processed_sec))?,
                processed_sec,
                requested_sec,
                processed_sec
            )?;
            writeln!(
                w,
                "# geom_time_reference: process_epoch={} t_abs=process_epoch+(xml_skip+cli_skip)+frame_mid",
                ep_i
            )?;
            writeln!(
                w,
                "# phase_convention: x12 = X1 * conj(X2), fringe_mix = fr_lo1 * conj(fr_lo2)"
            )?;
            writeln!(
                w,
                "# delay_convention: model=(ant2-ant1), read-align by baseline-relative delay, residual applied on delayed antenna"
            )?;
            writeln!(
                w,
                "# read_align_components_s: geom={:.9e} coarse={:.9e} user={:.9e} clock={:.9e} total={:.9e}",
                geom_delay_at_start_s,
                coarse_delay_s,
                delay_user_samples / fs,
                clock_delay_s,
                net_d0
            )?;
            writeln!(
                w,
                "# read_align_components_samples: geom={:.6} coarse={:.6} user={:.6} clock={:.6} total={:.6}",
                geom_delay_at_start_s * fs,
                coarse_delay_s * fs,
                delay_user_samples,
                clock_delay_s * fs,
                net_d0 * fs
            )?;
            writeln!(
                w,
                "# delay_rate_terms_hz: total={:.9} geom={:.9} clock={:.9} rot_res={:.9} user={:.9}",
                total_rate_hz,
                geometric_rate_hz,
                clock_rate_hz,
                rotation_fringe_hz,
                rate_user_hz
            )?;
            writeln!(
                w,
                "# delay_accel_terms_hz_s: total={:.9e} geom={:.9e} clock={:.9e} user={:.9e}",
                (geom_accel_at_start_sps2 + clock_accel_sps2 + accel_user_sps2) * obs_mhz * 1e6,
                geom_accel_at_start_sps2 * obs_mhz * 1e6,
                clock_accel_sps2 * obs_mhz * 1e6,
                accel_user_hzps
            )?;
            writeln!(
                w,
                "# xcf_phase_bins: a1=[{}..{}) a2=[{}..{}) rotation_bins=({}, {}) phase_start_raw=({}, {}) phase_start_xml=({}, {}) overlap_bins={}",
                ba.a1s,
                ba.a1e,
                ba.a2s,
                ba.a2s + ba.a1e.saturating_sub(ba.a1s),
                rotation_bins1,
                rotation_bins2,
                raw_phase_bins[0],
                raw_phase_bins[1],
                ba.a1s,
                ba.a2s,
                ba.a1e.saturating_sub(ba.a1s)
            )?;
            writeln!(
                w,
                "# clock_epoch: ant1={} dt_s={:+.3} ant2={} dt_s={:+.3}",
                clock1_epoch.as_deref().unwrap_or("-"),
                clock1_epoch_offset_s.unwrap_or(0.0),
                clock2_epoch.as_deref().unwrap_or("-"),
                clock2_epoch_offset_s.unwrap_or(0.0)
            )?;
            writeln!(
                w,
                "# seek_ant1: desired_samples={} actual_samples={} residual_samples={} byte_offset={} bit_offset={} byte_floor_samples={} byte_rounding_loss_samples={}",
                start_s1_samples,
                start_s1_actual_samples,
                start_s1_residual_samples,
                start_s1_byte,
                start_s1_bit,
                (start_s1_byte * 8) / bit1 as u64,
                start_s1_residual_samples.unsigned_abs()
            )?;
            writeln!(
                w,
                "# seek_ant2: desired_samples={} actual_samples={} residual_samples={} byte_offset={} bit_offset={} byte_floor_samples={} byte_rounding_loss_samples={}",
                start_s2_samples,
                start_s2_actual_samples,
                start_s2_residual_samples,
                start_s2_byte,
                start_s2_bit,
                (start_s2_byte * 8) / bit2 as u64,
                start_s2_residual_samples.unsigned_abs()
            )?;
            writeln!(w, "# frame_logging: all frames")?;
            Some(w)
        } else {
            None
        };
        let sectors = &integration_plan.sectors;
        let sector_count = sectors.len();
        let sector_hint = i32::try_from(sector_count).map_err(|_| {
            "too many sectors for the .cor format; shorten the window or increase the integration"
        })?;
        let actual_output_sec = integration_plan.period_s;
        let sec_counts: Vec<_> = sectors.iter().map(|s| s.frame_count(fft_len)).collect();
        println!(
            "[info] Output integration: {} requested {:.9} Hz ({:.9} s), nominal {:.9} s/sector, sectors {} (data duration {:.9} s; {} FFT frames including {} partial)",
            rate_source,
            output_hz,
            output_sec,
            actual_output_sec,
            sector_count,
            processed_sec,
            total_f,
            sectors.iter().filter(|s| s.samples % fft_len as u64 != 0).count()
        );
        let dp1 = Arc::new(build_decode_plan(bit1, sh1.as_ref(), levels1.as_ref())?);
        let dp2 = Arc::new(build_decode_plan(bit2, sh2.as_ref(), levels2.as_ref())?);
        let mut emitted = 0;
        let cor_h_freq_hz = output_obs_mhz * 1e6;
        let inband = if_d.as_ref().and_then(|d| d.inband).unwrap_or(1);
        if inband == 0 || !inband.is_power_of_two() {
            return Err(format!(
                "stream/inband must be a positive power of 2, got {}",
                inband
            )
            .into());
        }
        let cor_bins_total = fft_len / 2;
        if cor_bins_total % inband != 0 {
            return Err(format!(
                "stream/inband={} does not evenly divide {} positive-frequency bins",
                inband, cor_bins_total
            )
            .into());
        }
        let inband_bins = cor_bins_total / inband;
        let inband_fft_len = fft_len / inband;
        if inband_fft_len < 2 || inband_fft_len % 2 != 0 {
            return Err(format!(
                "stream/inband={} leaves invalid .cor FFT length {}",
                inband, inband_fft_len
            )
            .into());
        }
        let inband_fs = fs / inband as f64;
        if args.spectral_line && (inband_fs.fract() != 0.0 || inband_fs > i32::MAX as f64) {
            return Err(
                "spectral-line sampling rate must fit the integer Hz field of the .cor header"
                    .into(),
            );
        }
        let inband_bw_mhz = bw / inband as f64;
        let bw_tag = if (bw - bw.round()).abs() < 1.0e-6 {
            format!("{:.0}", bw.round())
        } else {
            format!("{:.3}", bw).replace(".", "p")
        };
        if inband > 1 {
            println!(
                "[info] In-band output: split {} MHz into {} x {:.6} MHz .cor files ({} bins each)",
                bw_tag, inband, inband_bw_mhz, inband_bins
            );
        }
        let pulsar_runtime = if let Some(cfg) = if_d.as_ref().and_then(|d| d.pulsar.clone()) {
            if write_raw {
                return Err("XML <pulsar> folding is only supported for .cor spectral products, not phased raw output".into());
            }
            if fringe_interval_s.is_some() {
                return Err(
                    "--fringe QL output is not yet supported together with XML <pulsar> folding"
                        .into(),
                );
            }
            let rt = PulsarRuntime::new(cfg, &ep_i, output_obs_mhz, df_hz, cor_bins_total)?;
            println!(
                "[info] Pulsar folding: name={} bins={} period={:.12e}s pdot={:.6e} pddot={:.6e} dm={:.6e} dedisperse={} time-correction={}",
                rt.config().name.as_deref().unwrap_or("-"),
                rt.bins(),
                rt.config().period_s,
                rt.config().pdot,
                rt.config().pddot,
                rt.config().dm,
                rt.config().dedisperse,
                rt.config().time_correction
            );
            Some(rt)
        } else {
            None
        };
        let pulsar_bin_count = pulsar_runtime.as_ref().map(|rt| rt.bins()).unwrap_or(1);
        if concise_console {
            statusln!(
                "[scan] source={} baseline={}-{} epoch={}",
                source_name,
                a1_name,
                a2_name,
                ep_i
            );
            statusln!(
                "       skip={:.6}s length={:.6}s FFT={} sampling={:.6}MS/s bits={}/{} sideband={}/{}",
                total_skip_sec, processed_sec, fft_len, fs / 1e6, bit1, bit2, sb1_s, sb2_s
            );
            statusln!(
                "       RF={:.6}MHz BW={:.6}MHz df={:.6}Hz rotation={:+.6}/{:+.6}MHz",
                output_obs_mhz,
                bw,
                df_hz,
                rot1 / 1e6,
                rot2 / 1e6
            );
            if band_plan.unequal() {
                for (index, (name, low)) in [(a1_name, a1_data_low), (a2_name, a2_data_low)]
                    .into_iter()
                    .enumerate()
                {
                    statusln!(
                        "       input {} RF={:.6}..{:.6}MHz BW={:.6}MHz sampling={:.6}MS/s FFT={}",
                        name,
                        low,
                        low + band_plan.bandwidth_hz[index] / 1e6,
                        band_plan.bandwidth_hz[index] / 1e6,
                        band_plan.sampling_hz[index] / 1e6,
                        band_plan.fft[index]
                    );
                }
                statusln!(
                    "       common={:.6}..{:.6}MHz width={:.6}MHz FFT-window={:.9}s",
                    output_obs_mhz + ba.a1s as f64 * df_hz / 1e6,
                    output_obs_mhz + ba.a1e as f64 * df_hz / 1e6,
                    overlap_mhz,
                    frame_sec
                );
            }
            statusln!(
                "       integration={:.9}s (requested {:.6}Hz; {}) sectors={} inband={} pulse-bins={}",
                actual_output_sec,
                output_hz,
                rate_source,
                sec_counts.len(), inband, pulsar_bin_count
            );
            statusln!(
                "       delay={:+.6}sample rate={:+.6}Hz accel={:+.6}Hz/s coarse={:+.6e}s",
                delay_user_samples,
                rate_user_hz,
                accel_user_hzps,
                coarse_delay_s
            );
            statusln!(
                "       model={}/{} atmosphere={}",
                source_vector_mode.label(),
                geom_delay_mode.label(),
                atmosphere.label()
            );
            if atmosphere.has_input() {
                statusln!("       atmosphere-input={} reference-RF={:.6}MHz shell={:.1}km min-el={:.1}deg", atmosphere.input_label, ionosphere_reference_hz / 1e6, atmosphere.shell_height_km, atmosphere.min_elevation_deg);
            }
            statusln!(
                "       output={} tag={} label={}",
                o_dir.display(),
                c_tag,
                cor_label
            );
        }
        let pbin_tag = |pbin: usize| {
            format!(
                "pbin{:0width$}",
                pbin,
                width = pulsar_bin_count.saturating_sub(1).to_string().len().max(2)
            )
        };
        let make_cor_path = |left: &str, right: &str, ch: usize, pbin: Option<usize>| {
            let pbin_suffix = pbin
                .map(|b| format!(".{}", pbin_tag(b)))
                .unwrap_or_default();
            if inband == 1 {
                o_dir.join(format!(
                    "{}_{}_{}_{}{}.cor",
                    left, right, c_tag, cor_label, pbin_suffix
                ))
            } else {
                o_dir.join(format!(
                    "{}_{}_{}_{}.ch{}bw{}{}.cor",
                    left,
                    right,
                    c_tag,
                    cor_label,
                    ch + 1,
                    bw_tag,
                    pbin_suffix
                ))
            }
        };
        let make_cor_header = |ch: usize| CorHeaderConfig {
            sampling_speed_hz: if inband == 1 {
                fs.round() as i32
            } else {
                inband_fs.round() as i32
            },
            observing_frequency_hz: if inband == 1 {
                cor_h_freq_hz
            } else {
                (output_obs_mhz + ch as f64 * inband_bw_mhz) * 1.0e6
            },
            fft_point: if inband == 1 {
                fft_len as i32
            } else {
                inband_fft_len as i32
            },
            number_of_sector_hint: sector_hint,
            clock_reference_unix_sec: c_unix,
            source_name: source_name.clone(),
            source_ra_rad: gdi.as_ref().map(|v| v.ra_header).unwrap_or(0.0),
            source_dec_rad: gdi.as_ref().map(|v| v.dec_header).unwrap_or(0.0),
        };
        let create_cor_writers = |enabled: bool,
                                  left_file: &str,
                                  right_file: &str,
                                  st1: CorStation<'_>,
                                  st2: CorStation<'_>|
         -> Result<Vec<CorWriter>, DynError> {
            if !enabled {
                return Ok(Vec::new());
            }
            let mut writers = Vec::with_capacity(inband * pulsar_bin_count);
            for pbin in 0..pulsar_bin_count {
                for ch in 0..inband {
                    writers.push(CorWriter::create(
                        &make_cor_path(
                            left_file,
                            right_file,
                            ch,
                            if pulsar_bin_count > 1 {
                                Some(pbin)
                            } else {
                                None
                            },
                        ),
                        &make_cor_header(ch),
                        st1,
                        st2,
                    )?);
                }
            }
            Ok(writers)
        };
        let (phased_reference_name, phased_reference_ecef) = if residual_on_ant2 {
            (a1_name, ant1_ecef)
        } else {
            (a2_name, ant2_ecef)
        };
        let phased_code = phased_name.as_bytes().first().copied().unwrap_or(b'M');
        let mut cw_ph = create_cor_writers(
            phased_diagnostics,
            &phased_name,
            &phased_name,
            CorStation {
                name: &phased_name,
                code: phased_code,
                ecef_m: phased_reference_ecef,
            },
            CorStation {
                name: &phased_name,
                code: phased_code,
                ecef_m: phased_reference_ecef,
            },
        )?;
        let mut cw_11 = create_cor_writers(
            write_acf_cor,
            &ant1_name_file,
            &ant1_name_file,
            CorStation {
                name: a1_name,
                code: a1_code,
                ecef_m: ant1_ecef,
            },
            CorStation {
                name: a1_name,
                code: a1_code,
                ecef_m: ant1_ecef,
            },
        )?;
        let mut cw_12 = create_cor_writers(
            write_xcf_cor,
            &ant1_name_file,
            &ant2_name_file,
            CorStation {
                name: a1_name,
                code: a1_code,
                ecef_m: ant1_ecef,
            },
            CorStation {
                name: a2_name,
                code: a2_code,
                ecef_m: ant2_ecef,
            },
        )?;
        let mut cw_22 = create_cor_writers(
            write_acf_cor,
            &ant2_name_file,
            &ant2_name_file,
            CorStation {
                name: a2_name,
                code: a2_code,
                ecef_m: ant2_ecef,
            },
            CorStation {
                name: a2_name,
                code: a2_code,
                ecef_m: ant2_ecef,
            },
        )?;
        let mut cor_write_buf = vec![Complex::new(0.0_f32, 0.0_f32); inband_bins];

        let ql_fringe_dir = fringe_interval_s.map(|_| {
            let schedule_base = args
                .schedule
                .as_ref()
                .and_then(|p| p.file_stem())
                .and_then(|s| s.to_str())
                .map(sanitize_file_token)
                .unwrap_or_else(|| "direct".to_string());
            o_dir
                .join("fringe_yicorr_ql")
                .join(schedule_base)
                .join(&process_epoch_tag)
        });
        let mut ql_fringe_acc = ql_fringe_dir
            .as_ref()
            .map(|_| vec![Complex::new(0.0_f64, 0.0_f64); cor_bins_total]);
        let mut ql_fringe_samples = 0_u64;
        let mut ql_fringe_start_offset_s = 0.0_f64;
        let mut ql_fringe_index = 0usize;

        let block_count: usize = sec_counts
            .iter()
            .map(|&n| n.div_ceil(io_chunk_frames))
            .sum();
        let paired_ready_capacity = if let Some(seconds) = args.buffer_seconds {
            let target = ((seconds / frame_sec).ceil() as usize).min(total_f);
            input_pipeline::prefill_chunk_count(&sec_counts, io_chunk_frames, target).max(1)
        } else {
            io_pipeline_depth.min(block_count)
        };
        println!(
            "[info] I/O prefetch: bounded streaming reader (chunk={} frames, ready={} chunks, reusable-slots={})",
            io_chunk_frames, paired_ready_capacity, paired_ready_capacity + 2
        );
        let read_align_first = compute_frame_delay_entry(
            integration_plan.frame_midpoint(0, fft_len),
            &delay_cfg,
            d_seek,
        );
        let read_align_last_frame = total_f.saturating_sub(1);
        let read_align_last = compute_frame_delay_entry(
            integration_plan.frame_midpoint(read_align_last_frame, fft_len),
            &delay_cfg,
            d_seek,
        );
        let read_align_drift_samples =
            (read_align_last.full_rel_s - read_align_first.full_rel_s).abs() * fs;
        let sector_readalign_threshold_samples = ((fft_len as f64) * 0.25).max(128.0);
        let use_sector_readalign = read_align_drift_samples > sector_readalign_threshold_samples;
        println!(
            "[info] Read-align mode: {}{} (full_rel drift {:+.3} sample over process, threshold {:.1} sample)",
            if use_sector_readalign { "adaptive-sector" } else { "fixed-process" },
            if fx_start_cumulative_seek { "; start-cumulative integer seek" } else { "" },
            (read_align_last.full_rel_s - read_align_first.full_rel_s) * fs,
            sector_readalign_threshold_samples
        );
        if fx_integer_delay_enabled() {
            println!(
                "[info] FX delay correction: integer sample tracking enabled; phase slope uses fractional delay only"
            );
        } else {
            println!(
                "[warn] FX delay correction: legacy mode, full residual delay is left in post-FFT phase slope (YI_FX_INT_DELAY=0)"
            );
        }

        let synth_produced_chunks = Arc::new(AtomicUsize::new(0));
        let mut synth_consumed_chunks = 0usize;
        let fx_delay_phase_offset_samples = fx_delay_phase_offset_samples();
        if fx_delay_phase_offset_samples != 0.0 {
            println!(
                "[info] FX user delay offset: {:+.6} sample added to post-FFT phase-delay correction only",
                fx_delay_phase_offset_samples
            );
        }
        let mut io_sectors = Vec::with_capacity(sector_count);
        let mut grid_phases = Vec::new();
        for &sector in sectors {
            // Track the sector-level read anchor using the delay at the sector midpoint.
            // The remaining per-frame residual is split into integer + fractional
            // parts relative to this sector d_seek.
            // Keep the physical read branch and the delay-model branch
            // consistent.  In fixed-process mode, both must remain tied to the
            // initial process d_seek.  Only adaptive-sector read-align is
            // allowed to move the raw/decode window and update the sector
            // d_seek.  Otherwise the read branch silently changes at the
            // +/-0.5 sample boundaries even though the log says fixed-process.
            let sector_d_seek_samples = if use_sector_readalign {
                let mid = sector.frame_midpoint(sector.frame_count(fft_len) / 2, fft_len);
                let delay = compute_frame_delay_entry(mid, &delay_cfg, delay_cfg.d_seek);
                (delay.full_rel_s * fs).round() as i128
            } else {
                d_seek_samples
            };
            let delta_samples = if use_sector_readalign {
                sector_d_seek_samples - d_seek_samples
            } else {
                0
            };

            let [offset1, offset2] = band_plan
                .ratios
                .map(|ratio| sector.start_sample as i128 * ratio as i128);
            let mut sector_s1 = origin1 as i128 + offset1;
            let mut sector_s2 = origin2 as i128 + offset2;
            if use_sector_readalign {
                if residual_on_ant2 {
                    sector_s2 += if band_plan.unequal() {
                        ((sector_d_seek_samples as f64 / fs - d_seek) * fs2).round() as i128
                    } else {
                        delta_samples
                    };
                } else {
                    sector_s1 -= if band_plan.unequal() {
                        ((sector_d_seek_samples as f64 / fs - d_seek) * fs1).round() as i128
                    } else {
                        delta_samples
                    };
                }
            }
            if sector_s1 < 0 || sector_s2 < 0 {
                return Err(format!(
                    "negative sector read start: ant1={} ant2={} sector_frame={}",
                    sector_s1, sector_s2, sector.first_frame
                )
                .into());
            }
            let logical = [sector_s1 as u64, sector_s2 as u64];
            io_sectors.push(input_pipeline::Sector {
                integration: sector,
                starts: [0; 2],
                samples: file_samples,
                origins: [sector_s1 - first_samples[0], sector_s2 - first_samples[1]],
                d_seek: band_plan.time_difference(logical[0], logical[1]),
            });
            if rotation_bins1 != rotation_bins2 {
                // A whole native FFT advances the LO phase by an integer number of cycles.
                let ant = if residual_on_ant2 { 0 } else { 1 };
                grid_phases.push(band_plan.grid_phase(
                    ant,
                    logical[ant],
                    rotation_bins2 - rotation_bins1,
                ));
            }
        }
        if args.read_batch_mib != 0 {
            println!(
                "[info] Input read batching: {} MiB per antenna; reusable packed buffers",
                args.read_batch_mib
            );
        }
        let mut histograms = [None, None];
        if let Some(schedule) = args
            .schedule
            .as_ref()
            .filter(|_| matches!(run_mode, RunMode::Corr))
        {
            let schedule_name = sanitize_file_token(
                schedule
                    .file_stem()
                    .and_then(|name| name.to_str())
                    .unwrap_or("schedule"),
            );
            let dir = o_dir.join("bit_hist");
            std::fs::create_dir_all(&dir)?;
            let epoch =
                cor::split_sec_nsec(sector_epoch_s, sector_epoch_fraction + total_skip_sec)?;
            for (ant, (plan, rate)) in [(&dp1, fs1), (&dp2, fs2)].into_iter().enumerate() {
                // Match the FFT reader's sample-aligned physical words.
                if 32 % plan.histogram_bits() != 0 {
                    eprintln!(
                        "[warn] bit_hist ant{} requires a sample depth that divides 32",
                        ant + 1
                    );
                    continue;
                }
                let path = dir.join(format!(
                    "{schedule_name}_{c_tag}_{ant1_name_file}-{ant2_name_file}_{cor_label}_ant{}_bitihist.txt",
                    ant + 1
                ));
                histograms[ant] = Some(input_pipeline::BitHistogram::create(
                    path,
                    Arc::clone(plan),
                    rate,
                    epoch,
                )?);
            }
            println!("[info] Bit histograms: {}", dir.display());
        }
        let mut input_balance = cpu_balance::InputBalance::default();
        let mut reader_pipeline = input_pipeline::Pipeline::start(
            [a1p.clone(), a2p.clone()],
            [bit1, bit2],
            [fft_len1, fft_len2],
            io_sectors,
            delay_cfg.clone(),
            io_chunk_frames,
            paired_ready_capacity,
            args.usb,
            args.read_batch_mib as usize * 1024 * 1024,
            reader_core,
            input_balance.shared,
            Arc::clone(&synth_produced_chunks),
            histograms,
        );
        let need_acf_products = write_acf_cor;
        let need_xcf_products = write_xcf_cor;
        let acf_peak_debug = acf_peak_dbg_enabled();
        let ordinary_spectra = pulsar_runtime.is_none();
        let fft_peak_debug = fft_peak_dbg_enabled();
        let output_start = match out_grid {
            OutputGrid::Ant1 => ba.a1s,
            OutputGrid::Ant2 => ba.a2s,
        };
        let overlap_len = ba.a1e - ba.a1s;
        let xcf_frame_phase = |d: FrameDelayEntry| {
            let (mut phase, mut step) = xcf_phase_start_and_step(
                df_hz,
                d.frac1,
                d.frac2,
                raw_phase_bins[0],
                raw_phase_bins[1],
            );
            if let Some(correction) = args.multiband_correction.as_ref() {
                let (extra_phase, extra_step) = correction.phase_start_and_step(
                    args.multiband_band_index,
                    d.t_mid_s,
                    output_obs_mhz * 1e6 + output_start as f64 * df_hz,
                    df_hz,
                );
                phase *= extra_phase;
                step *= extra_step;
            }
            (phase, step)
        };
        // Represent each rotation by its origin instead of a per-bin table.
        let half = fft_len / 2 + 1;
        let grid_map1 = build_fft_xml_grid_map(
            fft_len1,
            rotation_bins1,
            half,
            !residual_on_ant2 || sub_bin_hz[0] != 0.0,
        );
        let grid_map2 = build_fft_xml_grid_map(
            fft_len2,
            rotation_bins2,
            half,
            residual_on_ant2 || sub_bin_hz[1] != 0.0,
        );
        let direct_src1 = contiguous_fft_src_start(&grid_map1, ba.a1s, overlap_len);
        let direct_src2 = contiguous_fft_src_start(&grid_map2, ba.a2s, overlap_len);
        let native_rotation_bins = match out_grid {
            OutputGrid::Ant1 => rotation_bins1,
            OutputGrid::Ant2 => rotation_bins2,
        };
        let native_start = usize::try_from(output_start as isize - native_rotation_bins)
            .ok()
            .filter(|&k| k <= half - overlap_len);
        let direct_beam = direct_src1.zip(direct_src2).zip(native_start);
        match (direct_src1, direct_src2) {
            (Some(src1), Some(src2)) => println!(
                "[info] Correlation grid path: direct contiguous FFT bins (src starts {}, {})",
                src1, src2
            ),
            _ => println!("[info] Correlation grid path: general mapped/Hermitian FFT bins"),
        }
        let mut acc_ph_total = if phased_diagnostics {
            Some(vec![0.0; fft_len / 2 + 1])
        } else {
            None
        };
        let mut acc_11_total = if phased_diagnostics {
            vec![0.0; fft_len / 2 + 1]
        } else {
            Vec::new()
        };
        let mut acc_22_total = if phased_diagnostics {
            vec![0.0; fft_len / 2 + 1]
        } else {
            Vec::new()
        };
        if need_xcf_products {
            println!(
                "[info] XCF phase bins: a1=[{}..{}) a2=[{}..{}) rotation_bins=({}, {}) phase_start_used_raw=({}, {}) phase_start_xml=({}, {}) overlap_bins={}",
                ba.a1s,
                ba.a1e,
                ba.a2s,
                ba.a2s + ba.a1e.saturating_sub(ba.a1s),
                rotation_bins1,
                rotation_bins2,
                raw_phase_bins[0],
                raw_phase_bins[1],
                ba.a1s,
                ba.a2s,
                ba.a1e.saturating_sub(ba.a1s)
            );
        }
        let synth_stats_start = Instant::now();
        let mut timing_prefill_s = 0.0;
        if args.buffer_seconds.is_some() {
            let start = Instant::now();
            let (frames, bytes) = reader_pipeline.prefill()?;
            timing_prefill_s = start.elapsed().as_secs_f64();
            println!("[info] RAM prefill: {:.6} observation s, {:.1} MiB, {:.3}s elapsed; consumed slots refill concurrently", frames as f64 * frame_sec, bytes as f64 / 1048576.0, timing_prefill_s);
        }
        let mut synth_read_bytes_total: u64 = 0;
        let mut synth_queue_hwm = 0usize;
        let mut timing_delay_s = 0.0_f64;
        let mut timing_input_read_s = 0.0_f64;
        let mut timing_overlap_s = 0.0_f64;
        let mut timing_histogram_s = 0.0_f64;
        let mut timing_recv_wait_s = 0.0_f64;
        let mut timing_compute_s = 0.0_f64;
        let mut timing_output_s = 0.0_f64;
        let timing_sample_stride = synth_timing_sample_stride();
        let mut timing_sample_decode_s = 0.0_f64;
        let mut timing_sample_fft_s = 0.0_f64;
        let mut timing_sample_accum_s = 0.0_f64;
        let mut timing_sample_frames = 0usize;
        let mut batch_ph = Vec::new();
        let mut batch_11 = Vec::new();
        let mut batch_12 = Vec::new();
        let mut batch_22 = Vec::new();
        let new_fold = |rt: &PulsarRuntime| FoldAccum::new(rt.bins(), half, need_acf_products);
        let mut batch_fold = pulsar_runtime.as_ref().map(new_fold);
        let worker_count = cpu_threads
            .min(io_chunk_frames)
            .min(sec_counts.iter().copied().max().unwrap_or(0));
        let mut cpu_balance = args
            .cpu_auto
            .then(|| cpu_balance::Balance::new(worker_count));
        if cpu_balance.is_some() {
            println!(
                "[info] CPU auto: max-compute-jobs={} initial={} ({}; continuous input/compute sampling)",
                worker_count,
                worker_count,
                if reader_core.is_some() { "I/O CPU reserved" } else { "CPU affinity disabled" }
            );
        }
        let quantize_plan = if write_raw {
            Some(QuantizePlan::new(bit_out, &levels_out, &output_shuffle)?)
        } else {
            None
        };
        let mut raw_encoded = Vec::new();
        // Apply the baseline-relative phase to the antenna already tracking
        // the delay. The reference antenna can use a real FFT at its own rate.
        let tracked = usize::from(residual_on_ant2);
        let reference = 1 - tracked;
        let station_names = [a1_name, a2_name];
        let format_station = match out_grid {
            OutputGrid::Ant1 => 0,
            OutputGrid::Ant2 => 1,
        };
        // For unequal rates, only the station on the output grid needs ACF
        // bins outside the overlap. Diagnostics that inspect the entire native
        // spectrum explicitly keep the full FFT.
        let wide_station = 1 - format_station;
        let mut fft_planner = rustfft::FftPlanner::<f32>::new();
        let band_fft_plan = if band_plan.unequal() && !args.debug && !fft_peak_debug {
            // A slightly longer small FFT reduces the number of partial
            // spectra to merge. Keep its complex working buffer cache sized.
            let short_len = if fft_len <= 8192 && band_plan.ratios[wide_station] >= 16 {
                fft_len
            } else {
                fft_len / 2
            };
            [direct_src1, direct_src2][wide_station]
                .and_then(|first| {
                    BandFftPlan::new(
                        band_plan.fft[wide_station],
                        short_len,
                        first..first + overlap_len,
                        &mut fft_planner,
                    )
                })
                .map(Arc::new)
        } else {
            None
        };
        if let Some(plan) = band_fft_plan.as_ref() {
            let bins = plan.native_bins();
            println!(
                "[info] {} FFT: selected native bins [{}..{}), {} transforms of {} points",
                station_names[wide_station],
                bins.start,
                bins.end,
                plan.lanes(),
                plan.short_len(),
            );
        }
        let reference_start_s =
            [origin1, origin2][reference] as f64 / band_plan.sampling_hz[reference];
        let native_mixer: Vec<_> = if write_raw && sub_bin_hz[format_station] != 0.0 {
            (0..fft_len)
                .map(|i| {
                    let cycles =
                        -sub_bin_hz[format_station] * (i as f64 - fft_len as f64 * 0.5) / fs;
                    phase_to_f32(Complex::from_polar(
                        2.0 / fft_len as f64,
                        std::f64::consts::TAU * cycles,
                    ))
                })
                .collect()
        } else {
            Vec::new()
        };
        let lo_cycles = [0, 1].map(|ant| sub_bin_hz[ant] / band_plan.sampling_hz[ant]);
        let mut real_fft_planner = realfft::RealFftPlanner::<f32>::new();
        let fft_plans = [0, 1].map(|ant| {
            if let Some(band) = band_fft_plan.as_ref().filter(|_| ant == wide_station) {
                VoltageFftPlan::Band(Arc::clone(band))
            } else if ant == tracked || sub_bin_hz[ant] != 0.0 {
                VoltageFftPlan::Complex(fft_planner.plan_fft_forward(band_plan.fft[ant]))
            } else {
                VoltageFftPlan::Real(real_fft_planner.plan_fft_forward(band_plan.fft[ant]))
            }
        });
        let beam_plan = write_raw.then(|| {
            if native_mixer.is_empty() {
                BeamInversePlan::Real(real_fft_planner.plan_fft_inverse(fft_len))
            } else {
                BeamInversePlan::Complex(fft_planner.plan_fft_inverse(fft_len))
            }
        });
        let fringe_rate_scale_hz =
            fringe_reference_hz + [lo1_hz - a1_data_low * 1e6, lo2_hz - a2_data_low * 1e6][tracked];
        let fringe_ionosphere_cycles = if ionosphere_phase_basis.is_some() {
            atmosphere::ionosphere_phase_basis(fringe_reference_hz, ionosphere_reference_hz)
                / std::f64::consts::TAU
        } else {
            0.0
        };
        let fringe_sign = [-1.0, 1.0][tracked];
        struct ThreadAccum {
            beam: Option<BeamInverse>,
            acc_ph: Vec<f64>,
            acc_11: Vec<f64>,
            acc_12: Vec<Complex<f64>>,
            acc_22: Vec<f64>,
            fold: Option<FoldAccum>,
            samples: Vec<f32>,
            fft: [VoltageFft; 2],
            decode: DecodeWindowScratch,
            timing_decode_s: f64,
            timing_fft_s: f64,
            timing_accum_s: f64,
            timing_samples: usize,
        }
        let half = fft_len / 2 + 1;
        // Forward spectra own their data. The decoded voltages can be overwritten
        // by the second antenna and then by the inverse beam transform.
        let input_lens = fft_plans.each_ref().map(VoltageFftPlan::input_buffer_len);
        let sample_capacity = input_lens[0].max(input_lens[1]);
        let mut workers: Vec<_> = {
            statusln!(
                "[corr] pre-FFT complex fringe rotation at {fringe_reference_hz:.3} Hz, tracking {}",
                station_names[tracked]
            );
            (0..worker_count)
                .map(|_| ThreadAccum {
                    beam: beam_plan.as_ref().map(BeamInverse::new),
                    acc_ph: if phased_diagnostics {
                        vec![0.0; half]
                    } else {
                        Vec::new()
                    },
                    acc_11: if need_acf_products && (ordinary_spectra || acf_peak_debug) {
                        vec![0.0; half]
                    } else {
                        Vec::new()
                    },
                    acc_12: if need_xcf_products && ordinary_spectra {
                        vec![Complex::new(0.0_f64, 0.0_f64); half]
                    } else {
                        Vec::new()
                    },
                    acc_22: if need_acf_products && (ordinary_spectra || acf_peak_debug) {
                        vec![0.0; half]
                    } else {
                        Vec::new()
                    },
                    fold: None,
                    samples: vec![0.0; sample_capacity],
                    fft: [0, 1].map(|ant| VoltageFft::new(&fft_plans[ant])),
                    decode: DecodeWindowScratch::new(),
                    timing_decode_s: 0.0,
                    timing_fft_s: 0.0,
                    timing_accum_s: 0.0,
                    timing_samples: 0,
                })
                .collect()
        };
        for _ in 0..block_count {
            let timing_recv_start = Instant::now();
            let block = reader_pipeline.recv()?;
            let block_wait_s = timing_recv_start.elapsed().as_secs_f64();
            timing_recv_wait_s += block_wait_s;
            let si = block.sector;
            let integration = sectors[si];
            let nf = block.delays.len();
            let last_chunk = block.frame + nf == sec_counts[si];
            if args.buffer_seconds.is_some()
                && last_chunk
                && ((si + 1) % 10 == 0 || si + 1 == sec_counts.len())
            {
                println!("\n[info] RAM ready at sector {}: {:.6} observation s (excludes current compute block)", si + 1, reader_pipeline.ready_frames() as f64 * frame_sec);
            }
            let [sector_sample_start1, sector_sample_start2] = block.starts;
            let frame_delays = &block.delays;
            timing_delay_s += block.delay_s;
            timing_input_read_s += block.read_s;
            timing_overlap_s += block.overlap_s;
            timing_histogram_s += block.histogram_s;
            if args.debug && need_xcf_products {
                print_delay_debug_samples(
                    &format!("delay sector {}", si + 1),
                    emitted,
                    &frame_delays,
                    fs,
                );
                if !frame_delays.is_empty() {
                    let mid_idx = frame_delays.len() / 2;
                    let sample_refs = [
                        ("start", 0usize),
                        ("mid", mid_idx),
                        ("end", frame_delays.len() - 1),
                    ];
                    for (pos, idx) in sample_refs {
                        let d = frame_delays[idx];
                        let fr_mix = d.fr_lo1 * d.fr_lo2.conj();
                        let fr_mix_deg = (fr_mix.im as f64).atan2(fr_mix.re as f64).to_degrees();
                        println!(
                            "[info] XCF phase reference sector {} {}: frame={} t_mid={:.9e}s f_ref_xml={:.6}MHz fr_mix={:+.6}deg raw_phase_bins=({}, {}) xml_phase_bins=({}, {})",
                            si + 1,
                            pos,
                            emitted + idx,
                            d.t_mid_s,
                            obs_mhz,
                            fr_mix_deg,
                            raw_phase_bins[0],
                            raw_phase_bins[1],
                            ba.a1s,
                            ba.a2s
                        );
                    }
                }
            }
            if args.debug && !need_xcf_products {
                print_delay_debug_samples(
                    &format!("sector {}", si + 1),
                    emitted,
                    &frame_delays,
                    fs,
                );
            }
            if let Some(dw) = dbg_writer.as_mut() {
                writeln!(
                    dw,
                    "[sector {}] frames={} start_frame={}",
                    si + 1,
                    nf,
                    emitted
                )?;
                for i in 0..nf {
                    let d = frame_delays[i];
                    writeln!(
                        dw,
                        "  frame={} t_mid={:.9e} full_rel_samples={:.9} residual_samples={:.9} tau1_samples={:.9} tau2_samples={:.9} int1={} int2={} frac1_samples={:.9} frac2_samples={:.9}",
                        emitted + i,
                        d.t_mid_s,
                        d.full_rel_s * fs,
                        d.residual_s * fs,
                        d.tau1_s * fs,
                        d.tau2_s * fs,
                        d.int1,
                        d.int2,
                        d.frac1 * fs,
                        d.frac2 * fs
                    )?;
                }
            }
            synth_consumed_chunks += 1;
            let raw1: &[u8] = &block.raw[0];
            let raw2: &[u8] = &block.raw[1];
            synth_read_bytes_total += (raw1.len() + raw2.len()) as u64;
            let produced = synth_produced_chunks.load(Ordering::Relaxed);
            let consumed = synth_consumed_chunks;
            synth_queue_hwm = synth_queue_hwm.max(produced.saturating_sub(consumed));
            let timing_compute_start = Instant::now();
            {
                let active = cpu_balance
                    .as_ref()
                    .map_or(workers.len(), |b| b.active())
                    .min(cpu_threads - usize::from(input_balance.shared))
                    .min(workers.len())
                    .min(nf);
                let packed = if write_raw {
                    let len = nf.checked_mul(bpf_o).ok_or("RAW block size overflow")?;
                    if len > raw_encoded.capacity() {
                        raw_encoded.try_reserve_exact(len - raw_encoded.len())?;
                    }
                    raw_encoded.resize(len, 0);
                    Some(raw_encoded.as_mut_slice())
                } else {
                    None
                };
                let jobs = frame_jobs::FrameJobs::new(nf, active, packed, bpf_o);
                let chunk_abs_start1 = sector_sample_start1;
                let chunk_abs_start2 = sector_sample_start2;
                let grid_phase = grid_phases
                    .get(si)
                    .copied()
                    .unwrap_or(Complex::new(1.0, 0.0));
                let (weight1, weight2) = match out_grid {
                    OutputGrid::Ant1 => {
                        (Complex::new(w1 as f32, 0.0), grid_phase.conj() * w2 as f32)
                    }
                    OutputGrid::Ant2 => (grid_phase * w1 as f32, Complex::new(w2 as f32, 0.0)),
                };
                let out = workers[..active]
                    .par_iter_mut()
                    .filter_map(|st| {
                        // Avoid clearing and reducing empty accumulators on short blocks.
                        let mut frames = jobs.frames();
                        frames
                            .next()
                            .map(|first| (st, std::iter::once(first).chain(frames)))
                    })
                    .map(|(st, frames)| {
                        st.acc_ph.fill(0.0);
                        st.acc_11.fill(0.0);
                        st.acc_12.fill(Complex::new(0.0, 0.0));
                        st.acc_22.fill(0.0);
                        if let Some(fold) = st.fold.as_mut() {
                            fold.clear();
                        } else if let Some(rt) = pulsar_runtime.as_ref() {
                            st.fold = Some(new_fold(rt));
                        }
                        st.timing_decode_s = 0.0;
                        st.timing_fft_s = 0.0;
                        st.timing_accum_s = 0.0;
                        st.timing_samples = 0;
                        let (mut edge_delay, mut edge_ionosphere) = (0.0, 0.0);
                        let mut next_contiguous_frame = None;
                        for (i, packed) in frames {
                            let d = frame_delays[i];
                            let frame = block.frame + i;
                            let valid = integration.frame_samples(frame, fft_len);
                            let [valid1, valid2] = band_plan.ratios.map(|ratio| valid * ratio);
                            let timing_frame_sampled = i % timing_sample_stride == 0;
                            let timing_fft_start = timing_frame_sampled.then(Instant::now);
                            // Consecutive windows share an edge. A new job can
                            // begin elsewhere, so evaluate its starting edge.
                            if next_contiguous_frame != Some(i) {
                                (_, edge_delay, edge_ionosphere) = baseline_delay_at_frame_time(
                                    integration.frame_start(frame, fft_len),
                                    &delay_cfg,
                                );
                            }
                            next_contiguous_frame = Some(i + 1);
                            let frame_start = integration.frame_start_sample(frame, fft_len);
                            let frame_end = frame_start + valid as u64;
                            let (_, next_delay, next_ionosphere) = baseline_delay_at_frame_time(
                                frame_end as f64 / fft_len as f64,
                                &delay_cfg,
                            );
                            let fringe_cycles = fringe_rate_scale_hz * (next_delay - edge_delay)
                                - fringe_ionosphere_cycles * (next_ionosphere - edge_ionosphere);
                            edge_delay = next_delay;
                            edge_ionosphere = next_ionosphere;
                            let frame_midpoint_s = (frame_start as f64 / fft_len as f64
                                + 0.5 * valid as f64 / fft_len as f64)
                                * frame_sec;
                            let midpoint_s = reference_start_s + frame_midpoint_s;
                            let lo_phase =
                                sub_bin_hz.map(|hz| carrier_phase_from_delay(-hz, midpoint_s));
                            let native_samples = [valid1, valid2];
                            let mut midpoint = lo_phase;
                            midpoint[tracked] = [d.fr_lo1, d.fr_lo2][tracked] * lo_phase[tracked];
                            let mut cycles = lo_cycles;
                            cycles[tracked] = fringe_cycles
                                * (fringe_sign / native_samples[tracked] as f64)
                                + lo_cycles[tracked];
                            if let Some(t) = timing_fft_start {
                                st.timing_fft_s += t.elapsed().as_secs_f64();
                            }
                            let timing_decode_start = timing_frame_sampled.then(Instant::now);
                            let [fft1, fft2] = &mut st.fft;
                            let window1 = i as i128 * fft_len1 as i128 + block.offsets[0];
                            let window2 = i as i128 * fft_len2 as i128 + block.offsets[1];
                            fft1.load(
                                &mut st.samples[..input_lens[0]],
                                valid1,
                                |offset, samples| {
                                    decode_shifted_frame_from_chunk(
                                        raw1,
                                        chunk_abs_start1,
                                        window1 + offset as i128,
                                        bit1,
                                        samples_per_word1,
                                        &dp1,
                                        lsb1,
                                        d.int1,
                                        samples,
                                        &mut st.decode,
                                    )
                                },
                            )
                            .map_err(|e| {
                                format!("{} decode failed at frame {}: {e}", a1_name, emitted + i)
                            })?;
                            if let Some(t) = timing_decode_start {
                                st.timing_decode_s += t.elapsed().as_secs_f64();
                            }
                            let timing_fft_start = timing_frame_sampled.then(Instant::now);
                            let s1 = fft1
                                .forward(
                                    &mut st.samples[..input_lens[0]],
                                    valid1,
                                    midpoint[0],
                                    cycles[0],
                                )
                                .map_err(|e| {
                                    format!("{a1_name} FFT failed at frame {}: {e}", emitted + i)
                                })?;
                            if let Some(t) = timing_fft_start {
                                st.timing_fft_s += t.elapsed().as_secs_f64();
                            }
                            let timing_decode_start = timing_frame_sampled.then(Instant::now);
                            fft2.load(
                                &mut st.samples[..input_lens[1]],
                                valid2,
                                |offset, samples| {
                                    decode_shifted_frame_from_chunk(
                                        raw2,
                                        chunk_abs_start2,
                                        window2 + offset as i128,
                                        bit2,
                                        samples_per_word2,
                                        &dp2,
                                        lsb2,
                                        d.int2,
                                        samples,
                                        &mut st.decode,
                                    )
                                },
                            )
                            .map_err(|e| {
                                format!("{} decode failed at frame {}: {e}", a2_name, emitted + i)
                            })?;
                            if let Some(t) = timing_decode_start {
                                st.timing_decode_s += t.elapsed().as_secs_f64();
                            }
                            let timing_fft_start = timing_frame_sampled.then(Instant::now);
                            let s2 = fft2
                                .forward(
                                    &mut st.samples[..input_lens[1]],
                                    valid2,
                                    midpoint[1],
                                    cycles[1],
                                )
                                .map_err(|e| {
                                    format!("{a2_name} FFT failed at frame {}: {e}", emitted + i)
                                })?;
                            if let Some(t) = timing_fft_start {
                                st.timing_fft_s += t.elapsed().as_secs_f64();
                            }
                            let timing_accum_start = timing_frame_sampled.then(Instant::now);
                            if fft_peak_debug && i < fft_peak_dbg_max_frames() {
                                print_fft_peak_dbg(
                                    "fft_to_grid",
                                    i,
                                    a1_name,
                                    s1,
                                    fft_len1 / 2 + 1,
                                    &grid_map1,
                                    rotation_bins1,
                                );
                                print_fft_peak_dbg(
                                    "fft_to_grid",
                                    i,
                                    a2_name,
                                    s2,
                                    fft_len2 / 2 + 1,
                                    &grid_map2,
                                    rotation_bins2,
                                );
                            }
                            let frame_phase = (write_raw || need_xcf_products || st.fold.is_some())
                                .then(|| xcf_frame_phase(d));
                            if let (Some(beam), Some(bytes), Some(quantizer), Some(plan)) =
                                (&mut st.beam, packed, &quantize_plan, &beam_plan)
                            {
                                let (mut phase, step) =
                                    frame_phase.expect("phased synthesis phase");
                                // The XCF phase multiplies X1 * conj(X2). Apply it
                                // to X1, or its conjugate to X2, on the tracked side.
                                if let Some(((src1, src2), native)) =
                                    direct_beam.filter(|_| d.ionosphere_s_hz2 == 0.0)
                                {
                                    beam.spectrum[..native].fill(Complex::default());
                                    beam.spectrum[native + overlap_len..].fill(Complex::default());
                                    let band = &mut beam.spectrum[native..native + overlap_len];
                                    let a = s1.bins(src1, overlap_len);
                                    let b = s2.bins(src2, overlap_len);
                                    if residual_on_ant2 {
                                        sum_direct_voltages(
                                            band,
                                            a,
                                            b,
                                            weight1,
                                            weight2,
                                            phase.conj(),
                                            step.conj(),
                                        );
                                    } else {
                                        sum_direct_voltages(
                                            band, b, a, weight2, weight1, phase, step,
                                        );
                                    }
                                    if phased_diagnostics {
                                        for (power, z) in
                                            st.acc_ph[output_start..].iter_mut().zip(band)
                                        {
                                            *power += z.norm_sqr() as f64;
                                        }
                                    }
                                } else {
                                    beam.spectrum.fill(Complex::default());
                                    for k in 0..overlap_len {
                                        let bin = output_start + k;
                                        let z1 = mapped_fft_bin(s1, &grid_map1, ba.a1s + k);
                                        let z2 = mapped_fft_bin(s2, &grid_map2, ba.a2s + k);
                                        let correction =
                                            phase_to_f32(phase * ionosphere_bin_phase(d, bin));
                                        let sum = if residual_on_ant2 {
                                            z1 * weight1 + z2 * (weight2 * correction.conj())
                                        } else {
                                            z1 * (weight1 * correction) + z2 * weight2
                                        };
                                        if phased_diagnostics {
                                            st.acc_ph[bin] += sum.norm_sqr() as f64;
                                        }
                                        // Diagnostics stay on the XML grid. The real output
                                        // can encode only the native station's measured bins.
                                        let native = bin as isize - native_rotation_bins;
                                        if (0..half as isize).contains(&native) {
                                            beam.spectrum[native as usize] = sum;
                                        }
                                        phase *= step;
                                    }
                                }
                                beam.pack(
                                    plan,
                                    &mut st.samples[..fft_len],
                                    &native_mixer,
                                    lo_phase[format_station],
                                    output_lsb_restore,
                                    quantizer,
                                    bytes,
                                )?;
                                if !need_xcf_products {
                                    if let Some(t) = timing_accum_start {
                                        st.timing_accum_s += t.elapsed().as_secs_f64();
                                        st.timing_samples += 1;
                                    }
                                    continue;
                                }
                            }
                            if let (Some(rt), Some(fold)) =
                                (pulsar_runtime.as_ref(), st.fold.as_mut())
                            {
                                let arrival_s = total_skip_sec + frame_midpoint_s;
                                let common_bin = rt.common_phase_bin(arrival_s);
                                let (mut phase, step) =
                                    frame_phase.expect("folded correlation phase");
                                for k in 0..overlap_len {
                                    let bin = output_start + k;
                                    let z1 = mapped_fft_bin(s1, &grid_map1, ba.a1s + k);
                                    let z2 = mapped_fft_bin(s2, &grid_map2, ba.a2s + k);
                                    let v = z1
                                        * z2.conj()
                                        * grid_phase
                                        * phase_to_f32(phase * ionosphere_bin_phase(d, bin));
                                    fold.add_values(
                                        common_bin.unwrap_or_else(|| rt.phase_bin(arrival_s, bin)),
                                        bin,
                                        [z1, z2],
                                        v,
                                        valid as u64,
                                    );
                                    phase *= step;
                                }
                                if let Some(t) = timing_accum_start {
                                    st.timing_accum_s += t.elapsed().as_secs_f64();
                                    st.timing_samples += 1;
                                }
                                continue;
                            }

                            // Fast path: do not materialize XML-grid spectra for normal
                            // correlation.  Read the mapped FFT bin once and update ACF/XCF in
                            // the same pass to reduce memory traffic and extra 1024-bin loops.
                            let direct_accumulated =
                                if need_xcf_products && !args.debug && d.ionosphere_s_hz2 == 0.0 {
                                    if let (Some(src1), Some(src2)) = (direct_src1, direct_src2) {
                                        let (phase0, phase_step) =
                                            frame_phase.expect("correlation phase");
                                        let range = output_start..output_start + overlap_len;
                                        if need_acf_products {
                                            accumulate_direct_acf_xcf(
                                                s1.bins(src1, overlap_len),
                                                s2.bins(src2, overlap_len),
                                                &mut st.acc_11[range.clone()],
                                                &mut st.acc_12[range.clone()],
                                                &mut st.acc_22[range],
                                                grid_phase,
                                                phase0,
                                                phase_step,
                                            );
                                        } else {
                                            accumulate_direct_xcf(
                                                s1.bins(src1, overlap_len),
                                                s2.bins(src2, overlap_len),
                                                &mut st.acc_12[range],
                                                grid_phase,
                                                phase0,
                                                phase_step,
                                            );
                                        }
                                        true
                                    } else {
                                        false
                                    }
                                } else {
                                    false
                                };
                            if !direct_accumulated {
                                let mut phase_corr = frame_phase.filter(|_| need_xcf_products);
                                for k in 0..overlap_len {
                                    let i1 = ba.a1s + k;
                                    let i2 = ba.a2s + k;
                                    let output_bin = output_start + k;
                                    let z1 = mapped_fft_bin(s1, &grid_map1, i1);
                                    let z2 = mapped_fft_bin(s2, &grid_map2, i2);
                                    if need_acf_products {
                                        st.acc_11[output_bin] += z1.norm_sqr() as f64;
                                        st.acc_22[output_bin] += z2.norm_sqr() as f64;
                                    }
                                    if let Some((ref mut pc, step)) = phase_corr {
                                        let raw_xcf = z1 * z2.conj();
                                        let applied_phase =
                                            phase_to_f32(*pc * ionosphere_bin_phase(d, output_bin));
                                        let v = raw_xcf * grid_phase * applied_phase;
                                        if args.debug {
                                            maybe_dump_xcf_debug(
                                                args.debug,
                                                emitted + i,
                                                i,
                                                si,
                                                out_grid,
                                                output_bin,
                                                raw_xcf,
                                                grid_phase,
                                                applied_phase,
                                                v,
                                                d,
                                                fs,
                                            );
                                        }
                                        st.acc_12[output_bin] +=
                                            Complex::new(v.re as f64, v.im as f64);
                                        *pc *= step;
                                    }
                                }
                            }
                            if need_acf_products && !args.spectral_line {
                                let (spectrum, map, accumulator) = match out_grid {
                                    OutputGrid::Ant1 => (s1, &grid_map1, &mut st.acc_11),
                                    OutputGrid::Ant2 => (s2, &grid_map2, &mut st.acc_22),
                                };
                                for k in 0..output_start {
                                    let z = mapped_fft_bin(spectrum, map, k);
                                    accumulator[k] += z.norm_sqr() as f64;
                                }
                                for k in output_start + overlap_len..half {
                                    let z = mapped_fft_bin(spectrum, map, k);
                                    accumulator[k] += z.norm_sqr() as f64;
                                }
                            }
                            if let Some(t) = timing_accum_start {
                                st.timing_accum_s += t.elapsed().as_secs_f64();
                                st.timing_samples += 1;
                            }
                        }
                        Ok::<_, DynError>(st)
                    })
                    .try_reduce_with(|a, b| {
                        for (x, y) in a.acc_ph.iter_mut().zip(&b.acc_ph) {
                            *x += y;
                        }
                        for (x, y) in a.acc_11.iter_mut().zip(&b.acc_11) {
                            *x += y;
                        }
                        for (x, y) in a.acc_12.iter_mut().zip(&b.acc_12) {
                            *x += y;
                        }
                        for (x, y) in a.acc_22.iter_mut().zip(&b.acc_22) {
                            *x += y;
                        }
                        if let (Some(a_fold), Some(b_fold)) = (a.fold.as_mut(), b.fold.as_ref()) {
                            a_fold.merge(b_fold);
                        }
                        a.timing_decode_s += b.timing_decode_s;
                        a.timing_fft_s += b.timing_fft_s;
                        a.timing_accum_s += b.timing_accum_s;
                        a.timing_samples += b.timing_samples;
                        Ok(a)
                    })
                    .expect("nonempty correlation block")?;

                timing_sample_decode_s += out.timing_decode_s;
                timing_sample_fft_s += out.timing_fft_s;
                timing_sample_accum_s += out.timing_accum_s;
                timing_sample_frames += out.timing_samples;

                if acf_peak_debug {
                    print_acf_peak_dbg(si, a1_name, &out.acc_11, rotation_bins1);
                    print_acf_peak_dbg(si, a2_name, &out.acc_22, rotation_bins2);
                }

                // Reuse the sector buffers and add subsequent chunks directly
                // from the reduced worker, before the worker buffers are reset.
                let first = block.frame == 0;
                accumulate_chunk(&mut batch_ph, &out.acc_ph, first);
                accumulate_chunk(&mut batch_11, &out.acc_11, first);
                accumulate_chunk(&mut batch_12, &out.acc_12, first);
                accumulate_chunk(&mut batch_22, &out.acc_22, first);
                if first {
                    std::mem::swap(&mut batch_fold, &mut out.fold);
                } else if let (Some(acc), Some(values)) = (batch_fold.as_mut(), out.fold.as_ref()) {
                    acc.merge(values);
                }
            }
            let block_compute_s = timing_compute_start.elapsed().as_secs_f64();
            timing_compute_s += block_compute_s;
            let serial_input = block.read_s + block.delay_s + block.histogram_s;
            if input_balance.observe(cpu_threads, serial_input, block_compute_s, block_wait_s) {
                reader_pipeline.share_preparation(input_balance.shared);
                println!(
                    "[info] Input preparation: {} at frame {} (FFT worker limit={})",
                    if input_balance.shared {
                        "overlap RAW reads"
                    } else {
                        "inline on reader"
                    },
                    emitted + nf,
                    cpu_threads - usize::from(input_balance.shared),
                );
            }
            if let Some(balance) = &mut cpu_balance {
                if let Some((old, new)) = balance.observe(
                    serial_input - block.overlap_s,
                    block_compute_s,
                    block_wait_s,
                ) {
                    println!(
                        "[info] CPU auto: compute-jobs {} -> {} at frame {} (limit={})",
                        old,
                        new,
                        emitted + nf,
                        worker_count
                    );
                }
            }
            let timing_output_start = Instant::now();
            if let Some(writer) = wr.as_mut() {
                let _io_affinity = affinity::IoAffinityGuard::enter(reader_core)?;
                writer.write_all(&raw_encoded)?;
            }
            reader_pipeline.recycle(block);
            emitted += nf;
            if !last_chunk {
                timing_output_s += timing_output_start.elapsed().as_secs_f64();
                continue;
            }
            // Migrate only when an integration is written, not for every input chunk.
            let _io_affinity = affinity::IoAffinityGuard::enter(reader_core)?;
            let sector_start_offset_s = integration.start_sample as f64 / fs;
            let cor_start_s = sector_epoch_fraction + total_skip_sec + sector_start_offset_s;
            let sector_integ_s = integration.samples as f64 / fs;
            let observed_s = (integration.start_sample + integration.samples) as f64 / fs;
            if is_phased_mode {
                print!(
                    "\r[info] Synthesised observation time {:.3}/{:.3} s, sectors {}/{} ({:.2}%)",
                    observed_s,
                    processed_sec,
                    si + 1,
                    sec_counts.len(),
                    (observed_s / processed_sec) * 100.0
                );
            } else if concise_console {
                runtime_log::progress(
                    format_args!(
                        "[progress] {} {}-{} {:.3}/{:.3}s ({:.1}%) sectors={}/{}",
                        source_name,
                        a1_name,
                        a2_name,
                        observed_s,
                        processed_sec,
                        (observed_s / processed_sec) * 100.0,
                        si + 1,
                        sec_counts.len()
                    ),
                    si + 1 == sec_counts.len(),
                );
            } else {
                print!(
                    "\r[info] Processed observation time {:.3}/{:.3} s, sectors {}/{} ({:.2}%)",
                    observed_s,
                    processed_sec,
                    si + 1,
                    sec_counts.len(),
                    (observed_s / processed_sec) * 100.0
                );
            }
            std::io::stdout().flush()?;
            if let Some(acc_ph) = acc_ph_total.as_mut() {
                for k in 0..acc_ph.len() {
                    acc_ph[k] += batch_ph[k];
                }
            }
            for k in 0..acc_11_total.len() {
                acc_11_total[k] += batch_11[k];
                acc_22_total[k] += batch_22[k];
            }
            // The noise power in a zero-padded partial FFT scales with the
            // number of contributing samples, as does its exposure.
            let frames_equivalent = integration.samples as f64 / fft_len as f64;
            let norm_base = frames_equivalent * (fft_len as f64).powi(2);
            let norm_base1 = frames_equivalent * (fft_len1 as f64).powi(2);
            let norm_base2 = frames_equivalent * (fft_len2 as f64).powi(2);
            let norm_cross = frames_equivalent * fft_cross_norm;
            let inv_11 = 1.0 / (COR_ONE_SIDED_POWER_FACTOR * level_power1 * norm_base1);
            let inv_22 = 1.0 / (COR_ONE_SIDED_POWER_FACTOR * level_power2 * norm_base2);
            let inv_12 = 1.0
                / (COR_ONE_SIDED_POWER_FACTOR * (level_power1 * level_power2).sqrt() * norm_cross);
            let phased_power_ref = (w1 * w1 * level_power1 + w2 * w2 * level_power2).max(1e-12);
            let inv_ph = 1.0 / (COR_ONE_SIDED_POWER_FACTOR * phased_power_ref * norm_base);
            if let (Some(interval_s), Some(acc)) = (fringe_interval_s, ql_fringe_acc.as_mut()) {
                if ql_fringe_samples == 0 {
                    ql_fringe_start_offset_s = sector_start_offset_s;
                }
                for k in 0..cor_bins_total {
                    acc[k] += batch_12[k];
                }
                ql_fringe_samples += integration.samples;
                let ql_integ_s = ql_fringe_samples as f64 / fs;
                let is_last_sector = si + 1 == sec_counts.len();
                if ql_integ_s + 0.5 * frame_sec >= interval_s || is_last_sector {
                    let ql_norm = 1.0
                        / (COR_ONE_SIDED_POWER_FACTOR
                            * (level_power1 * level_power2).sqrt()
                            * fft_cross_norm
                            * (ql_fringe_samples as f64 / fft_len as f64));
                    let ql_spec: Vec<Complex<f64>> = acc
                        .iter()
                        .map(|v| Complex::new(v.re * ql_norm, v.im * ql_norm))
                        .collect();
                    let ql_label = format!("{}_ql{:04}", cor_label, ql_fringe_index);
                    fringe::write_ql_fringe_products(
                        ql_fringe_dir.as_ref().expect("fringe output directory"),
                        &c_tag,
                        &ql_label,
                        ql_fringe_start_offset_s,
                        ql_integ_s,
                        &ql_spec,
                        output_obs_mhz,
                        df_hz,
                    )?;
                    acc.fill(Complex::new(0.0_f64, 0.0_f64));
                    ql_fringe_samples = 0;
                    ql_fringe_index += 1;
                }
            }
            if let Some(fold) = batch_fold.as_ref() {
                let norm_11_per_sample = fft_len as f64
                    / (COR_ONE_SIDED_POWER_FACTOR * level_power1 * (fft_len1 as f64).powi(2));
                let norm_22_per_sample = fft_len as f64
                    / (COR_ONE_SIDED_POWER_FACTOR * level_power2 * (fft_len2 as f64).powi(2));
                let norm_12_per_sample = fft_len as f64
                    / (COR_ONE_SIDED_POWER_FACTOR
                        * (level_power1 * level_power2).sqrt()
                        * fft_cross_norm);
                for pbin in 0..pulsar_bin_count {
                    for ch in 0..inband {
                        let start = ch * inband_bins;
                        let end = start + inband_bins;
                        let count_max = fold.max_samples(pbin, start, end);
                        if count_max == 0 {
                            continue;
                        }
                        let effective_s = count_max as f64 / fs;
                        let idx = pbin * inband + ch;
                        if let Some(w) = cw_11.get_mut(idx) {
                            fold.normalized_auto(
                                0,
                                pbin,
                                start,
                                norm_11_per_sample,
                                &mut cor_write_buf,
                            );
                            w.write_sector_at(
                                sector_epoch_s,
                                cor_start_s,
                                sector_integ_s,
                                effective_s,
                                &cor_write_buf,
                            )?;
                        }
                        if let Some(w) = cw_12.get_mut(idx) {
                            fold.normalized_cross(
                                pbin,
                                start,
                                norm_12_per_sample,
                                &mut cor_write_buf,
                            );
                            w.write_sector_at(
                                sector_epoch_s,
                                cor_start_s,
                                sector_integ_s,
                                effective_s,
                                &cor_write_buf,
                            )?;
                        }
                        if let Some(w) = cw_22.get_mut(idx) {
                            fold.normalized_auto(
                                1,
                                pbin,
                                start,
                                norm_22_per_sample,
                                &mut cor_write_buf,
                            );
                            w.write_sector_at(
                                sector_epoch_s,
                                cor_start_s,
                                sector_integ_s,
                                effective_s,
                                &cor_write_buf,
                            )?;
                        }
                    }
                }
            } else {
                for (ch, w) in cw_ph.iter_mut().enumerate() {
                    let start = ch * inband_bins;
                    let end = start + inband_bins;
                    for (out, &v) in cor_write_buf.iter_mut().zip(&batch_ph[start..end]) {
                        *out = Complex::new((v * inv_ph) as f32, 0.0);
                    }
                    w.write_sector_at(
                        sector_epoch_s,
                        cor_start_s,
                        sector_integ_s,
                        sector_integ_s,
                        &cor_write_buf,
                    )?;
                }
                for (ch, w) in cw_11.iter_mut().enumerate() {
                    let start = ch * inband_bins;
                    let end = start + inband_bins;
                    for (out, &v) in cor_write_buf.iter_mut().zip(&batch_11[start..end]) {
                        *out = Complex::new((v * inv_11) as f32, 0.0);
                    }
                    w.write_sector_at(
                        sector_epoch_s,
                        cor_start_s,
                        sector_integ_s,
                        sector_integ_s,
                        &cor_write_buf,
                    )?;
                }
                for (ch, w) in cw_12.iter_mut().enumerate() {
                    let start = ch * inband_bins;
                    let end = start + inband_bins;
                    for (out, v) in cor_write_buf.iter_mut().zip(&batch_12[start..end]) {
                        *out = Complex::new((v.re * inv_12) as f32, (v.im * inv_12) as f32);
                    }
                    w.write_sector_at(
                        sector_epoch_s,
                        cor_start_s,
                        sector_integ_s,
                        sector_integ_s,
                        &cor_write_buf,
                    )?;
                }
                for (ch, w) in cw_22.iter_mut().enumerate() {
                    let start = ch * inband_bins;
                    let end = start + inband_bins;
                    for (out, &v) in cor_write_buf.iter_mut().zip(&batch_22[start..end]) {
                        *out = Complex::new((v * inv_22) as f32, 0.0);
                    }
                    w.write_sector_at(
                        sector_epoch_s,
                        cor_start_s,
                        sector_integ_s,
                        sector_integ_s,
                        &cor_write_buf,
                    )?;
                }
            }
            timing_output_s += timing_output_start.elapsed().as_secs_f64();
        }
        let reader_queue_wait_s = reader_pipeline.finish()?;
        if !args.compact_logs {
            println!();
            let elapsed = synth_stats_start.elapsed().as_secs_f64().max(1e-9);
            let avg_mib_s = (synth_read_bytes_total as f64 / (1024.0 * 1024.0)) / elapsed;
            let produced = synth_produced_chunks.load(Ordering::Relaxed);
            let consumed = synth_consumed_chunks;
            let queue_fill = produced.saturating_sub(consumed);
            println!(
                "[info] Synth I/O reader summary: avg={:.1} MiB/s total={:.1} MiB queue_end={}/{} hwm={}/{}",
                avg_mib_s,
                synth_read_bytes_total as f64 / (1024.0 * 1024.0),
                queue_fill,
                paired_ready_capacity,
                synth_queue_hwm,
                paired_ready_capacity
            );
            println!(
                "[info] Input delay preparation: {:.3}s (overlaps compute)",
                timing_delay_s
            );
            println!(
                "[info] Input read calls: {:.3}s active, {:.1} MiB/s (includes filesystem/cache; excludes delay preparation and queue waits)",
                timing_input_read_s,
                synth_read_bytes_total as f64 / (1024.0 * 1024.0) / timing_input_read_s.max(1e-9)
            );
            if timing_histogram_s > 0.0 {
                println!(
                    "[info] Input bit histograms: {timing_histogram_s:.3}s (overlaps compute)"
                );
            }
            println!("[info] RAW read/preparation overlap: {timing_overlap_s:.3}s (included in both input timings)");
            println!(
                "[info] Pipeline waits: reader-queue-wait={reader_queue_wait_s:.3}s (reader waiting to hand off or reuse a buffer), recv-wait={timing_recv_wait_s:.3}s (compute waiting for input)"
            );
            let timed = timing_prefill_s + timing_recv_wait_s + timing_compute_s + timing_output_s;
            if args.buffer_seconds.is_some() {
                println!(
                    "[info] RAM prefill timing: {:.3}s (included in accounted and elapsed)",
                    timing_prefill_s
                );
            }
            let pct = |v: f64| {
                if timed > 0.0 {
                    100.0 * v / timed
                } else {
                    0.0
                }
            };
            println!(
                "[info] Synth timing summary: delay={:.3}s ({:.1}%) recv-wait={:.3}s ({:.1}%) compute={:.3}s ({:.1}%) output={:.3}s ({:.1}%) accounted={:.3}s elapsed={:.3}s",
                0.0,
                0.0,
                timing_recv_wait_s,
                pct(timing_recv_wait_s),
                timing_compute_s,
                pct(timing_compute_s),
                timing_output_s,
                pct(timing_output_s),
                timed,
                elapsed
            );
            let sample_timed = timing_sample_decode_s + timing_sample_fft_s + timing_sample_accum_s;
            if timing_sample_frames > 0 && sample_timed > 0.0 {
                let sample_pct = |v: f64| 100.0 * v / sample_timed;
                println!(
                    "[info] Compute sampled breakdown: frames={} stride={} decode={:.6}s ({:.1}%) fft={:.6}s ({:.1}%) accum={:.6}s ({:.1}%) sampled_total={:.6}s",
                    timing_sample_frames,
                    timing_sample_stride,
                    timing_sample_decode_s,
                    sample_pct(timing_sample_decode_s),
                    timing_sample_fft_s,
                    sample_pct(timing_sample_fft_s),
                    timing_sample_accum_s,
                    sample_pct(timing_sample_accum_s),
                    sample_timed
                );
            }
        }
        let finalize_started = Instant::now();
        let final_io_affinity = affinity::IoAffinityGuard::enter(reader_core)?;
        if let Some(mut w) = wr.take() {
            w.flush()?;
            drop(w);
            let expected_raw_bytes = total_f
                .checked_mul(bpf_o)
                .ok_or("phased raw byte count overflow")?
                as u64;
            let actual_raw_bytes = std::fs::metadata(&raw_partial_path)?.len();
            if actual_raw_bytes != expected_raw_bytes {
                return Err(format!(
                    "phased raw size mismatch: wrote {} bytes, expected {}",
                    actual_raw_bytes, expected_raw_bytes
                )
                .into());
            }
            let meta_path = o_path.with_extension("raw.meta");
            let meta_partial = o_path.with_extension("raw.meta.part");
            let mut meta = BufWriter::new(File::create(&meta_partial)?);
            writeln!(meta, "format=yi-phasedarray-raw-v1")?;
            writeln!(meta, "voltage_model={PHASED_VOLTAGE_MODEL}")?;
            writeln!(meta, "software_version={}", env!("CARGO_PKG_VERSION"))?;
            writeln!(meta, "virtual_station={}", phased_name)?;
            writeln!(meta, "raw_file={}", o_path.display())?;
            writeln!(meta, "epoch_utc={}", ep_i)?;
            writeln!(meta, "first_sample={}", [origin1, origin2][reference])?;
            writeln!(meta, "output_tag={}", c_tag)?;
            writeln!(meta, "source={}", source_name)?;
            if let Some(schedule) = &args.schedule {
                writeln!(meta, "schedule={}", schedule.display())?;
            }
            writeln!(meta, "reference_station={}", phased_reference_name)?;
            writeln!(meta, "native_format_station={}", output_format_name)?;
            writeln!(
                meta,
                "reference_ecef_m={:.9},{:.9},{:.9}",
                phased_reference_ecef[0], phased_reference_ecef[1], phased_reference_ecef[2]
            )?;
            writeln!(meta, "sampling_hz={:.9}", fs)?;
            writeln!(meta, "observing_frequency_mhz={:.9}", obs_mhz)?;
            writeln!(meta, "rotation_hz={:.9}", output_rotation_hz)?;
            writeln!(meta, "sideband={}", output_sideband)?;
            writeln!(meta, "bit={}", bit_out)?;
            writeln!(
                meta,
                "level={}",
                levels_out
                    .iter()
                    .map(|v| v.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            )?;
            writeln!(
                meta,
                "shuffle_external={}",
                output_shuffle_ext
                    .iter()
                    .map(|v| v.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            )?;
            writeln!(meta, "fft={}", fft_len)?;
            writeln!(meta, "frames={}", total_f)?;
            writeln!(meta, "samples={}", total_f * fft_len)?;
            writeln!(meta, "duration_s={:.12}", total_f as f64 * frame_sec)?;
            writeln!(meta, "input_ant1={}", a1p.display())?;
            writeln!(meta, "input_ant2={}", a2p.display())?;
            writeln!(meta, "weight_ant1={:.17e}", w1)?;
            writeln!(meta, "weight_ant2={:.17e}", w2)?;
            writeln!(meta, "voltage_scale={:.17e}", beam_voltage_scale)?;
            writeln!(
                meta,
                "atmosphere_ionosphere={}",
                atmosphere.ionosphere.label()
            )?;
            writeln!(
                meta,
                "atmosphere_troposphere={}",
                atmosphere.troposphere.label()
            )?;
            if atmosphere.has_input() {
                writeln!(meta, "atmosphere_input={}", atmosphere.input_label)?;
                writeln!(
                    meta,
                    "ionosphere_reference_hz={:.17e}",
                    ionosphere_reference_hz
                )?;
            }
            if let Some(path) = args.gain_uncalibrated_schedule.as_ref() {
                writeln!(meta, "gain_uncalibrated_schedule={}", path.display())?;
                let comparison_dir = args
                    .gain_correlation_directory
                    .clone()
                    .unwrap_or_else(|| o_dir.join("gain_correlation"));
                writeln!(
                    meta,
                    "gain_correlation_directory={}",
                    comparison_dir.display()
                )?;
            }
            meta.flush()?;
            drop(meta);
            std::fs::rename(&raw_partial_path, &o_path)?;
            std::fs::rename(&meta_partial, &meta_path)?;
            println!(
                "[info] Completed phased raw: {} ({} bytes), metadata: {}",
                o_path.display(),
                actual_raw_bytes,
                meta_path.display()
            );
        }
        for w in cw_ph {
            w.finalize()?;
        }
        for w in cw_11 {
            w.finalize()?;
        }
        for w in cw_12 {
            w.finalize()?;
        }
        for w in cw_22 {
            w.finalize()?;
        }
        if let Some(mut dw) = dbg_writer {
            dw.flush()?;
        }

        drop(final_io_affinity);
        if !args.compact_logs {
            println!(
                "[info] Output finalization: {:.3}s (after pipeline timing, before plots)",
                finalize_started.elapsed().as_secs_f64()
            );
        }
        if phased_diagnostics {
            println!("[info] Generating phased-array plots...");
            let power_norm = (emitted as f64 * fft_len as f64).max(1.0);
            let acc_ph = acc_ph_total
                .as_mut()
                .ok_or("internal error: phased accumulator not available")?;
            let phased_auto_mag = finalize_auto_spectrum(acc_ph, power_norm)?;
            let a11_auto_mag = finalize_auto_spectrum(&mut acc_11_total, power_norm)?;
            let a22_auto_mag = finalize_auto_spectrum(&mut acc_22_total, power_norm)?;
            // Plotting convention: use [0 .. fft/2-1] for even fft (exclude Nyquist bin).
            let spec_bins = if fft_len % 2 == 0 {
                fft_len / 2
            } else {
                phased_auto_mag.len()
            };
            let phased_plot = &phased_auto_mag[..spec_bins];
            let a11_plot = &a11_auto_mag[..spec_bins];
            let a22_plot = &a22_auto_mag[..spec_bins];

            let df = df_hz / 1e6;
            let freqs_obs_mhz: Vec<f64> =
                (0..spec_bins).map(|i| obs_mhz + (i as f64 * df)).collect();

            plot_series_f64_x(
                &freqs_obs_mhz,
                phased_plot,
                "Phased Auto-Spectrum (ObsRef)",
                &o_dir
                    .join(format!(
                        "{}_{}_phased_auto_spectrum.png",
                        phased_name, c_tag
                    ))
                    .to_string_lossy(),
                "Frequency (MHz)",
                "Power",
                None,
                "Auto-Spectrum",
            )?;

            let amp_ph: Vec<f64> = phased_plot.iter().map(|&v| v.sqrt()).collect();
            let amp_11: Vec<f64> = a11_plot.iter().map(|&v| v.sqrt()).collect();
            let amp_22: Vec<f64> = a22_plot.iter().map(|&v| v.sqrt()).collect();
            let l1 = format!("{a1_name} (Ref)");
            let l2 = format!("{a2_name} (Target)");
            plot_multi_series_f64_x(
                &freqs_obs_mhz,
                &[
                    (&amp_ph, &BLUE, &format!("{} (Phased)", phased_name)),
                    (&amp_11, &GREEN, &l1),
                    (&amp_22, &RED, &l2),
                ],
                "Phased Spectrum Amplitude (ObsRef)",
                &o_dir
                    .join(format!(
                        "{}_{}_phased_spectrum_amplitude.png",
                        phased_name, c_tag
                    ))
                    .to_string_lossy(),
                "Frequency (MHz)",
                "Amplitude",
                None,
            )?;

            let mut full_spec = vec![Complex::new(0.0_f32, 0.0_f32); fft_len];
            for (i, &v) in phased_plot.iter().enumerate() {
                let vf = v as f32;
                full_spec[i] = Complex::new(vf, 0.0_f32);
                if i > 0 && i < fft_len / 2 {
                    full_spec[fft_len - i] = Complex::new(vf, 0.0_f32);
                }
            }
            fft_planner
                .plan_fft_inverse(fft_len)
                .process(&mut full_spec);
            let scale = 1.0_f32 / fft_len as f32;
            for value in &mut full_spec {
                *value *= scale;
            }
            let acf_mag: Vec<f64> = full_spec.iter().map(|c| c.re as f64).collect();
            let acf_shifted: Vec<f64> = acf_mag
                .iter()
                .cycle()
                .skip(fft_len / 2)
                .take(fft_len)
                .copied()
                .collect();
            let lags: Vec<i32> = (-(fft_len as i32 / 2)..(fft_len as i32 / 2)).collect();
            plot_series_with_x(
                &lags,
                &[(&acf_shifted, &BLUE)],
                "Phased Autocorrelation",
                &o_dir
                    .join(format!(
                        "{}_{}_phased_autocorrelation.png",
                        phased_name, c_tag
                    ))
                    .to_string_lossy(),
                "Lag (samples)",
                "ACF",
                None,
                None,
            )?;
        }
        if concise_console {
            runtime_log::scan_done(format_args!(
                "[done] source={} baseline={}-{} length={:.6}s elapsed={:.3}s compute={timing_compute_s:.3}s recv-wait={timing_recv_wait_s:.3}s",
                source_name,
                a1_name,
                a2_name,
                processed_sec,
                run_started.elapsed().as_secs_f64()
            ));
        }
    } else if concise_console {
        runtime_log::scan_done(format_args!(
            "[skip] source={source_name} baseline={a1_name}-{a2_name} tag={c_tag} no complete FFT frames (skip={total_skip_sec:.6}s, available={nominal_available_sec:.6}s, input bytes={}/{})",
            f1_m.len(), f2_m.len()
        ));
    }
    Ok(())
}
