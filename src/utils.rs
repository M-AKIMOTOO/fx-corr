use std::sync::Arc;

use realfft::{ComplexToReal, RealToComplex};
use rustfft::{num_complex::Complex, Fft};
use std::error::Error;

use crate::band_fft::{BandFft, BandFftPlan, FftSpectrum};

pub type DynError = Box<dyn Error + Send + Sync>;

pub enum VoltageFftPlan {
    Real(Arc<dyn RealToComplex<f32>>),
    Complex(Arc<dyn Fft<f32>>),
    Band(Arc<BandFftPlan>),
}

impl VoltageFftPlan {
    pub fn input_buffer_len(&self) -> usize {
        match self {
            Self::Real(plan) => plan.len(),
            Self::Complex(plan) => plan.len(),
            Self::Band(_) => 0,
        }
    }
}

pub enum VoltageFft {
    Real {
        plan: Arc<dyn RealToComplex<f32>>,
        spectrum: Vec<Complex<f32>>,
        scratch: Vec<Complex<f32>>,
    },
    Complex(FringeFft),
    Band(BandFft),
}

impl VoltageFft {
    pub fn new(plan: &VoltageFftPlan) -> Self {
        match plan {
            VoltageFftPlan::Real(plan) => Self::Real {
                plan: Arc::clone(plan),
                spectrum: plan.make_output_vec(),
                scratch: plan.make_scratch_vec(),
            },
            VoltageFftPlan::Complex(plan) => Self::Complex(FringeFft::new(Arc::clone(plan))),
            VoltageFftPlan::Band(plan) => Self::Band(BandFft::new(Arc::clone(plan))),
        }
    }

    pub fn load(
        &mut self,
        input: &mut [f32],
        valid: usize,
        mut decode: impl FnMut(usize, &mut [f32]) -> Result<(), DynError>,
    ) -> Result<(), DynError> {
        match self {
            Self::Band(fft) => fft.load(valid, decode),
            _ => decode(0, &mut input[..valid]),
        }
    }

    pub fn forward(
        &mut self,
        input: &mut [f32],
        valid: usize,
        midpoint: Complex<f32>,
        cycles_per_sample: f64,
    ) -> Result<FftSpectrum<'_>, DynError> {
        match self {
            Self::Real {
                plan,
                spectrum,
                scratch,
            } => {
                input[valid..].fill(0.0);
                plan.process_with_scratch(input, spectrum, scratch)?;
                Ok(FftSpectrum::full(spectrum))
            }
            Self::Complex(fft) => Ok(FftSpectrum::full(fft.forward(
                &input[..valid],
                midpoint,
                cycles_per_sample,
            ))),
            Self::Band(fft) => Ok(fft.forward_loaded(valid, midpoint, cycles_per_sample)),
        }
    }
}

pub enum BeamInversePlan {
    Real(Arc<dyn ComplexToReal<f32>>),
    Complex(Arc<dyn Fft<f32>>),
}

/// Reconstruct a real recording on the selected station's native LO grid.
/// A fractional-bin LO offset requires retaining both quadratures until the
/// final oscillator has been applied to the analytic voltage.
pub struct BeamInverse {
    pub spectrum: Vec<Complex<f32>>,
    scratch: Vec<Complex<f32>>,
}

impl BeamInverse {
    pub fn new(plan: &BeamInversePlan) -> Self {
        let (spectrum, scratch) = match plan {
            BeamInversePlan::Real(plan) => (plan.make_input_vec(), plan.make_scratch_vec()),
            BeamInversePlan::Complex(plan) => (
                vec![Complex::default(); plan.len()],
                vec![Complex::default(); plan.get_inplace_scratch_len()],
            ),
        };
        Self { spectrum, scratch }
    }

    pub fn pack(
        &mut self,
        plan: &BeamInversePlan,
        samples: &mut [f32],
        native_mixer: &[Complex<f32>],
        midpoint: Complex<f32>,
        lsb: bool,
        quantizer: &QuantizePlan,
        bytes: &mut [u8],
    ) -> Result<(), DynError> {
        match plan {
            BeamInversePlan::Real(plan) => {
                let len = plan.len();
                self.spectrum[0].im = 0.0;
                if len % 2 == 0 {
                    self.spectrum[len / 2].im = 0.0;
                }
                plan.process_with_scratch(&mut self.spectrum, samples, &mut self.scratch)?;
                let scale = 1.0_f32 / len as f32;
                for sample in samples.iter_mut() {
                    *sample *= scale;
                }
            }
            BeamInversePlan::Complex(plan) => {
                plan.process_with_scratch(&mut self.spectrum, &mut self.scratch);
                for ((sample, voltage), &osc) in
                    samples.iter_mut().zip(&self.spectrum).zip(native_mixer)
                {
                    *sample = (*voltage * (midpoint.conj() * osc)).re;
                }
            }
        }
        if lsb {
            for sample in samples.iter_mut().skip(1).step_by(2) {
                *sample = -*sample;
            }
        }
        quantizer.quantise_into(samples, bytes)
    }
}

/// Multiplication by a complex fringe rotates real voltages off the real
/// axis. A complex forward FFT preserves both quadratures of that voltage.
pub struct FringeFft {
    plan: Arc<dyn Fft<f32>>,
    voltage: Vec<Complex<f32>>,
    spectrum: Option<Vec<Complex<f32>>>,
    scratch: Vec<Complex<f32>>,
}

pub(crate) const FRINGE_LANES: usize = 4;

pub(crate) fn fringe_ramp_lanes(
    midpoint: Complex<f64>,
    angle: f64,
    center: f64,
) -> ([Complex<f64>; FRINGE_LANES], Complex<f64>) {
    // Independent phase values avoid one recurrence across adjacent samples.
    let phases = std::array::from_fn(|lane| {
        midpoint * Complex::from_polar(1.0, (lane as f64 - center) * angle)
    });
    let step = Complex::from_polar(1.0, FRINGE_LANES as f64 * angle);
    (phases, step)
}

impl FringeFft {
    pub fn new(plan: Arc<dyn Fft<f32>>) -> Self {
        let len = plan.len();
        let inplace_scratch = plan.get_inplace_scratch_len();
        let outofplace_scratch = plan.get_outofplace_scratch_len();
        // Keep the result in its own buffer when the usual in-place
        // transform would already reserve at least a full buffer of scratch.
        let separate_output = len <= inplace_scratch.saturating_sub(outofplace_scratch);
        Self {
            voltage: vec![Complex::default(); len],
            spectrum: separate_output.then(|| vec![Complex::default(); len]),
            scratch: vec![
                Complex::default();
                if separate_output {
                    outofplace_scratch
                } else {
                    inplace_scratch
                }
            ],
            plan,
        }
    }

    pub fn forward(
        &mut self,
        samples: &[f32],
        midpoint: Complex<f32>,
        cycles_per_sample: f64,
    ) -> &[Complex<f32>] {
        let (voltage, padding) = self.voltage.split_at_mut(samples.len());
        padding.fill(Complex::default());
        if cycles_per_sample == 0.0 {
            for (z, &sample) in voltage.iter_mut().zip(samples) {
                *z = midpoint * sample;
            }
        } else {
            let angle = std::f64::consts::TAU * cycles_per_sample;
            let center = 0.5 * samples.len() as f64;
            let midpoint = Complex::new(midpoint.re as f64, midpoint.im as f64);
            let (mut phases, step) = fringe_ramp_lanes(midpoint, angle, center);
            let mut output = voltage.chunks_exact_mut(FRINGE_LANES);
            let mut input = samples.chunks_exact(FRINGE_LANES);
            for (output, input) in output.by_ref().zip(input.by_ref()) {
                for ((z, &sample), phase) in output.iter_mut().zip(input).zip(&mut phases) {
                    *z = Complex::new(phase.re as f32 * sample, phase.im as f32 * sample);
                    *phase *= step;
                }
            }
            for ((z, &sample), phase) in output
                .into_remainder()
                .iter_mut()
                .zip(input.remainder())
                .zip(phases)
            {
                *z = Complex::new(phase.re as f32 * sample, phase.im as f32 * sample);
            }
        }
        if let Some(spectrum) = self.spectrum.as_mut() {
            self.plan.process_outofplace_with_scratch(
                &mut self.voltage,
                spectrum,
                &mut self.scratch,
            );
            spectrum
        } else {
            self.plan
                .process_with_scratch(&mut self.voltage, &mut self.scratch);
            &self.voltage
        }
    }
}

pub struct DecodePlan {
    bits: usize,
    shuffle_kind: ShuffleKind,
    input_shifts: [u32; 32],
    fast_kind: DecodeFastKind,
    levels_f32: Vec<f32>,
    packed2_bytes: Option<Box<Packed2Bytes>>,
}
// Common recorder layouts permute bytes and use the same bit permutation in
// each byte. Three 4 KiB tables cover USB and both absolute LSB parities.
struct Packed2Bytes {
    source_bytes: [usize; 4],
    tables: [[[f32; 4]; 256]; 3],
    histogram: [u64; 256],
    swapped_pairs: Option<bool>,
}

impl Packed2Bytes {
    fn new(shifts: &[u32; 32], levels: &[f32]) -> Option<Box<Self>> {
        let source_bytes = std::array::from_fn(|i| shifts[8 * i] as usize / 8);
        for byte in 0..4 {
            for bit in 0..8 {
                if shifts[8 * byte + bit] as usize / 8 != source_bytes[byte]
                    || shifts[8 * byte + bit] % 8 != shifts[bit] % 8
                {
                    return None;
                }
            }
        }
        // A permutation of intact sample pairs preserves their histogram.
        // Reversing every pair merely exchanges the counts for 01 and 10.
        let swapped = shifts[0] & 1;
        let intact = shifts
            .chunks_exact(2)
            .all(|p| p[0] & 1 == swapped && p[1] == (p[0] ^ 1))
            && shifts.iter().fold(0u32, |mask, &bit| mask | (1 << bit)) == u32::MAX;
        let mut plan = Box::new(Self {
            source_bytes,
            tables: [[[0.0; 4]; 256]; 3],
            histogram: [0; 256],
            swapped_pairs: intact.then_some(swapped != 0),
        });
        for byte in 0..256 {
            for sample in 0..4 {
                let code = ((byte >> (shifts[2 * sample] % 8)) & 1)
                    | (((byte >> (shifts[2 * sample + 1] % 8)) & 1) << 1);
                let value = levels[code];
                plan.tables[0][byte][sample] = value;
                plan.tables[1][byte][sample] = if sample % 2 == 1 { -value } else { value };
                plan.tables[2][byte][sample] = if sample % 2 == 0 { -value } else { value };
                plan.histogram[byte] += 1_u64 << (16 * code);
            }
        }
        Some(plan)
    }

    fn count_words(&self, raw: &[u8], counts: &mut [u64]) {
        let mut rest = raw;
        if let Some(swapped) = self.swapped_pairs {
            let words = raw.chunks_exact(8);
            rest = words.remainder();
            let mut low = 0u64;
            let mut high = 0u64;
            let mut both = 0u64;
            for word in words {
                let bits = u64::from_le_bytes(word.try_into().unwrap());
                let a = bits & 0x5555_5555_5555_5555;
                let b = (bits >> 1) & 0x5555_5555_5555_5555;
                low += a.count_ones() as u64;
                high += b.count_ones() as u64;
                both += (a & b).count_ones() as u64;
            }
            if swapped {
                std::mem::swap(&mut low, &mut high);
            }
            counts[0] += (raw.len() - rest.len()) as u64 * 4 - low - (high - both);
            counts[1] += low - both;
            counts[2] += high - both;
            counts[3] += both;
        }
        // Handle a trailing word and arbitrary intra-byte permutations.
        // At most four hits per byte fit in each 16-bit field.
        for batch in rest.chunks(16_383) {
            let packed = batch
                .iter()
                .map(|&b| self.histogram[b as usize])
                .sum::<u64>();
            for (code, count) in counts.iter_mut().enumerate() {
                *count += (packed >> (16 * code)) & 0xffff;
            }
        }
    }

    fn decode(
        &self,
        raw: &[u8],
        samples: usize,
        output: &mut [f32],
        lsb: bool,
        first_odd: bool,
        identity: bool,
    ) -> usize {
        let table = &self.tables[if lsb { 1 + usize::from(first_odd) } else { 0 }];
        let [b0, b1, b2, b3] = self.source_bytes;
        let words = (samples / 16).min(raw.len() / 4);
        for (src, dst) in raw[..words * 4]
            .chunks_exact(4)
            .zip(output[..words * 16].chunks_exact_mut(16))
        {
            dst[0..4].copy_from_slice(&table[src[b0] as usize]);
            dst[4..8].copy_from_slice(&table[src[b1] as usize]);
            dst[8..12].copy_from_slice(&table[src[b2] as usize]);
            dst[12..16].copy_from_slice(&table[src[b3] as usize]);
        }
        let mut written = words * 16;
        let rest = &raw[words * 4..];
        // Nonidentity shuffle must always see a complete physical 32-bit word.
        if rest.len() >= 4 || identity {
            for &source in &self.source_bytes {
                if written == samples || source >= rest.len() {
                    break;
                }
                let count = (samples - written).min(4);
                output[written..written + count]
                    .copy_from_slice(&table[rest[source] as usize][..count]);
                written += count;
            }
        }
        written
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ShuffleKind {
    Identity,
    PairSwap,
    Generic,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DecodeFastKind {
    Generic,
    Packed1,
    Packed2,
    Packed4,
    Packed8,
}

#[inline]
fn apply_shuffle_word(mut word: u32, plan: &DecodePlan) -> u32 {
    if plan.shuffle_kind == ShuffleKind::PairSwap {
        word = ((word & 0xAAAA_AAAA) >> 1) | ((word & 0x5555_5555) << 1);
    } else if plan.shuffle_kind == ShuffleKind::Generic {
        let mut shuffled = 0u32;
        for (out_bit, &in_shift) in plan.input_shifts.iter().enumerate() {
            shuffled |= ((word >> in_shift) & 1) << out_bit;
        }
        word = shuffled;
    }
    word
}

pub fn build_decode_plan(
    bits: usize,
    shuffle_in: &[usize],
    levels: &[f64],
) -> Result<DecodePlan, DynError> {
    let mut input_shifts = [0u32; 32];
    for (idx, &mapped) in shuffle_in.iter().enumerate() {
        input_shifts[idx] = mapped as u32;
    }
    let is_identity = shuffle_in.iter().enumerate().all(|(i, &v)| i == v);
    let is_pair_swap = shuffle_in.iter().enumerate().all(|(i, &v)| (i ^ 1) == v);
    let kind = if is_identity {
        ShuffleKind::Identity
    } else if is_pair_swap {
        ShuffleKind::PairSwap
    } else {
        ShuffleKind::Generic
    };
    let fast_kind = match bits {
        1 => DecodeFastKind::Packed1,
        2 => DecodeFastKind::Packed2,
        4 => DecodeFastKind::Packed4,
        8 => DecodeFastKind::Packed8,
        _ => DecodeFastKind::Generic,
    };
    let levels_f32 = levels.iter().map(|&v| v as f32).collect::<Vec<_>>();
    let packed2_bytes = if bits == 2 {
        Packed2Bytes::new(&input_shifts, &levels_f32)
    } else {
        None
    };
    Ok(DecodePlan {
        bits,
        shuffle_kind: kind,
        input_shifts,
        fast_kind,
        levels_f32,
        packed2_bytes,
    })
}

impl DecodePlan {
    pub(crate) fn histogram_bits(&self) -> usize {
        self.bits
    }

    pub(crate) fn histogram_samples(&self, bytes: usize) -> usize {
        // An incomplete shuffled word can draw bits from padding.
        let bytes = if self.shuffle_kind == ShuffleKind::Identity {
            bytes
        } else {
            bytes / 4 * 4
        };
        bytes * 8 / self.bits
    }

    pub(crate) fn count_codes(&self, raw: &[u8], start: usize, end: usize, counts: &mut [u64]) {
        if start >= end {
            return;
        }
        if let Some(table) = &self.packed2_bytes {
            let first_word = start.div_ceil(16) * 16;
            let end_word = end / 16 * 16;
            if first_word < end_word {
                self.count_code_range(raw, start, first_word, counts);
                table.count_words(&raw[first_word / 4..end_word / 4], counts);
                self.count_code_range(raw, end_word, end, counts);
                return;
            }
        }
        self.count_code_range(raw, start, end, counts);
    }

    fn count_code_range(&self, raw: &[u8], start: usize, end: usize, counts: &mut [u64]) {
        if start >= end {
            return;
        }
        let first_bit = start * self.bits;
        let mut words = raw[first_bit / 32 * 4..].chunks(4).map(|bytes| {
            let mut word = [0; 4];
            word[..bytes.len()].copy_from_slice(bytes);
            u64::from(apply_shuffle_word(u32::from_le_bytes(word), self))
        });
        let mut packed = words.next().unwrap() >> (first_bit % 32);
        let mut packed_bits = 32 - first_bit % 32;
        let mask = (1_u64 << self.bits) - 1;
        for _ in start..end {
            if packed_bits < self.bits {
                packed |= words.next().unwrap() << packed_bits;
                packed_bits += 32;
            }
            counts[(packed & mask) as usize] += 1;
            packed >>= self.bits;
            packed_bits -= self.bits;
        }
    }
}

pub fn decode_block_into_with_plan(
    raw: &[u8],
    samples: usize,
    plan: &DecodePlan,
    output: &mut [f32],
    lsb_to_usb: bool,
    first_sample_odd: bool,
) -> Result<(), DynError> {
    if output.len() < samples {
        return Err(format!("output buffer too short: {} < {}", output.len(), samples).into());
    }
    let level_map = plan.levels_f32.as_slice();

    let mut out_idx = 0usize;
    let mut odd = first_sample_odd;

    match plan.fast_kind {
        DecodeFastKind::Packed1 => {
            for chunk in raw.chunks_exact(4) {
                let mut word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                word = apply_shuffle_word(word, plan);
                for _ in 0..32 {
                    if out_idx >= samples {
                        break;
                    }
                    let code = (word & 0x1) as usize;
                    let mut val = level_map[code];
                    if lsb_to_usb && odd {
                        val = -val;
                    }
                    output[out_idx] = val;
                    out_idx += 1;
                    odd = !odd;
                    word >>= 1;
                }
            }
        }
        DecodeFastKind::Packed2 => {
            if let Some(bytes) = plan.packed2_bytes.as_ref() {
                out_idx = bytes.decode(
                    raw,
                    samples,
                    output,
                    lsb_to_usb,
                    first_sample_odd,
                    plan.shuffle_kind == ShuffleKind::Identity,
                );
            } else {
                for chunk in raw.chunks_exact(4) {
                    let mut word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                    word = apply_shuffle_word(word, plan);
                    for _ in 0..16 {
                        if out_idx >= samples {
                            break;
                        }
                        let code = (word & 0x3) as usize;
                        let mut val = level_map[code];
                        if lsb_to_usb && odd {
                            val = -val;
                        }
                        output[out_idx] = val;
                        out_idx += 1;
                        odd = !odd;
                        word >>= 2;
                    }
                }
            }
        }
        DecodeFastKind::Packed4 => {
            for chunk in raw.chunks_exact(4) {
                let mut word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                word = apply_shuffle_word(word, plan);
                for _ in 0..8 {
                    if out_idx >= samples {
                        break;
                    }
                    let code = (word & 0xF) as usize;
                    let mut val = level_map[code];
                    if lsb_to_usb && odd {
                        val = -val;
                    }
                    output[out_idx] = val;
                    out_idx += 1;
                    odd = !odd;
                    word >>= 4;
                }
            }
        }
        DecodeFastKind::Packed8 => {
            for chunk in raw.chunks_exact(4) {
                let mut word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                word = apply_shuffle_word(word, plan);
                for _ in 0..4 {
                    if out_idx >= samples {
                        break;
                    }
                    let code = (word & 0xFF) as usize;
                    let mut val = level_map[code];
                    if lsb_to_usb && odd {
                        val = -val;
                    }
                    output[out_idx] = val;
                    out_idx += 1;
                    odd = !odd;
                    word >>= 8;
                }
            }
        }
        DecodeFastKind::Generic => {
            let bits = plan.bits;
            let code_mask = (1u64 << bits) - 1;
            let mut acc = 0u64;
            let mut acc_bits = 0;
            for chunk in raw.chunks_exact(4) {
                let word = apply_shuffle_word(
                    u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]),
                    plan,
                );
                acc |= (word as u64) << acc_bits;
                acc_bits += 32;
                while acc_bits >= bits && out_idx < samples {
                    let code = (acc & code_mask) as usize;
                    let mut val = level_map[code];
                    if lsb_to_usb && odd {
                        val = -val;
                    }
                    output[out_idx] = val;
                    out_idx += 1;
                    odd = !odd;
                    acc_bits -= bits;
                    acc >>= bits;
                }
            }
        }
    }

    if out_idx != samples {
        return Err(format!("decoded {} samples, expected {}", out_idx, samples).into());
    }
    Ok(())
}

/// Quantize directly into the output block. Four byte tables replace the
/// 32 individual bit permutations for each native recorder word.
pub struct QuantizePlan {
    bits: usize,
    levels: Vec<f32>,
    shuffle_bytes: Box<[[u32; 256]; 4]>,
}

impl QuantizePlan {
    pub fn new(bits: usize, levels: &[f64], shuffle: &[usize]) -> Result<Self, DynError> {
        if !(1..=32).contains(&bits) || levels.is_empty() {
            return Err("invalid quantization bit depth or empty level map".into());
        }
        if shuffle.len() != 32 || shuffle.iter().any(|&target| target >= 32) {
            return Err("output shuffle must contain 32 bit positions in 0..32".into());
        }
        let mut shuffle_bytes = Box::new([[0; 256]; 4]);
        for byte in 0..4 {
            for value in 0..256 {
                for bit in 0..8 {
                    shuffle_bytes[byte][value] |=
                        (((value >> bit) & 1) as u32) << shuffle[byte * 8 + bit];
                }
            }
        }
        Ok(Self {
            bits,
            levels: levels.iter().map(|&level| level as f32).collect(),
            shuffle_bytes,
        })
    }

    #[inline]
    fn shuffle_word(&self, word: u32) -> [u8; 4] {
        let bytes = word.to_le_bytes();
        (self.shuffle_bytes[0][bytes[0] as usize]
            | self.shuffle_bytes[1][bytes[1] as usize]
            | self.shuffle_bytes[2][bytes[2] as usize]
            | self.shuffle_bytes[3][bytes[3] as usize])
            .to_le_bytes()
    }

    #[inline]
    fn nearest_code(value: f32, levels: &[f32]) -> usize {
        let mut best = 0;
        let mut min_error = f32::MAX;
        for (code, &level) in levels.iter().enumerate() {
            let error = (value - level).abs();
            // Preserve the original lower-code tie break and NaN behavior.
            if error < min_error {
                min_error = error;
                best = code;
            }
        }
        best
    }

    pub fn quantise_into(&self, samples: &[f32], output: &mut [u8]) -> Result<(), DynError> {
        let total_bits = samples
            .len()
            .checked_mul(self.bits)
            .ok_or("output size overflow")?;
        if output.len() != total_bits.div_ceil(32) * 4 {
            return Err("quantized output buffer length mismatch".into());
        }
        if self.bits == 2 && self.levels.len() == 4 {
            let levels: &[f32; 4] = self.levels.as_slice().try_into().unwrap();
            // Fixed-width groups let LLVM compare independent samples in SIMD
            // while retaining the exact f32 error and tie-breaking rules.
            let mut frames = samples.chunks_exact(16);
            let mut words = output.chunks_exact_mut(4);
            for (frame, word_out) in frames.by_ref().zip(words.by_ref()) {
                let mut word = 0u32;
                for sample in 0..16 {
                    word |= (Self::nearest_code(frame[sample], levels) as u32) << (sample * 2);
                }
                word_out.copy_from_slice(&self.shuffle_word(word));
            }
            if let Some(word_out) = words.next() {
                let mut word = 0u32;
                for (sample, &value) in frames.remainder().iter().enumerate() {
                    word |= (Self::nearest_code(value, levels) as u32) << (sample * 2);
                }
                word_out.copy_from_slice(&self.shuffle_word(word));
            }
        } else {
            let mask = (1u64 << self.bits) - 1;
            let mut word = 0u64;
            let mut bits = 0;
            let mut words = output.chunks_exact_mut(4);
            for &value in samples {
                word |= (Self::nearest_code(value, &self.levels) as u64 & mask) << bits;
                bits += self.bits;
                if bits >= 32 {
                    words
                        .next()
                        .unwrap()
                        .copy_from_slice(&self.shuffle_word(word as u32));
                    word >>= 32;
                    bits -= 32;
                }
            }
            if bits != 0 {
                words
                    .next()
                    .unwrap()
                    .copy_from_slice(&self.shuffle_word(word as u32));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
pub fn quantise_frame(
    samples: &[f32],
    bits: usize,
    levels: &[f64],
    shuffle_out: &[usize],
    output: &mut Vec<u8>,
) -> Result<(), DynError> {
    output.clear();
    let code_mask = (1u64 << bits) - 1;
    let mut bit_acc = 0u64;
    let mut acc_bits = 0;
    for &val in samples.iter() {
        let mut best_idx = 0;
        let mut min_err = f32::MAX;
        for (idx, &lv) in levels.iter().enumerate() {
            let err = (val - lv as f32).abs();
            if err < min_err {
                min_err = err;
                best_idx = idx;
            }
        }
        bit_acc |= (best_idx as u64 & code_mask) << acc_bits;
        acc_bits += bits;
        while acc_bits >= 32 {
            let word = (bit_acc & 0xFFFF_FFFF) as u32;
            let mut shuffled = 0u32;
            for (pos, &target) in shuffle_out.iter().enumerate() {
                shuffled |= ((word >> pos) & 1) << target;
            }
            output.extend_from_slice(&shuffled.to_le_bytes());
            bit_acc >>= 32;
            acc_bits -= 32;
        }
    }
    if acc_bits > 0 {
        // Zero-pad the tail to the next 32-bit word to keep raw word alignment.
        let word = (bit_acc & 0xFFFF_FFFF) as u32;
        let mut shuffled = 0u32;
        for (pos, &target) in shuffle_out.iter().enumerate() {
            shuffled |= ((word >> pos) & 1) << target;
        }
        output.extend_from_slice(&shuffled.to_le_bytes());
    }
    Ok(())
}

#[cfg(test)]
mod decode_tests {
    use super::*;

    #[test]
    fn packed_histograms_match_scalar_for_shuffles_edges_and_long_runs() {
        let mut raw: Vec<_> = (0..20000).map(|i| (i * 53 + i / 7) as u8).collect();
        raw.extend([0xff; 20000]);
        for shuffle in [
            (0..32).collect::<Vec<_>>(),
            (0..32).rev().collect(),
            (0..32).map(|i| i ^ 24).collect(),
            (0..32).map(|i| (i & !7) + (i * 3 % 8)).collect(),
        ] {
            let plan = build_decode_plan(2, &shuffle, &[-1.5, -0.5, 0.5, 1.5]).unwrap();
            for (start, end) in [(0, 16), (0, 48), (3, 105), (1, 159999), (80000, 160000)] {
                let mut actual = [7; 4];
                let mut reference = actual;
                plan.count_codes(&raw, start, end, &mut actual);
                plan.count_code_range(&raw, start, end, &mut reference);
                assert_eq!(actual, reference);
            }
        }
    }

    #[test]
    fn planned_quantization_matches_scalar_at_boundaries_and_word_tails() {
        let maps = [
            (0..32).collect::<Vec<_>>(),
            (0..32).rev().collect(),
            (0..32).map(|i| i ^ 24).collect(),
            (0..32).map(|i| (i * 13 + 7) % 32).collect(),
        ];
        for bits in [1, 2, 3, 4, 8] {
            let levels: Vec<_> = (0..1usize << bits).map(|i| i as f64 - 1.5).collect();
            let mut samples = vec![
                f32::NAN,
                f32::INFINITY,
                f32::NEG_INFINITY,
                f32::MAX,
                -f32::MAX,
            ];
            for &level in &levels {
                let midpoint = level as f32 + 0.5;
                samples.extend([level as f32, midpoint, midpoint - 1e-6, midpoint + 1e-6]);
            }
            for shuffle in &maps {
                let plan = QuantizePlan::new(bits, &levels, shuffle).unwrap();
                for n in (0..=33.min(samples.len())).chain(std::iter::once(samples.len())) {
                    let mut reference = Vec::new();
                    quantise_frame(&samples[..n], bits, &levels, shuffle, &mut reference).unwrap();
                    let mut actual = vec![0xa5; reference.len()];
                    plan.quantise_into(&samples[..n], &mut actual).unwrap();
                    assert_eq!(actual, reference, "bits={bits} n={n} shuffle={shuffle:?}");
                }
            }
        }
        // Arbitrary, unsorted level maps retain their original code ordering.
        let levels = [1.5, -0.5, -1.5, 0.5];
        let samples = [-2.0, -1.0, 0.0, 1.0, 2.0, f32::NAN];
        let mut reference = Vec::new();
        quantise_frame(&samples, 2, &levels, &maps[2], &mut reference).unwrap();
        let plan = QuantizePlan::new(2, &levels, &maps[2]).unwrap();
        let mut actual = vec![0; reference.len()];
        plan.quantise_into(&samples, &mut actual).unwrap();
        assert_eq!(actual, reference);
        assert!(plan.quantise_into(&samples, &mut []).is_err());
    }

    #[test]
    fn packed2_byte_tables_match_independent_bit_permutation() {
        let maps: Vec<Vec<usize>> = vec![
            (0..32).collect(),
            (0..32).map(|i| i ^ 7).collect(), // native VSREC
            (0..32).map(|i| i ^ 1).collect(),
            (0..32).rev().collect(),
            (0..32).map(|i| ((i / 8 + 1) % 4) * 8 + i % 8).collect(),
            (0..32).map(|i| (5 * i + 7) % 32).collect(), // generic fallback
        ];
        let levels = [-2.25, 0.0, -0.5, 1.25];
        let raw: Vec<u8> = (0..=255u8)
            .flat_map(|v| [v, v.rotate_left(1), v.wrapping_mul(37), v ^ 0xaa])
            .collect();
        for (m, map) in maps.iter().enumerate() {
            let plan = build_decode_plan(2, map, &levels).unwrap();
            assert_eq!(plan.packed2_bytes.is_some(), m != 5);
            for lsb in [false, true] {
                for first_odd in [false, true] {
                    let mut reference = Vec::new();
                    for bytes in raw.chunks_exact(4) {
                        let word = u32::from_le_bytes(bytes.try_into().unwrap());
                        for sample in 0..16 {
                            let code = ((word >> map[2 * sample]) & 1)
                                | (((word >> map[2 * sample + 1]) & 1) << 1);
                            let value = levels[code as usize] as f32;
                            reference.push(if lsb && (first_odd ^ (sample % 2 == 1)) {
                                -value
                            } else {
                                value
                            });
                        }
                    }
                    for samples in [0, 1, 3, 4, 7, 8, 15, 16, 17, 31, 4093, 4096] {
                        let mut actual = vec![123.0; samples + 3];
                        decode_block_into_with_plan(
                            &raw,
                            samples,
                            &plan,
                            &mut actual,
                            lsb,
                            first_odd,
                        )
                        .unwrap();
                        assert_eq!(
                            actual[..samples]
                                .iter()
                                .map(|v| v.to_bits())
                                .collect::<Vec<_>>(),
                            reference[..samples]
                                .iter()
                                .map(|v| v.to_bits())
                                .collect::<Vec<_>>(),
                            "map={m} samples={samples} lsb={lsb} odd={first_odd}"
                        );
                        assert_eq!(&actual[samples..], &[123.0; 3]);
                    }
                    // The identity decoder also accepts incomplete raw words.
                    for raw_len in 1..8 {
                        let samples = if m == 0 {
                            raw_len * 4
                        } else {
                            raw_len / 4 * 16
                        };
                        let mut actual = vec![0.0; samples];
                        decode_block_into_with_plan(
                            &raw[..raw_len],
                            samples,
                            &plan,
                            &mut actual,
                            lsb,
                            first_odd,
                        )
                        .unwrap();
                        assert_eq!(actual, reference[..samples]);
                        if m != 0 && raw_len % 4 != 0 {
                            let mut short = vec![0.0; raw_len * 4];
                            assert!(decode_block_into_with_plan(
                                &raw[..raw_len],
                                raw_len * 4,
                                &plan,
                                &mut short,
                                lsb,
                                first_odd
                            )
                            .is_err());
                        }
                    }
                }
            }
        }
    }
}
