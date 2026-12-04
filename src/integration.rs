use crate::utils::DynError;

/// A half-open interval on the common sample clock. Native input windows
/// use the same offset multiplied by each station's sampling-rate ratio.
#[derive(Clone, Copy)]
pub(crate) struct Integration {
    pub start_sample: u64,
    pub samples: u64,
    pub first_frame: usize,
}

impl Integration {
    pub fn frame_count(self, fft: usize) -> usize {
        self.samples.div_ceil(fft as u64) as usize
    }

    pub fn frame_samples(self, frame: usize, fft: usize) -> usize {
        (self.samples - frame as u64 * fft as u64).min(fft as u64) as usize
    }

    pub fn frame_start(self, frame: usize, fft: usize) -> f64 {
        self.frame_start_sample(frame, fft) as f64 / fft as f64
    }

    pub fn frame_start_sample(self, frame: usize, fft: usize) -> u64 {
        self.start_sample + frame as u64 * fft as u64
    }

    pub fn frame_midpoint(self, frame: usize, fft: usize) -> f64 {
        self.frame_start(frame, fft) + 0.5 * self.frame_samples(frame, fft) as f64 / fft as f64
    }
}

pub(crate) struct IntegrationPlan {
    pub sectors: Vec<Integration>,
    pub samples: u64,
    pub frames: usize,
    pub period_s: f64,
}

impl IntegrationPlan {
    pub fn new(
        duration_s: f64,
        fs: f64,
        fft: usize,
        period_s: f64,
        frame_override: Option<usize>,
        sample_boundaries: bool,
    ) -> Result<Self, DynError> {
        let period_samples;
        let samples;
        if sample_boundaries && frame_override.is_none() {
            samples = (duration_s * fs).round() as u64;
            period_samples = (period_s * fs).max(fft as f64);
        } else {
            // Packed-voltage synthesis and explicit frame-count integrations
            // retain complete FFTs and a fixed number of frames per sector.
            let frames_per_sector = frame_override
                .unwrap_or_else(|| (period_s / (fft as f64 / fs)).round().max(1.0) as usize);
            period_samples = (frames_per_sector as u64).saturating_mul(fft as u64) as f64;
            let frames = duration_s * fs / fft as f64;
            let nearest = frames.round();
            let complete_frames = if (frames - nearest).abs() <= 1e-6 {
                nearest as u64
            } else {
                frames.floor() as u64
            };
            samples = complete_frames
                .checked_mul(fft as u64)
                .ok_or("sample count overflow")?;
        }

        let mut sectors = Vec::new();
        let mut start_sample = 0;
        let mut frames = 0_usize;
        if (samples as f64 / period_samples).ceil() > i32::MAX as f64 {
            return Err("too many sectors for the .cor format; shorten the window or increase the integration".into());
        }
        while start_sample < samples {
            // Round each boundary from the scan origin so sub-sample rounding
            // cannot accumulate a drift in the integration clock.
            let end_sample =
                (((sectors.len() + 1) as f64 * period_samples).round() as u64).min(samples);
            let sector = Integration {
                start_sample,
                samples: end_sample - start_sample,
                first_frame: frames,
            };
            frames = frames
                .checked_add(sector.frame_count(fft))
                .ok_or("FFT frame count overflow")?;
            sectors.push(sector);
            start_sample = end_sample;
        }
        Ok(Self {
            sectors,
            samples,
            frames,
            period_s: period_samples / fs,
        })
    }

    pub fn frame_midpoint(&self, frame: usize, fft: usize) -> f64 {
        let next = self
            .sectors
            .partition_point(|sector| sector.first_frame <= frame);
        let sector = self.sectors[next - 1];
        sector.frame_midpoint(frame - sector.first_frame, fft)
    }

    pub fn frame_near_sample(&self, sample: u64, fft: usize) -> usize {
        let next = self
            .sectors
            .partition_point(|sector| sector.start_sample <= sample);
        let sector = self.sectors[next - 1];
        let offset = (sample - sector.start_sample).min(sector.samples);
        (sector.first_frame + ((offset + fft as u64 / 2) / fft as u64) as usize)
            .min(self.frames - 1)
    }
}
