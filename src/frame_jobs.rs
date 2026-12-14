//! Distribute contiguous runs of FFTs across persistent worker buffers.
use std::sync::Mutex;

struct Pending<'a> {
    frames: std::ops::Range<usize>,
    output: Option<std::slice::ChunksMut<'a, u8>>,
}

pub(crate) struct FrameJobs<'a> {
    pending: Mutex<Pending<'a>>,
    run: usize,
    bytes_per_frame: usize,
}

impl<'a> FrameJobs<'a> {
    pub fn new(
        frames: usize,
        workers: usize,
        output: Option<&'a mut [u8]>,
        bytes_per_frame: usize,
    ) -> Self {
        // Multiple runs per worker leave work for faster cores. Amortize
        // scheduling and delay initialization over adjacent short FFTs.
        let run = if workers == 1 {
            frames
        } else {
            frames.div_ceil(workers * 16)
        };
        let output = output.map(|bytes| {
            assert_eq!(bytes.len(), frames * bytes_per_frame);
            bytes.chunks_mut(run * bytes_per_frame)
        });
        Self {
            pending: Mutex::new(Pending {
                frames: 0..frames,
                output,
            }),
            run,
            bytes_per_frame,
        }
    }

    pub fn frames(&self) -> impl Iterator<Item = (usize, Option<&'a mut [u8]>)> + '_ {
        // Claim the frame range and its matching RAW slice together. The lock
        // is released before decoding, FFT, accumulation or packing.
        std::iter::from_fn(|| {
            let mut pending = self.pending.lock().unwrap();
            if pending.frames.is_empty() {
                return None;
            }
            let start = pending.frames.start;
            let end = (start + self.run).min(pending.frames.end);
            pending.frames.start = end;
            let bytes = pending.output.as_mut().map(|chunks| chunks.next().unwrap());
            Some((start..end, bytes))
        })
        .flat_map(|(frames, bytes)| {
            let mut output = bytes.map(|b| b.chunks_exact_mut(self.bytes_per_frame));
            frames.map(move |i| (i, output.as_mut().map(|chunks| chunks.next().unwrap())))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn every_frame_claimed_once_and_packed_in_order() {
        for (frames, workers) in [(1, 1), (5, 4), (1049, 7)] {
            for raw in [false, true] {
                let mut bytes = vec![0xff; frames * 4];
                let jobs = FrameJobs::new(frames, workers, raw.then_some(&mut bytes), 4);
                let hits = (0..frames).map(|_| AtomicUsize::new(0)).collect::<Vec<_>>();
                std::thread::scope(|scope| {
                    for _ in 0..workers {
                        scope.spawn(|| {
                            for (i, dst) in jobs.frames() {
                                hits[i].fetch_add(1, Ordering::Relaxed);
                                assert_eq!(dst.is_some(), raw);
                                if let Some(dst) = dst {
                                    dst.copy_from_slice(&(i as u32).to_le_bytes());
                                }
                            }
                        });
                    }
                });
                for (i, hit) in hits.into_iter().enumerate() {
                    assert_eq!(hit.into_inner(), 1);
                    if raw {
                        assert_eq!(bytes[i * 4..i * 4 + 4], (i as u32).to_le_bytes());
                    }
                }
            }
        }
    }
}
