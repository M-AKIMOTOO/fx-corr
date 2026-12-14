use std::collections::VecDeque;
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{mpsc, Arc};
use std::thread;
use std::time::Instant;

use crate::utils::{DecodePlan, DynError};
use crate::{compute_frame_delay_entry, DelayEvalConfig, FrameDelayEntry, PackedSampleReader};

// Bound hints to the current and next chunk, never the entire input file.
fn readahead_range(start: u64, samples: u64, end: u64, bits: usize) -> (u64, u64) {
    let byte = (start as u128 * bits as u128 / 8).min(i64::MAX as u128);
    let limit = (end as u128 * bits as u128 / 8).min(i64::MAX as u128);
    let wanted = (samples as u128 * bits as u128 * 2).div_ceil(8);
    let len = wanted.min(64 * 1024 * 1024).min(limit.saturating_sub(byte));
    (byte as u64, len as u64)
}
fn advise_window(file: &std::fs::File, range: (u64, u64)) {
    #[cfg(any(target_os = "linux", target_os = "android"))]
    {
        use std::os::fd::AsRawFd;
        // Zero length means through EOF to fadvise; skip empty hints.
        if range.1 != 0 {
            unsafe {
                let _ = libc::posix_fadvise(
                    file.as_raw_fd(),
                    range.0 as libc::off_t,
                    range.1 as libc::off_t,
                    libc::POSIX_FADV_WILLNEED,
                );
            }
        }
    }
    #[cfg(not(any(target_os = "linux", target_os = "android")))]
    let _ = (file, range);
}

pub(crate) struct Sector {
    pub integration: crate::integration::Integration,
    pub starts: [u64; 2],
    pub samples: [u64; 2],
    // First FFT origin relative to the permitted read range.
    pub origins: [i128; 2],
    pub d_seek: f64,
}

pub(crate) struct Block {
    pub sector: usize,
    pub frame: usize,
    pub starts: [u64; 2],
    // Original sector-relative frame origin minus this read window's origin.
    pub offsets: [i128; 2],
    pub raw: [Vec<u8>; 2],
    pub delays: Vec<FrameDelayEntry>,
    pub delay_s: f64,
    pub read_s: f64,
    pub overlap_s: f64,
    pub histogram_s: f64,
}

impl Block {
    fn empty() -> Self {
        Self {
            sector: 0,
            frame: 0,
            starts: [0; 2],
            offsets: [0; 2],
            raw: [Vec::new(), Vec::new()],
            delays: Vec::new(),
            delay_s: 0.0,
            read_s: 0.0,
            overlap_s: 0.0,
            histogram_s: 0.0,
        }
    }
}

// Use the exact integer shifts and the last frame's valid length. Clip to
// the file so station-delay corrections can read across sector boundaries.
fn read_window(
    delays: &[FrameDelayEntry],
    base: i128,
    fft: usize,
    last_samples: usize,
    samples: u64,
    word: u64,
    antenna: usize,
) -> (u64, u64, i128) {
    let mut lo = samples as i128;
    let mut hi = 0_i128;
    for (i, d) in delays.iter().enumerate() {
        let shift = if antenna == 0 { d.int1 } else { d.int2 };
        let begin = base + i as i128 * fft as i128 - shift as i128;
        let len = if i + 1 == delays.len() {
            last_samples
        } else {
            fft
        };
        let end = begin + len as i128;
        if end > 0 && begin < samples as i128 {
            lo = lo.min(begin.max(0));
            hi = hi.max(end.min(samples as i128));
        }
    }
    if hi <= lo {
        return (0, 0, base);
    }
    let start = lo as u64 / word * word;
    let end = (hi as u64).div_ceil(word).saturating_mul(word).min(samples);
    (start, end - start, base - start as i128)
}

fn read_into(
    reader: &mut PackedSampleReader,
    buf: &mut Vec<u8>,
    start: u64,
    samples: u64,
    bits: usize,
) -> Result<usize, DynError> {
    let bytes = usize::try_from((samples as u128 * bits as u128).div_ceil(8))?;
    if bytes > buf.capacity() {
        buf.try_reserve_exact(bytes - buf.len())?;
    }
    buf.resize(bytes, 0);
    let start_bits = start
        .checked_mul(bits as u64)
        .ok_or("input bit offset overflow")?;
    reader.seek_to(start_bits / 8, (start_bits % 8) as u8)?;
    reader.read_packed_with_padding(buf)
}

// Keep packed samples; expansion and FFT stay on compute workers.
// Requests are word-aligned relative to the sector even for sub-byte origins.
struct ReadBatch {
    raw: Vec<u8>,
    start: u64,
    samples: u64,
    bytes: usize,
    bytes_read: usize,
}
impl ReadBatch {
    fn new(bytes: usize) -> Self {
        Self {
            raw: Vec::new(),
            start: 0,
            samples: 0,
            bytes,
            bytes_read: 0,
        }
    }

    fn read(
        &mut self,
        reader: &mut PackedSampleReader,
        out: &mut Vec<u8>,
        start: u64,
        samples: u64,
        end: u64,
        bits: usize,
    ) -> Result<usize, DynError> {
        let len = usize::try_from((samples as u128 * bits as u128).div_ceil(8))?;
        if samples == 0 {
            out.clear();
            return Ok(0);
        }
        if self.bytes == 0 || len >= self.bytes {
            return read_into(reader, out, start, samples, bits);
        }
        let offset_bits = start
            .checked_sub(self.start)
            .map(|n| n as u128 * bits as u128);
        let hit = offset_bits.is_some_and(|n| n % 8 == 0)
            && start >= self.start
            && start.saturating_add(samples) <= self.start.saturating_add(self.samples);
        if !hit {
            let count = (self.bytes as u64 * 8 / bits as u64)
                .max(samples)
                .min(end.saturating_sub(start));
            self.bytes_read = read_into(reader, &mut self.raw, start, count, bits)?;
            self.start = start;
            self.samples = count;
        }
        let offset = usize::try_from((start - self.start) as u128 * bits as u128 / 8)?;
        out.clear();
        out.try_reserve(len)?;
        out.extend_from_slice(&self.raw[offset..offset + len]);
        Ok(self.bytes_read.saturating_sub(offset).min(len))
    }
}

/// One row of bit-code statistics per second on a station's native sample clock.
/// The observations for the variance are the FFT windows within that second.
pub(crate) struct BitHistogram {
    path: PathBuf,
    partial: PathBuf,
    writer: BufWriter<File>,
    plan: Arc<DecodePlan>,
    sampling_hz: f64,
    epoch: (u32, u32),
    second: u64,
    samples: u64,
    counts: Vec<u64>,
    frame_counts: Vec<u64>,
    weighted_squares: Vec<f64>,
}

impl BitHistogram {
    pub fn create(
        path: PathBuf,
        plan: Arc<DecodePlan>,
        sampling_hz: f64,
        epoch: (u32, u32),
    ) -> Result<Self, DynError> {
        let bits = plan.histogram_bits();
        let codes = 1_usize << bits;
        let partial = path.with_extension(format!("txt.{}.part", std::process::id()));
        let writer = BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&partial)?,
        );
        let mut result = Self {
            path,
            partial,
            writer,
            plan,
            sampling_hz,
            epoch,
            second: 0,
            samples: 0,
            counts: vec![0; codes],
            frame_counts: vec![0; codes],
            weighted_squares: vec![0.0; codes],
        };
        write!(result.writer, "start_utc")?;
        for prefix in ["", "std_"] {
            for code in 0..codes {
                write!(result.writer, ",{prefix}{code:0bits$b}")?;
            }
        }
        writeln!(result.writer)?;
        Ok(result)
    }

    fn add_frame(
        &mut self,
        raw: &[u8],
        valid_samples: usize,
        raw_start: i128,
        frame_start: u64,
        frame_samples: usize,
    ) -> Result<(), DynError> {
        let end = frame_start + frame_samples as u64;
        let mut pos = frame_start;
        while pos < end {
            let second = (pos as f64 / self.sampling_hz).floor() as u64;
            let next = (((second + 1) as f64 * self.sampling_hz).ceil() as u64)
                .max(pos + 1)
                .min(end);
            let lo =
                (raw_start + (pos - frame_start) as i128).clamp(0, valid_samples as i128) as usize;
            let hi =
                (raw_start + (next - frame_start) as i128).clamp(0, valid_samples as i128) as usize;
            pos = next;
            if lo >= hi {
                continue;
            }
            if second != self.second {
                self.write_row()?;
                self.second = second;
            }

            self.frame_counts.fill(0);
            self.plan.count_codes(raw, lo, hi, &mut self.frame_counts);
            let n = (hi - lo) as f64;
            for ((total, squares), &count) in self
                .counts
                .iter_mut()
                .zip(&mut self.weighted_squares)
                .zip(&self.frame_counts)
            {
                *total += count;
                let count = count as f64;
                *squares += count * count / n;
            }
            self.samples += (hi - lo) as u64;
        }
        Ok(())
    }

    fn write_row(&mut self) -> Result<(), DynError> {
        if self.samples == 0 {
            return Ok(());
        }
        let second = i64::from(self.epoch.0) + i64::try_from(self.second)?;
        let tag = crate::cor::unix_seconds_to_yyyydddhhmmss(second)?;
        let ns = self.epoch.1;
        write!(
            self.writer,
            "{}/{} {}:{}:{}.{ns:09}",
            &tag[..4],
            &tag[4..7],
            &tag[7..9],
            &tag[9..11],
            &tag[11..13]
        )?;
        let total = self.samples as f64;
        for &count in &self.counts {
            let percent = 100.0 * count as f64 / total;
            write!(self.writer, ",{percent:.2}")?;
        }
        for (&count, &squares) in self.counts.iter().zip(&self.weighted_squares) {
            let mean = count as f64 / total;
            let stddev = (squares / total - mean * mean).max(0.0).sqrt() * 100.0;
            write!(self.writer, ",{stddev:.2}")?;
        }
        writeln!(self.writer)?;
        self.samples = 0;
        self.counts.fill(0);
        self.weighted_squares.fill(0.0);
        Ok(())
    }

    fn finish(&mut self) -> Result<(), DynError> {
        self.write_row()?;
        self.writer.flush()?;
        std::fs::rename(&self.partial, &self.path)?;
        Ok(())
    }
}

impl Drop for BitHistogram {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.partial);
    }
}

// Include short chunks at integration boundaries when sizing the reservoir.
pub fn prefill_chunk_count(sectors: &[usize], chunk: usize, mut frames: usize) -> usize {
    let mut count = 0;
    for &sector in sectors {
        let n = sector.min(frames);
        count += n.div_ceil(chunk);
        frames -= n;
        if frames == 0 {
            break;
        }
    }
    count
}

// Plan N+1 while reading N, then count codes in N while N+1 is in flight.
// Ownership of each buffer moves through both stages without copying RAW data.
struct ReadRequest {
    block: Block,
    counts: [u64; 2],
    bytes_read: [usize; 2],
}

impl ReadRequest {
    #[allow(clippy::too_many_arguments)]
    fn plan(
        mut block: Block,
        si: usize,
        sector: &Sector,
        frame: usize,
        chunk_frames: usize,
        cfg: &DelayEvalConfig,
        fft: [usize; 2],
        bits: [usize; 2],
    ) -> Self {
        let output_fft = fft[0].min(fft[1]);
        let frames = sector.integration.frame_count(output_fft);
        let nf = chunk_frames.min(frames - frame);
        let last_samples = sector.integration.frame_samples(frame + nf - 1, output_fft);
        block.sector = si;
        block.frame = frame;
        block.overlap_s = 0.0;
        let t = Instant::now();
        block.delays.clear();
        block.delays.extend((0..nf).map(|i| {
            compute_frame_delay_entry(
                sector.integration.frame_midpoint(frame + i, output_fft),
                cfg,
                sector.d_seek,
            )
        }));
        let mut counts = [0; 2];
        for ant in 0..2 {
            let (start, count, offset) = read_window(
                &block.delays,
                sector.origins[ant] + frame as i128 * fft[ant] as i128,
                fft[ant],
                last_samples * (fft[ant] / output_fft),
                sector.samples[ant],
                32 / bits[ant] as u64,
                ant,
            );
            block.starts[ant] = sector.starts[ant] + start;
            block.offsets[ant] = offset;
            counts[ant] = count;
        }
        block.delay_s = t.elapsed().as_secs_f64();
        Self {
            block,
            counts,
            bytes_read: [0; 2],
        }
    }

    fn finish(
        mut self,
        sectors: &[Sector],
        fft: [usize; 2],
        histograms: &mut [Option<BitHistogram>; 2],
    ) -> Result<Block, DynError> {
        let block = &mut self.block;
        let si = block.sector;
        let sector = &sectors[si];
        let output_fft = fft[0].min(fft[1]);
        let frames = sector.integration.frame_count(output_fft);
        let frame = block.frame;
        let nf = block.delays.len();
        let last_samples = sector.integration.frame_samples(frame + nf - 1, output_fft);
        let counts = self.counts;
        let bytes_read = self.bytes_read;
        let hist_start = histograms.iter().any(Option::is_some).then(Instant::now);
        for ant in 0..2 {
            if let Some(histogram) = &mut histograms[ant] {
                let raw = &block.raw[ant][..bytes_read[ant]];
                let valid = histogram
                    .plan
                    .histogram_samples(raw.len())
                    .min(counts[ant] as usize);
                let ratio = fft[ant] / output_fft;
                for (i, delay) in block.delays.iter().enumerate() {
                    let shift = if ant == 0 { delay.int1 } else { delay.int2 };
                    let raw_start =
                        i as i128 * fft[ant] as i128 + block.offsets[ant] - shift as i128;
                    let frame_start =
                        sector.integration.frame_start_sample(frame + i, output_fft) * ratio as u64;
                    let frame_samples = if i + 1 == nf {
                        last_samples * ratio
                    } else {
                        fft[ant]
                    };
                    histogram.add_frame(raw, valid, raw_start, frame_start, frame_samples)?;
                }
                if si + 1 == sectors.len() && frame + nf == frames {
                    histogram.finish()?;
                }
            }
        }
        block.histogram_s = hist_start.map_or(0.0, |t| t.elapsed().as_secs_f64());
        Ok(self.block)
    }
}

// The caller stays on the I/O CPU. Only finite preparation work enters
// the compute pool; the pool never has to wait on a file read.
fn overlap_read<T: Send>(
    request: &mut ReadRequest,
    read: impl FnOnce(&mut ReadRequest) -> Result<(), DynError>,
    prepare: impl FnOnce() -> Result<T, DynError> + Send,
) -> Result<T, DynError> {
    let mut prepared = None;
    let (result, start, end) = rayon::in_place_scope(|scope| {
        scope.spawn(|_| {
            let start = Instant::now();
            let output = prepare();
            prepared = Some((output, start, Instant::now()));
        });
        let start = Instant::now();
        let result = read(request);
        (result, start, Instant::now())
    });
    let (output, prep_start, prep_end) = prepared.unwrap();
    request.block.overlap_s = end
        .min(prep_end)
        .saturating_duration_since(start.max(prep_start))
        .as_secs_f64()
        .min(request.block.read_s);
    let output = output?;
    result?;
    Ok(output)
}

pub(crate) struct Pipeline {
    share_preparation: Arc<AtomicBool>,
    prefilled: VecDeque<Block>,
    depth: usize,
    ready_frames: Arc<AtomicUsize>,
    ready: Option<mpsc::Receiver<Result<Block, String>>>,
    recycle: Option<mpsc::SyncSender<Block>>,
    handle: Option<thread::JoinHandle<std::time::Duration>>,
}

impl Pipeline {
    #[allow(clippy::too_many_arguments)]
    pub fn start(
        paths: [PathBuf; 2],
        bits: [usize; 2],
        fft: [usize; 2],
        sectors: Vec<Sector>,
        cfg: DelayEvalConfig,
        chunk_frames: usize,
        depth: usize,
        concurrent: bool,
        read_batch_bytes: usize,
        core: Option<core_affinity::CoreId>,
        initial_parallel_prep: bool,
        produced: Arc<AtomicUsize>,
        mut histograms: [Option<BitHistogram>; 2],
    ) -> Self {
        let (ready_tx, ready) = mpsc::sync_channel(depth);
        let ready_frames = Arc::new(AtomicUsize::new(0));
        let producer_ready_frames = Arc::clone(&ready_frames);
        let share_preparation = Arc::new(AtomicBool::new(initial_parallel_prep));
        let parallel_prep = Arc::clone(&share_preparation);
        // Fixed number of owned slots: queued, in computation, in the reader.
        let (recycle, free) = mpsc::sync_channel(depth + 2);
        for _ in 0..depth + 2 {
            recycle.send(Block::empty()).unwrap();
        }
        let handle = thread::spawn(move || {
            let mut queue_wait = std::time::Duration::ZERO;
            if let Some(core) = core {
                let _ = crate::affinity::set_current_thread_core(core);
            }
            let result = (|| -> Result<(), DynError> {
                let mut r1 = PackedSampleReader::open(&paths[0], 0, 0)?;
                let r2 = PackedSampleReader::open(&paths[1], 0, 0)?;
                let advice_files = [
                    r1.reader.get_ref().try_clone()?,
                    r2.reader.get_ref().try_clone()?,
                ];
                thread::scope(|scope| -> Result<(), DynError> {
                    // Optional second persistent reader for separate USB devices.
                    let (request_tx, request_rx) =
                        mpsc::sync_channel::<(Vec<u8>, u64, u64, u64)>(0);
                    let (reply_tx, reply_rx) =
                        mpsc::sync_channel::<Result<(Vec<u8>, usize), DynError>>(0);
                    let mut serial_r2 = Some(r2);
                    if concurrent {
                        let mut r2 = serial_r2.take().unwrap();
                        let mut batch = ReadBatch::new(read_batch_bytes);
                        scope.spawn(move || {
                            while let Ok((mut buf, start, samples, end)) = request_rx.recv() {
                                let result = batch
                                    .read(&mut r2, &mut buf, start, samples, end, bits[1])
                                    .map(|bytes_read| (buf, bytes_read));
                                if reply_tx.send(result).is_err() {
                                    break;
                                }
                            }
                        });
                    }
                    let mut batch1 = ReadBatch::new(read_batch_bytes);
                    let mut batch2 = ReadBatch::new(read_batch_bytes);
                    let read_sectors = &sectors;
                    let mut read = move |request: &mut ReadRequest| -> Result<(), DynError> {
                        let block = &mut request.block;
                        let sector = &read_sectors[block.sector];
                        let counts = request.counts;
                        let read_start = Instant::now();
                        // Submit both hints before blocking on either antenna.
                        // Advisory handles never seek or consume input.
                        for ant in 0..2 {
                            if read_batch_bytes != 0 {
                                continue;
                            }
                            let end = sector.starts[ant].saturating_add(sector.samples[ant]);
                            advise_window(
                                &advice_files[ant],
                                readahead_range(block.starts[ant], counts[ant], end, bits[ant]),
                            );
                        }
                        if concurrent {
                            request_tx.send((
                                std::mem::take(&mut block.raw[1]),
                                block.starts[1],
                                counts[1],
                                sector.starts[1].saturating_add(sector.samples[1]),
                            ))?;
                        }
                        // Always collect the concurrent result before returning an error,
                        // so the worker cannot remain blocked on its rendezvous send.
                        let first = batch1.read(
                            &mut r1,
                            &mut block.raw[0],
                            block.starts[0],
                            counts[0],
                            sector.starts[0].saturating_add(sector.samples[0]),
                            bits[0],
                        );
                        let second = if concurrent {
                            reply_rx.recv()?.map(|(buf, bytes_read)| {
                                block.raw[1] = buf;
                                bytes_read
                            })
                        } else {
                            batch2.read(
                                serial_r2.as_mut().unwrap(),
                                &mut block.raw[1],
                                block.starts[1],
                                counts[1],
                                sector.starts[1].saturating_add(sector.samples[1]),
                                bits[1],
                            )
                        };
                        request.bytes_read = [first?, second?];
                        block.read_s = read_start.elapsed().as_secs_f64();
                        Ok(())
                    };

                    let mut publish = |request: ReadRequest,
                                       wait: &mut std::time::Duration|
                     -> Result<bool, DynError> {
                        let block = request.finish(&sectors, fft, &mut histograms)?;
                        producer_ready_frames.fetch_add(block.delays.len(), Ordering::Release);
                        let waiting = Instant::now();
                        if ready_tx.send(Ok(block)).is_err() {
                            return Ok(false);
                        }
                        *wait += waiting.elapsed();
                        produced.fetch_add(1, Ordering::Relaxed);
                        Ok(true)
                    };
                    let output_fft = fft[0].min(fft[1]);
                    let mut current: Option<ReadRequest> = None;
                    let mut previous = None;
                    for (si, sector) in sectors.iter().enumerate() {
                        let frames = sector.integration.frame_count(output_fft);
                        for frame in (0..frames).step_by(chunk_frames) {
                            let waiting = Instant::now();
                            let Ok(block) = free.recv() else {
                                return Ok(());
                            };
                            queue_wait += waiting.elapsed();
                            let plan = || {
                                ReadRequest::plan(
                                    block,
                                    si,
                                    sector,
                                    frame,
                                    chunk_frames,
                                    &cfg,
                                    fft,
                                    bits,
                                )
                            };
                            if !parallel_prep.load(Ordering::Relaxed) {
                                // Drain an outstanding pair before reverting to
                                // inline input, so no frames overtake older ones.
                                if let Some(prior) = previous.take() {
                                    if !publish(prior, &mut queue_wait)? {
                                        return Ok(());
                                    }
                                }
                                if let Some(mut planned) = current.take() {
                                    read(&mut planned)?;
                                    if !publish(planned, &mut queue_wait)? {
                                        return Ok(());
                                    }
                                }
                                let mut request = plan();
                                read(&mut request)?;
                                if !publish(request, &mut queue_wait)? {
                                    return Ok(());
                                }
                                continue;
                            }
                            let Some(mut request) = current.take() else {
                                current = Some(plan());
                                continue;
                            };
                            // Three slots are held here (previous, current, next).
                            // With depth + 2 slots, publishing the previous block
                            // always has a free queue entry, even at depth one.
                            let prepare = || -> Result<_, DynError> {
                                if let Some(block) = previous.take() {
                                    if !publish(block, &mut queue_wait)? {
                                        return Ok(None);
                                    }
                                }
                                Ok(Some(plan()))
                            };
                            // If compute already has queued input, leave its workers
                            // alone and do this round's preparation on the I/O CPU.
                            current = if producer_ready_frames.load(Ordering::Acquire) == 0 {
                                overlap_read(&mut request, &mut read, prepare)?
                            } else {
                                let next = prepare()?;
                                read(&mut request)?;
                                next
                            };
                            if current.is_none() {
                                return Ok(());
                            }
                            previous = Some(request);
                        }
                    }
                    // Drain in observation order, including one-block scans.
                    if let Some(block) = previous {
                        if !publish(block, &mut queue_wait)? {
                            return Ok(());
                        }
                    }
                    if let Some(mut last) = current {
                        read(&mut last)?;
                        publish(last, &mut queue_wait)?;
                    }
                    Ok(())
                })
            })();
            if let Err(e) = result {
                let _ = ready_tx.send(Err(e.to_string()));
            }
            queue_wait
        });
        Self {
            share_preparation,
            prefilled: VecDeque::new(),
            depth,
            ready_frames,
            ready: Some(ready),
            recycle: Some(recycle),
            handle: Some(handle),
        }
    }

    // Receive into the same owned slots used during steady-state processing.
    // Never hold more than depth slots here: otherwise the producer can run
    // out of free slots before reaching the prefill target.
    pub fn prefill(&mut self) -> Result<(usize, u64), DynError> {
        let mut frames = 0;
        let mut bytes = 0;
        while self.prefilled.len() < self.depth {
            match self.ready.as_ref().unwrap().recv() {
                Ok(Ok(block)) => {
                    frames += block.delays.len();
                    bytes += block.raw.iter().map(|v| v.len() as u64).sum::<u64>();
                    self.prefilled.push_back(block);
                }
                Ok(Err(e)) => return Err(e.into()),
                Err(_) => break, // A short observation ended before the reservoir filled.
            }
        }
        Ok((frames, bytes))
    }

    pub fn ready_frames(&self) -> usize {
        self.ready_frames.load(Ordering::Acquire)
    }

    pub fn share_preparation(&self, enabled: bool) {
        self.share_preparation.store(enabled, Ordering::Relaxed);
    }

    pub fn recv(&mut self) -> Result<Block, DynError> {
        let block = match self.prefilled.pop_front() {
            Some(block) => block,
            None => self
                .ready
                .as_ref()
                .unwrap()
                .recv()?
                .map_err(|e| -> DynError { e.into() })?,
        };
        self.ready_frames
            .fetch_sub(block.delays.len(), Ordering::AcqRel);
        Ok(block)
    }

    pub fn recycle(&self, block: Block) {
        // Once the final block has been read the producer can already have exited.
        let _ = self.recycle.as_ref().unwrap().send(block);
    }

    /// Queue handoff and buffer waits overlap computation and output.
    pub fn finish(mut self) -> Result<f64, DynError> {
        self.ready.take();
        self.recycle.take();
        let wait = self
            .handle
            .take()
            .unwrap()
            .join()
            .map_err(|_| "input pipeline reader panicked")?;
        Ok(wait.as_secs_f64())
    }
}

impl Drop for Pipeline {
    fn drop(&mut self) {
        // Release both possible waits before joining, including early consumer errors.
        self.ready.take();
        self.recycle.take();
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::{build_decode_plan, decode_block_into_with_plan};
    use crate::{decode_shifted_frame_from_chunk, DecodeWindowScratch};

    #[test]
    fn raw_read_and_preparation_can_progress_together() {
        // Both operations have to start before either can finish.
        let (read_tx, read_rx) = mpsc::channel();
        let (prep_tx, prep_rx) = mpsc::channel();
        let mut request = ReadRequest {
            block: Block::empty(),
            counts: [0; 2],
            bytes_read: [0; 2],
        };
        let timeout = std::time::Duration::from_secs(5);
        overlap_read(
            &mut request,
            |request| {
                let t = Instant::now();
                read_tx.send(())?;
                prep_rx.recv_timeout(timeout)?;
                request.block.read_s = t.elapsed().as_secs_f64();
                Ok(())
            },
            move || {
                prep_tx.send(())?;
                read_rx.recv_timeout(timeout)?;
                Ok(())
            },
        )
        .unwrap();
        assert!(request.block.overlap_s > 0.0);
        assert!(request.block.overlap_s <= request.block.read_s);
    }

    #[test]
    fn read_offsets_remain_wide_until_the_delay_is_applied() {
        let base = i64::MAX as i128 + 3;
        let delay = FrameDelayEntry {
            int1: i64::MAX,
            ..Default::default()
        };
        assert_eq!(
            read_window(&[delay], base, 32, 32, 64, 16, 0),
            (0, 48, base)
        );
        assert_eq!(read_window(&[delay], base, 32, 32, 64, 16, 1), (0, 0, base));
    }

    #[test]
    fn bit_histogram_splits_fft_windows_at_seconds_and_weights_valid_samples() {
        let root = std::env::temp_dir().join(format!("fx-bit-hist-{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("stats_bitihist.txt");
        let shuffle: Vec<_> = (0..32).map(|i| i ^ 1).collect();
        let plan = Arc::new(build_decode_plan(2, &shuffle, &[-1.5, -0.5, 0.5, 1.5]).unwrap());
        let mut hist =
            BitHistogram::create(path.clone(), plan, 8.0, (946_684_800, 250_000_000)).unwrap();
        let raw = [0x00, 0xf5, 0x5f, 0xff];
        // The second frame spans a one-second boundary. The first and last
        // windows are clipped on different sides by the actual input length.
        hist.add_frame(&raw, 12, -2, 0, 6).unwrap();
        hist.add_frame(&raw, 12, 4, 6, 6).unwrap();
        hist.add_frame(&raw, 12, 10, 12, 4).unwrap();
        hist.finish().unwrap();
        assert_eq!(
            std::fs::read_to_string(path).unwrap(),
            concat!(
                "start_utc,00,01,10,11,std_00,std_01,std_10,std_11\n",
                "2000/001 00:00:00.250000000,66.67,0.00,33.33,0.00,47.14,0.00,47.14,0.00\n",
                "2000/001 00:00:01.250000000,0.00,0.00,33.33,66.67,0.00,0.00,47.14,47.14\n",
            )
        );
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn batched_reads_match_direct_with_overlap_bit_origins_and_eof() {
        let root = std::env::temp_dir().join(format!("fx-batch-{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let path = root.join("input.raw");
        std::fs::write(
            &path,
            (0..523).map(|i| (i * 73 + 19) as u8).collect::<Vec<_>>(),
        )
        .unwrap();
        for bits in [1, 2, 4, 8] {
            for origin in [0, 1, 7] {
                for batch_bytes in [0, 16, 128] {
                    let mut direct = PackedSampleReader::open(&path, 0, 0).unwrap();
                    let mut reader = PackedSampleReader::open(&path, 0, 0).unwrap();
                    let mut batch = ReadBatch::new(batch_bytes);
                    let mut actual = Vec::new();
                    let mut expected = Vec::new();
                    // Forward overlapping windows, cache boundaries, then backward seek.
                    for step in (0..150).chain([1, 10, 2]) {
                        let start = origin + step * (32 / bits as u64);
                        let count = 73;
                        let end = start + count + 37; // non-byte-aligned batch tail
                        batch
                            .read(&mut reader, &mut actual, start, count, end, bits)
                            .unwrap();
                        read_into(&mut direct, &mut expected, start, count, bits).unwrap();
                        assert_eq!(actual, expected, "bits={bits} origin={origin} step={step}");
                    }
                    batch.read(&mut reader, &mut actual, 0, 0, 0, bits).unwrap();
                    assert!(actual.is_empty());
                }
            }
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn reservoir_size_accounts_for_integration_tails() {
        assert_eq!(prefill_chunk_count(&[10, 10, 3], 4, 0), 0);
        assert_eq!(prefill_chunk_count(&[10, 10, 3], 4, 10), 3);
        assert_eq!(prefill_chunk_count(&[10, 10, 3], 4, 11), 4);
        assert_eq!(prefill_chunk_count(&[10, 10, 3], 4, 100), 7);
    }

    #[test]
    fn prefill_recycle_and_short_observations_keep_every_frame() {
        use std::time::{Duration, SystemTime, UNIX_EPOCH};
        let root = std::env::temp_dir().join(format!(
            "fx-prefill-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        let file = root.join("input.raw");
        std::fs::write(&file, vec![0x39_u8; 4096]).unwrap();
        let shuffle: Vec<_> = (0..32).map(|i| i ^ 1).collect();
        let plan = Arc::new(build_decode_plan(2, &shuffle, &[-1.5, -0.5, 0.5, 1.5]).unwrap());
        let mut reference = None;
        for (preparation, concurrent) in input_modes() {
            for depth in [1, 4, 40] {
                let paths = [file.clone(), file.clone()];
                let path = root.join(format!("stats-{preparation}-{concurrent}-{depth}.txt"));
                let histogram =
                    BitHistogram::create(path.clone(), plan.clone(), 8192.0, (946_684_800, 0))
                        .unwrap();
                let (done_tx, done_rx) = mpsc::channel();
                thread::spawn(move || {
                    let mut p = Pipeline::start(
                        paths,
                        [2, 2],
                        [32, 32],
                        vec![Sector {
                            integration: crate::integration::Integration {
                                start_sample: 0,
                                samples: 3200,
                                first_frame: 0,
                            },
                            starts: [0; 2],
                            origins: [0; 2],
                            samples: [3216; 2],
                            d_seek: 0.0,
                        }],
                        DelayEvalConfig {
                            fs: 8192.0,
                            frame_dt: 32.0 / 8192.0,
                            fx_integer_delay: true,
                            ..Default::default()
                        },
                        3,
                        depth,
                        concurrent,
                        128,
                        None,
                        preparation,
                        Arc::new(AtomicUsize::new(0)),
                        [Some(histogram), None],
                    );
                    let (frames, bytes) = p.prefill().unwrap();
                    assert_eq!(frames, (depth * 3).min(100));
                    assert!(bytes > 0);
                    assert!(p.ready_frames() >= frames);
                    let mut next = 0;
                    while next < 100 {
                        let block = p.recv().unwrap();
                        assert_eq!(block.frame, next);
                        if next == 21 || next == 60 {
                            p.share_preparation(if next == 21 {
                                !preparation
                            } else {
                                preparation
                            });
                        }
                        next += block.delays.len();
                        p.recycle(block);
                    }
                    assert_eq!(next, 100);
                    assert_eq!(p.ready_frames(), 0);
                    p.finish().unwrap();
                    done_tx.send(()).unwrap();
                });
                done_rx
                    .recv_timeout(Duration::from_secs(10))
                    .expect("prefill/refill deadlocked");
                let stats = std::fs::read(path).unwrap();
                assert_eq!(reference.get_or_insert_with(|| stats.clone()), &stats);
            }
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn readahead_is_bounded() {
        assert_eq!(readahead_range(32, 64, 1024, 2), (8, 32));
        assert_eq!(readahead_range(32, 64, 64, 2), (8, 8));
        assert_eq!(readahead_range(32, 0, 1024, 2), (8, 0));
        assert_eq!(readahead_range(32, 64, 16, 2), (8, 0));
        assert_eq!(
            readahead_range(0, u64::MAX, u64::MAX, 8),
            (0, 64 * 1024 * 1024)
        );
        assert_eq!(
            readahead_range(u64::MAX, 64, u64::MAX, 8),
            (i64::MAX as u64, 0)
        );
    }

    #[test]
    fn chunk_windows_match_whole_sector_with_integer_delays_and_padding() {
        for bits in [1, 2, 4, 8] {
            let word = 32 / bits as u64;
            let fft = 32;
            let samples = 11 * fft + word as usize;
            let raw: Vec<u8> = (0..samples * bits / 8)
                .map(|i| (i * 53 + 79) as u8)
                .collect();
            let levels: Vec<f64> = (0..1usize << bits).map(|i| i as f64 - 1.5).collect();
            for map in [
                (0..32).collect::<Vec<_>>(),
                (0..32).map(|i| i ^ 7).collect(),
            ] {
                let plan = build_decode_plan(bits, &map, &levels).unwrap();
                for lsb in [false, true] {
                    for abs_start in [0, 1] {
                        let mut decoded = vec![0.; samples];
                        decode_block_into_with_plan(
                            &raw,
                            samples,
                            &plan,
                            &mut decoded,
                            lsb,
                            abs_start == 1,
                        )
                        .unwrap();
                        for frame in [0, 3, 6, 9] {
                            let nf = 3.min(11 - frame);
                            for shift in [-1000, -65, -17, -1, 0, 1, 17, 65, 1000] {
                                let delays: Vec<_> = (0..nf)
                                    .map(|i| FrameDelayEntry {
                                        int1: shift + i as i64 * 3,
                                        ..Default::default()
                                    })
                                    .collect();
                                let (start, count, offset) = read_window(
                                    &delays,
                                    (frame * fft) as i128,
                                    fft,
                                    fft,
                                    samples as u64,
                                    word,
                                    0,
                                );
                                let bytes = &raw[start as usize * bits / 8
                                    ..(start + count) as usize * bits / 8];
                                let mut scratch = DecodeWindowScratch::new();
                                let mut actual = vec![123.; fft];
                                for (i, d) in delays.iter().enumerate() {
                                    decode_shifted_frame_from_chunk(
                                        bytes,
                                        abs_start + start,
                                        i as i128 * fft as i128 + offset,
                                        bits,
                                        word,
                                        &plan,
                                        lsb,
                                        d.int1,
                                        &mut actual,
                                        &mut scratch,
                                    )
                                    .unwrap();
                                    for k in 0..fft {
                                        let index = ((frame + i) * fft + k) as i64 - d.int1;
                                        let expected = if index >= 0 && index < samples as i64 {
                                            decoded[index as usize]
                                        } else {
                                            0.
                                        };
                                        assert_eq!(
                                            actual[k].to_bits(),
                                            expected.to_bits(),
                                            "bits={bits} frame={frame} i={i} shift={shift} k={k}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    fn input_modes() -> impl Iterator<Item = (bool, bool)> {
        [false, true]
            .into_iter()
            .flat_map(|mode| [(mode, false), (mode, true)])
    }

    #[test]
    fn cancellation_releases_blocked_readers_and_open_errors_propagate() {
        use std::time::{Duration, SystemTime, UNIX_EPOCH};
        let root = std::env::temp_dir().join(format!(
            "fx-input-drop-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        let file = root.join("samples.raw");
        std::fs::write(&file, vec![0_u8; 4096]).unwrap();
        for (preparation, concurrent) in input_modes() {
            for consume in [false, true] {
                let paths = [file.clone(), file.clone()];
                let (done_tx, done_rx) = mpsc::channel();
                thread::spawn(move || {
                    let mut p = Pipeline::start(
                        paths,
                        [2, 2],
                        [32, 32],
                        vec![Sector {
                            integration: crate::integration::Integration {
                                start_sample: 0,
                                samples: 3200,
                                first_frame: 0,
                            },
                            starts: [0; 2],
                            origins: [0; 2],
                            samples: [3216; 2],
                            d_seek: 0.,
                        }],
                        DelayEvalConfig {
                            fs: 8192.,
                            frame_dt: 32. / 8192.,
                            fx_integer_delay: true,
                            ..Default::default()
                        },
                        3,
                        1,
                        concurrent,
                        128,
                        None,
                        preparation,
                        Arc::new(AtomicUsize::new(0)),
                        [None, None],
                    );
                    if consume {
                        p.prefill().unwrap();
                        let b = p.recv().unwrap();
                        p.recycle(b);
                    }
                    // Give the producer time to block on a full ready queue.
                    thread::sleep(Duration::from_millis(20));
                    drop(p);
                    done_tx.send(()).unwrap();
                });
                done_rx
                    .recv_timeout(Duration::from_secs(5))
                    .expect("reader cancellation deadlocked");
            }
            let mut p = Pipeline::start(
                [file.clone(), root.join("missing.raw")],
                [2, 2],
                [32, 32],
                vec![Sector {
                    integration: crate::integration::Integration {
                        start_sample: 0,
                        samples: 32,
                        first_frame: 0,
                    },
                    starts: [0; 2],
                    origins: [0; 2],
                    samples: [48; 2],
                    d_seek: 0.,
                }],
                DelayEvalConfig {
                    fs: 8192.,
                    ..Default::default()
                },
                3,
                1,
                concurrent,
                128,
                None,
                preparation,
                Arc::new(AtomicUsize::new(0)),
                [None, None],
            );
            assert!(p.recv().is_err());
            p.finish().unwrap();
        }
        std::fs::remove_dir_all(root).unwrap();
    }
}
