use crate::core::fastq::ReadView;
use crate::core::metrics::per_tile_qual::{MAX_TILES, parse_tile_key};
use crate::core::metrics::{AdapterSet, Agg, AggConfig, ContaminantList, UpdateTimings};
use crate::core::model::{Encoding, FinalizeContext, Mode};
use crate::core::stats::{StatsLog, fmt_dur};
use anyhow::{Context, Result, anyhow, bail};
use crossbeam_channel as channel;
use kira_fastq::FastqReader;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;
use std::time::{Duration, Instant};

/// Reads examined before committing to an encoding.
const AUTO_DETECT_READS: usize = 100_000;

/// Packed input retained while trying to distinguish short-read encodings.
const AUTO_DETECT_BYTES: u64 = 16 * 1024 * 1024;

/// Chunk payload target. Smaller chunks keep peak memory proportional to the
/// thread count instead of exploding with it.
const TARGET_CHUNK_BYTES: usize = 2 * 1024 * 1024;

/// Chunks allowed to sit in the channel between producer and workers.
const CHANNEL_SLACK: usize = 4;

/// Sentinel for "this read had no parseable tile".
const NO_TILE: u64 = u64::MAX;
const TILE_LIMIT_EXCEEDED: u64 = u64::MAX - 1;

#[derive(Clone, Copy, Debug)]
pub enum PhredOffsetConfig {
    Auto,
    Fixed(u8),
}

#[derive(Clone, Debug)]
pub enum Input {
    Path(PathBuf),
    Stdin,
}

impl Input {
    pub fn display_name(&self) -> String {
        match self {
            Input::Path(p) => p
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("input")
                .to_string(),
            Input::Stdin => "stdin".to_string(),
        }
    }
}

pub struct RunConfig {
    pub input: Input,
    pub sample_name: String,
    pub threads: usize,
    pub memory_limit_mib: u64,
    pub phred_offset: PhredOffsetConfig,
    pub mode: Mode,
    pub kmer_enabled: bool,
    pub dup_window: u64,
    pub dup_length: u16,
    pub duplication_strategy: crate::core::metrics::DuplicationStrategy,
    pub fastqc_compatible: bool,
    pub nogroup: bool,
    pub adapters: Arc<AdapterSet>,
    pub contaminants: Arc<ContaminantList>,
    pub ignored_modules: Vec<String>,
}

pub struct RunOutput {
    pub agg: Agg,
    pub ctx: FinalizeContext,
}

/// Packed buffer of records: `seq||qual` per record, indexed by `offsets`.
struct PackedChunk {
    bytes: Vec<u8>,
    offsets: Vec<RecordOffset>,
    tiles: Vec<u64>,
    /// Global index of the first read in this chunk.
    first_read_index: u64,
    longest_prior_read: usize,
    /// Determined once from the first chunk and carried along, so workers never
    /// need to synchronise and the input is never read twice.
    phred_offset: u8,
}

impl PackedChunk {
    fn empty(first_read_index: u64, phred_offset: u8) -> Self {
        Self {
            bytes: Vec::with_capacity(TARGET_CHUNK_BYTES + 4096),
            offsets: Vec::with_capacity(TARGET_CHUNK_BYTES / 256),
            tiles: Vec::new(),
            first_read_index,
            longest_prior_read: 0,
            phred_offset,
        }
    }
}

#[derive(Clone, Copy)]
struct RecordOffset {
    seq_start: u32,
    len: u32,
}

#[derive(Clone, Debug, Default)]
struct ProducerStats {
    chunks: u64,
    bytes: u64,
    reads: u64,
    parse: Duration,
    send: Duration,
    elapsed: Duration,
}

#[derive(Clone, Debug, Default)]
struct WorkerStats {
    chunks: u64,
    bytes: u64,
    reads: u64,
    process: Duration,
    receive: Duration,
    kmer: Duration,
    kmer_updates: u64,
}

pub fn run(cfg: RunConfig) -> Result<RunOutput> {
    run_with_long_profile(cfg, crate::core::metrics::LongReadProfile::default())
}

pub fn run_with_long_profile(
    mut cfg: RunConfig,
    profile: crate::core::metrics::LongReadProfile,
) -> Result<RunOutput> {
    if cfg.fastqc_compatible {
        anyhow::ensure!(
            cfg.mode == Mode::Short,
            "the FastQC compatibility profile requires short-read mode"
        );
        anyhow::ensure!(
            !cfg.kmer_enabled,
            "the FastQC compatibility profile requires K-mer analysis to be disabled"
        );
        cfg.duplication_strategy = crate::core::metrics::DuplicationStrategy::FastQc;
    }
    if cfg!(feature = "no-kmer") && cfg.kmer_enabled {
        bail!("K-mer analysis is unavailable in builds with the no-kmer feature");
    }
    anyhow::ensure!(
        (1..=crate::core::metrics::duplication::MAX_DUP_LENGTH).contains(&cfg.dup_length),
        "duplication comparison length must be in 1..={}",
        crate::core::metrics::duplication::MAX_DUP_LENGTH,
    );
    use crate::core::metrics::{DuplicationStrategy, SeqTracker};
    if let DuplicationStrategy::Sample { percent } = cfg.duplication_strategy {
        anyhow::ensure!(
            (1..=100).contains(&percent),
            "duplication sample percent must be in 1..=100"
        );
    }
    if let PhredOffsetConfig::Fixed(offset) = cfg.phred_offset {
        anyhow::ensure!(matches!(offset, 33 | 64), "Phred offset must be 33 or 64");
    }
    let log = StatsLog::from_env();
    let t_total = Instant::now();

    let file_name = match &cfg.input {
        Input::Path(p) => p
            .file_name()
            .and_then(|s| s.to_str())
            .map(str::to_string)
            .context("failed to determine input filename")?,
        Input::Stdin => cfg.sample_name.clone(),
    };

    let threads = cfg.threads.max(1);
    let (chunk_tx, chunk_rx) = channel::bounded::<PackedChunk>(CHANNEL_SLACK);

    use crate::core::analysis_plan::{AnalysisPlan, ModuleId};
    let plan = AnalysisPlan::new(cfg.mode, cfg.kmer_enabled, &cfg.ignored_modules);
    let enabled = |module| plan.enabled(module);
    let track_sequences = cfg.mode == Mode::Short
        && (enabled(ModuleId::Duplication) || enabled(ModuleId::Overrepresented));
    let ordered_tracker = (track_sequences
        && cfg.duplication_strategy == DuplicationStrategy::FastQc)
        .then(|| SeqTracker::for_strategy(cfg.dup_length, DuplicationStrategy::FastQc));
    let agg_cfg = AggConfig {
        plan,
        mode: cfg.mode,
        kmer_enabled: cfg.kmer_enabled && cfg.mode == Mode::Short && enabled(ModuleId::KmerContent),
        dup_window: cfg.dup_window,
        dup_length: cfg.dup_length,
        duplication_strategy: cfg.duplication_strategy,
        fastqc_compatible: cfg.fastqc_compatible,
        seq_tracking_enabled: track_sequences && ordered_tracker.is_none(),
        per_tile_enabled: cfg.mode == Mode::Short && enabled(ModuleId::PerTile),
        adapter_enabled: enabled(ModuleId::AdapterContent),
        adapters: cfg.adapters.clone(),
        contaminants: cfg.contaminants.clone(),
    };
    let producer_input = cfg.input.clone();
    let phred_cfg = cfg.phred_offset;
    let mode = cfg.mode;
    let budget = MemoryBudget::new(&cfg, &agg_cfg, track_sequences)?;
    let (result_tx, result_rx) = channel::bounded::<(Agg, WorkerStats)>(threads);
    let stats_enabled = log.enabled();
    let producer = thread::spawn(move || {
        run_producer(
            producer_input,
            phred_cfg,
            mode,
            budget,
            chunk_tx,
            ordered_tracker,
            stats_enabled,
        )
    });

    let kmer_enabled = agg_cfg.kmer_enabled;

    let mut workers = Vec::with_capacity(threads);
    let t_workers = Instant::now();
    for _ in 0..threads {
        let rx = chunk_rx.clone();
        let tx = result_tx.clone();
        let worker_cfg = agg_cfg.clone();
        workers.push(thread::spawn(move || {
            run_worker(rx, tx, worker_cfg, stats_enabled, profile);
        }));
    }
    drop(chunk_rx);
    drop(result_tx);
    log.stage("engine.spawn_workers", t_workers);

    let t_collect = Instant::now();
    let mut final_agg: Option<Agg> = None;
    let mut worker_stats_total = WorkerStats::default();
    let mut wait_time = Duration::ZERO;
    let mut merge_time = Duration::ZERO;
    loop {
        let t_wait = Instant::now();
        let result = result_rx.recv();
        wait_time += t_wait.elapsed();
        let Ok((agg, stats)) = result else {
            break;
        };
        accumulate_worker_stats(&mut worker_stats_total, &stats);
        if agg.total_reads == 0 {
            continue;
        }
        if let Some(final_agg) = &mut final_agg {
            let t_merge = Instant::now();
            final_agg.merge_owned(agg);
            merge_time += t_merge.elapsed();
        } else {
            // Reuse the first populated aggregate and its allocated tables.
            final_agg = Some(agg);
        }
    }
    log.stage("engine.collect_merge", t_collect);

    let producer_result = producer.join();
    let mut panicked = 0usize;
    for worker in workers {
        if worker.join().is_err() {
            panicked += 1;
        }
    }
    if panicked > 0 {
        bail!("{panicked} worker thread(s) panicked; results would be incomplete");
    }
    let meta = producer_result.map_err(|_| anyhow!("FASTQ producer thread panicked"))??;
    let Some(mut final_agg) = final_agg else {
        bail!("no FASTQ records found in input");
    };
    if let Some(tracker) = meta.ordered_tracker {
        final_agg.seq_tracker = tracker;
    }
    final_agg.seq_tracker.ensure_complete()?;
    if track_sequences
        && matches!(cfg.duplication_strategy, DuplicationStrategy::Sample { .. })
        && final_agg.seq_tracker.is_empty()
    {
        bail!(
            "duplication sample retained no sequence keys; increase --dup-sample-percent or use --dup-strategy exact"
        );
    }

    let encoding = if meta.phred_offset == 64 {
        Encoding::Illumina15
    } else {
        Encoding::Sanger
    };

    if log.enabled() {
        emit_stats(&meta.producer, &worker_stats_total, wait_time, merge_time);
    }
    log.stage("engine.total", t_total);

    let dup_window_complete = match cfg.duplication_strategy {
        DuplicationStrategy::Prefix => {
            cfg.dup_window == 0 || final_agg.total_reads <= cfg.dup_window
        }
        DuplicationStrategy::Sample { percent } => percent == 100,
        DuplicationStrategy::FastQc => {
            final_agg.seq_tracker.retained_reads() == final_agg.total_reads
        }
        DuplicationStrategy::Exact => true,
    };

    let ctx = FinalizeContext {
        encoding,
        encoding_ambiguous: meta.encoding_ambiguous,
        encoding_source: match cfg.phred_offset {
            PhredOffsetConfig::Fixed(_) => "explicit",
            PhredOffsetConfig::Auto if mode == Mode::Long => "long-read default",
            _ => "automatic",
        },
        source_filename: file_name.clone(),
        file_name,
        sample_name: cfg.sample_name.clone(),
        mode: cfg.mode,
        nogroup: cfg.nogroup,
        kmer_enabled,
        dup_window_reads: final_agg.seq_tracker.retained_reads(),
        dup_window_complete,
        ignored_modules: cfg.ignored_modules.clone(),
    };

    Ok(RunOutput {
        agg: final_agg,
        ctx,
    })
}

#[derive(Clone, Debug, Default)]
struct ProducerMeta {
    producer: ProducerStats,
    phred_offset: u8,
    ordered_tracker: Option<crate::core::metrics::SeqTracker>,
    encoding_ambiguous: bool,
}

fn open_reader(input: &Input) -> Result<FastqReader> {
    match input {
        Input::Path(path) => FastqReader::from_path_auto(path)
            .map_err(|e| anyhow!("failed to open FASTQ input {}: {e:?}", path.display())),
        Input::Stdin => {
            FastqReader::from_reader_auto(BufReader::with_capacity(1 << 20, std::io::stdin()))
                .map_err(|e| anyhow!("failed to open FASTQ input from stdin: {e:?}"))
        }
    }
}

const MAX_CHUNK_RECORDS: usize = 65_536;
const MIB: u64 = 1024 * 1024;

#[derive(Default)]
struct MemoryBudget {
    limit: u64,
    fixed: u64,
    workers: u64,
    per_cycle: u64,
    key_bytes: u64,
    key_limit: u64,
    max_len: u64,
    tiles_enabled: bool,
    tile_widths: rustc_hash::FxHashMap<u64, u64>,
    tile_cycles: u64,
}

impl MemoryBudget {
    fn new(run: &RunConfig, cfg: &AggConfig, track: bool) -> Result<Self> {
        use crate::core::metrics::DuplicationStrategy;
        let workers = run.threads.max(1) as u64;
        let fixed = (workers.saturating_add(CHANNEL_SLACK as u64 + 9))
            .saturating_mul(5 * MIB)
            .saturating_add(workers.saturating_mul(if cfg.kmer_enabled { 3 * MIB } else { MIB }));
        let limit = run
            .memory_limit_mib
            .checked_mul(MIB)
            .context("memory limit too large")?;
        anyhow::ensure!(
            fixed < limit,
            "--memory-limit is too small for {workers} workers and queued chunks (estimated minimum {} MiB)",
            fixed.div_ceil(MIB)
        );
        let per_cycle = if cfg.mode == Mode::Long {
            0
        } else {
            let adapters = if cfg.adapter_enabled {
                cfg.adapters.len() as u64
            } else {
                0
            };
            let quality = u64::from(
                cfg.plan
                    .enabled(crate::core::analysis_plan::ModuleId::PerBaseQual),
            ) * std::mem::size_of::<crate::core::model::QualHist>() as u64;
            let bases = u64::from(cfg.plan.position_bases())
                * std::mem::size_of::<crate::core::metrics::BaseCounts>() as u64;
            (workers + 1).saturating_mul(2 * (quality + bases + 16 * adapters))
        };
        let key_limit = match cfg.duplication_strategy {
            DuplicationStrategy::FastQc => 100_000,
            DuplicationStrategy::Prefix if cfg.dup_window != 0 => cfg.dup_window,
            _ => u64::MAX,
        };
        Ok(Self {
            limit,
            fixed,
            workers,
            per_cycle,
            key_limit,
            tiles_enabled: cfg.per_tile_enabled,
            key_bytes: if track {
                2 * (96 + u64::from(cfg.dup_length).max(75))
            } else {
                0
            },
            ..Self::default()
        })
    }

    fn observe(&mut self, length: usize, tile: u64, read: u64) -> Result<()> {
        anyhow::ensure!(
            length <= (u32::MAX as usize - TARGET_CHUNK_BYTES) / 2,
            "read {read} exceeds packed record capacity"
        );
        self.max_len = self.max_len.max(length as u64);
        if tile < TILE_LIMIT_EXCEEDED && self.tile_widths.len() <= MAX_TILES {
            let width = self.tile_widths.entry(tile).or_default();
            self.tile_cycles += (length as u64).saturating_sub(*width);
            *width = (*width).max(length as u64);
        }
        let estimate = self
            .fixed
            .saturating_add(self.max_len.saturating_mul(self.per_cycle))
            .saturating_add(
                self.max_len
                    .saturating_mul(self.workers.saturating_add(13))
                    .saturating_mul(4),
            )
            .saturating_add(
                self.tile_cycles
                    .saturating_mul(32)
                    .saturating_mul(self.workers + 1),
            )
            .saturating_add(self.key_bytes.saturating_mul(read.min(self.key_limit)))
            .saturating_add(
                read.min(self.max_len + 1)
                    .saturating_mul(64)
                    .saturating_mul(self.workers + 1),
            );
        anyhow::ensure!(
            estimate <= self.limit,
            "estimated memory {} MiB exceeds --memory-limit {} MiB at read {read}. Reduce workers or the duplication window, increase the budget, or use long mode for long reads",
            estimate.div_ceil(MIB),
            self.limit / MIB
        );
        Ok(())
    }
}

fn run_producer(
    input: Input,
    phred_cfg: PhredOffsetConfig,
    mode: Mode,
    mut budget: MemoryBudget,
    chunk_tx: channel::Sender<PackedChunk>,
    mut ordered_tracker: Option<crate::core::metrics::SeqTracker>,
    stats_enabled: bool,
) -> Result<ProducerMeta> {
    let t_producer = stats_enabled.then(Instant::now);
    let mut reader = open_reader(&input)?;

    let mut stats = ProducerStats::default();

    // Long-read auto mode already implies Phred+33. For short reads, retain
    // only a bounded prefix so the compressed input never needs a second pass.
    let fixed_offset = match phred_cfg {
        PhredOffsetConfig::Fixed(v) => Some(v),
        PhredOffsetConfig::Auto if mode == Mode::Long => Some(33),
        PhredOffsetConfig::Auto => None,
    };
    let mut detect = PhredDetector::new(mode);
    let mut phred_offset = fixed_offset.unwrap_or(33);
    let mut offset_decided = fixed_offset.is_some();

    let mut read_index: u64 = 0;
    let mut longest_read_so_far = 0;
    let mut current = PackedChunk::empty(0, phred_offset);
    let mut pending: Vec<PackedChunk> = Vec::new();
    let mut tile_namespaces = rustc_hash::FxHashMap::<Vec<u8>, u32>::default();

    loop {
        let t_next = stats_enabled.then(Instant::now);
        let Some(rec) = reader
            .next()
            .map_err(|e| anyhow!("FASTQ parse/read error at read {}: {e:?}", read_index + 1))?
        else {
            break;
        };
        if let Some(start) = t_next {
            stats.parse += start.elapsed();
        }

        let seq = rec.seq();
        let qual = rec.qual();
        if seq.len() != qual.len() {
            bail!(
                "seq/qual length mismatch at read {}: seq={} qual={}",
                read_index + 1,
                seq.len(),
                qual.len()
            );
        }

        // The initial prefix chooses a decoder. Later bytes can still disprove it.
        let minimum = if offset_decided { phred_offset } else { 33 };
        let (mut low, mut high) = (u8::MAX, 0u8);
        for &byte in qual {
            low = low.min(byte);
            high = high.max(byte);
        }
        if low < minimum || high > 126 {
            bail!(
                "invalid quality for Phred+{minimum} at read {}: ASCII range {low}..{high}. Check the producer encoding and rerun with --phred-offset 33 or 64",
                read_index + 1
            );
        }
        detect.observe_range(low, high);

        let mut tile = NO_TILE;
        if budget.tiles_enabled
            && let Some((namespace, number)) = parse_tile_key(rec.header())
        {
            let namespace = match tile_namespaces.get(namespace).copied() {
                Some(index) => Some(index),
                None if tile_namespaces.len() < MAX_TILES && namespace.len() <= 1024 => {
                    let index = tile_namespaces.len() as u32;
                    tile_namespaces.insert(namespace.to_vec(), index);
                    Some(index)
                }
                None => None,
            };
            tile = namespace.map_or(TILE_LIMIT_EXCEEDED, |group| {
                (u64::from(group) << 32) | u64::from(number)
            });
        }
        budget.observe(seq.len(), tile, read_index + 1)?;
        if let Some(tracker) = &mut ordered_tracker {
            tracker.add(seq, read_index);
        }

        let len = seq.len();
        longest_read_so_far = longest_read_so_far.max(len);
        let seq_start = current.bytes.len() as u32;
        current.bytes.extend_from_slice(seq);
        current.bytes.extend_from_slice(qual);
        current.offsets.push(RecordOffset {
            seq_start,
            len: len as u32,
        });
        if budget.tiles_enabled {
            current.tiles.push(tile);
        }
        read_index += 1;

        if current.bytes.len() >= TARGET_CHUNK_BYTES || current.offsets.len() >= MAX_CHUNK_RECORDS {
            if !offset_decided
                && (detect.is_confident()
                    || pending.len() >= 7
                    || stats.bytes + current.bytes.len() as u64 >= AUTO_DETECT_BYTES)
            {
                phred_offset = detect.decide();
                offset_decided = true;
            }
            let next_index = read_index;
            let mut next = PackedChunk::empty(next_index, phred_offset);
            next.longest_prior_read = longest_read_so_far;
            let mut chunk = std::mem::replace(&mut current, next);
            stats.chunks += 1;
            stats.reads += chunk.offsets.len() as u64;
            stats.bytes += chunk.bytes.len() as u64;

            if offset_decided {
                for mut queued in pending.drain(..) {
                    queued.phred_offset = phred_offset;
                    send_chunk(&chunk_tx, queued, stats_enabled, &mut stats.send)?;
                }
                chunk.phred_offset = phred_offset;
                send_chunk(&chunk_tx, chunk, stats_enabled, &mut stats.send)?;
            } else {
                // Hold the chunk back until enough quality bytes have been seen
                // to pick an encoding.
                pending.push(chunk);
            }
        }
    }

    if !offset_decided {
        phred_offset = detect.decide();
    }

    if !current.offsets.is_empty() {
        stats.chunks += 1;
        stats.reads += current.offsets.len() as u64;
        stats.bytes += current.bytes.len() as u64;
        pending.push(current);
    }

    for mut queued in pending.drain(..) {
        queued.phred_offset = phred_offset;
        send_chunk(&chunk_tx, queued, stats_enabled, &mut stats.send)?;
    }

    if let Some(start) = t_producer {
        stats.elapsed = start.elapsed();
    }
    Ok(ProducerMeta {
        producer: stats,
        phred_offset,
        ordered_tracker,
        encoding_ambiguous: fixed_offset.is_none() && detect.min_q >= 64,
    })
}

fn send_chunk(
    tx: &channel::Sender<PackedChunk>,
    chunk: PackedChunk,
    stats_enabled: bool,
    elapsed: &mut Duration,
) -> Result<()> {
    let start = stats_enabled.then(Instant::now);
    tx.send(chunk).context("FASTQ workers disconnected")?;
    if let Some(start) = start {
        *elapsed += start.elapsed();
    }
    Ok(())
}

/// Quality-encoding detector.
///
/// The old rule mapped "no quality byte below 64" straight to Phred+64, which
/// misreads any high-quality modern run - binned NovaSeq output and PacBio HiFi
/// in particular - and shifts every score by 31. Detection now requires
/// positive evidence for Phred+64 and defaults to Phred+33 otherwise.
struct PhredDetector {
    min_q: u8,
    max_q: u8,
    reads: usize,
    mode: Mode,
}

impl PhredDetector {
    fn new(mode: Mode) -> Self {
        Self {
            min_q: u8::MAX,
            max_q: 0,
            reads: 0,
            mode,
        }
    }

    fn observe_range(&mut self, low: u8, high: u8) {
        self.min_q = self.min_q.min(low);
        self.max_q = self.max_q.max(high);
        self.reads += 1;
    }

    fn is_confident(&self) -> bool {
        // A single byte below the Phred+64 range settles the question.
        self.min_q < 64 || self.reads >= AUTO_DETECT_READS
    }

    fn decide(&self) -> u8 {
        decide_phred_offset(self.min_q, self.max_q, self.reads, self.mode)
    }
}

pub fn decide_phred_offset(min_q: u8, max_q: u8, reads: usize, mode: Mode) -> u8 {
    if reads == 0 {
        return 33;
    }
    // The overlapping ASCII range cannot prove an offset. Use a legacy
    // Illumina heuristic only for short reads and surface ambiguity in reports.
    if mode == Mode::Short && min_q >= 64 && (75..=104).contains(&max_q) {
        return 64;
    }
    33
}

fn run_worker(
    rx: channel::Receiver<PackedChunk>,
    tx: channel::Sender<(Agg, WorkerStats)>,
    cfg: AggConfig,
    stats_enabled: bool,
    profile: crate::core::metrics::LongReadProfile,
) {
    let mut agg = Agg::new(cfg).with_long_profile(profile);
    let mut wstats = WorkerStats::default();

    let mut receive_start = stats_enabled.then(Instant::now);
    for chunk in rx.iter() {
        let t_start = Instant::now();
        if let Some(start) = receive_start {
            wstats.receive += t_start.duration_since(start);
        }
        wstats.chunks += 1;
        wstats.bytes += chunk.bytes.len() as u64;
        wstats.reads += chunk.offsets.len() as u64;
        let phred_offset = chunk.phred_offset;
        if agg.cfg.seq_tracking_enabled && agg.seq_tracker.is_empty() {
            let records = if agg.cfg.duplication_strategy
                == crate::core::metrics::DuplicationStrategy::Prefix
                && agg.cfg.dup_window > 0
            {
                (agg.cfg.dup_window.saturating_sub(chunk.first_read_index))
                    .min(chunk.offsets.len() as u64) as usize
            } else {
                chunk.offsets.len()
            };
            agg.seq_tracker.reserve_batch(records);
        }
        let mut longest_read_so_far = chunk.longest_prior_read;

        if stats_enabled {
            let mut timing = UpdateTimings::default();
            for (i, off) in chunk.offsets.iter().enumerate() {
                let view = view_from_offset(&chunk, *off);
                let index = chunk.first_read_index + i as u64;
                longest_read_so_far = longest_read_so_far.max(view.seq.len());
                let tile = tile_key(&mut agg, &chunk, i);
                agg.update_read_with_timings(
                    &view,
                    phred_offset,
                    index,
                    Some(&mut timing),
                    Some((longest_read_so_far, tile)),
                );
            }
            wstats.kmer += timing.kmer;
            wstats.kmer_updates += timing.kmer_updates;
        } else {
            for (i, off) in chunk.offsets.iter().enumerate() {
                let view = view_from_offset(&chunk, *off);
                let index = chunk.first_read_index + i as u64;
                longest_read_so_far = longest_read_so_far.max(view.seq.len());
                let tile = tile_key(&mut agg, &chunk, i);
                agg.update_read_with_timings(
                    &view,
                    phred_offset,
                    index,
                    None,
                    Some((longest_read_so_far, tile)),
                );
            }
        }

        wstats.process += t_start.elapsed();
        receive_start = stats_enabled.then(Instant::now);
    }
    if let Some(start) = receive_start {
        wstats.receive += start.elapsed();
    }

    let _ = tx.send((agg, wstats));
}

#[inline]
fn view_from_offset(chunk: &PackedChunk, off: RecordOffset) -> ReadView<'_> {
    let start = off.seq_start as usize;
    let len = off.len as usize;
    let seq = &chunk.bytes[start..start + len];
    let qual = &chunk.bytes[start + len..start + 2 * len];
    ReadView {
        seq,
        qual,
        tile: None,
    }
}

#[inline]
fn tile_key(agg: &mut Agg, chunk: &PackedChunk, index: usize) -> Option<u64> {
    match chunk.tiles.get(index).copied().unwrap_or(NO_TILE) {
        NO_TILE => None,
        TILE_LIMIT_EXCEEDED => {
            agg.per_tile.mark_overflowed();
            None
        }
        key => Some(key),
    }
}

fn accumulate_worker_stats(total: &mut WorkerStats, ws: &WorkerStats) {
    total.chunks += ws.chunks;
    total.bytes += ws.bytes;
    total.reads += ws.reads;
    total.process += ws.process;
    total.receive += ws.receive;
    total.kmer += ws.kmer;
    total.kmer_updates += ws.kmer_updates;
}

fn emit_stats(
    prod: &ProducerStats,
    workers: &WorkerStats,
    wait_time: Duration,
    merge_time: Duration,
) {
    if prod.chunks > 0 {
        let avg = prod.bytes as f64 / prod.chunks as f64;
        eprintln!(
            "KIRA_STATS producer.chunks={} producer.avg_chunk_bytes={:.0} producer.bytes={} producer.reads={} producer.parse={} producer.send={} producer.elapsed={}",
            prod.chunks,
            avg,
            prod.bytes,
            prod.reads,
            fmt_dur(prod.parse),
            fmt_dur(prod.send),
            fmt_dur(prod.elapsed),
        );
    }
    eprintln!(
        "KIRA_STATS worker.chunks={} worker.bytes={} worker.reads={} worker.process={} worker.receive={} worker.kmer={} worker.kmer_updates={}",
        workers.chunks,
        workers.bytes,
        workers.reads,
        fmt_dur(workers.process),
        fmt_dur(workers.receive),
        fmt_dur(workers.kmer),
        workers.kmer_updates,
    );
    eprintln!(
        "KIRA_STATS reducer.wait={} reducer.merge_cost={}",
        fmt_dur(wait_time),
        fmt_dur(merge_time)
    );
}

/// Quick look at the first records of a file, used to warn about an obviously
/// wrong `--mode`.
pub fn peek_max_read_length(path: &Path, reads: usize) -> Option<usize> {
    let mut reader = FastqReader::from_path_auto(path).ok()?;
    let mut max = 0usize;
    for _ in 0..reads {
        match reader.next() {
            Ok(Some(rec)) => max = max.max(rec.seq().len()),
            _ => break,
        }
    }
    Some(max)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn automatic_detection_releases_full_chunks_before_the_read_limit() {
        use std::io::Write;

        for (mode, min_payload, expected_offset) in [
            (Mode::Long, TARGET_CHUNK_BYTES, 33),
            (Mode::Short, AUTO_DETECT_BYTES as usize, 64),
        ] {
            let mut input = tempfile::NamedTempFile::new().unwrap();
            let length = 20_000;
            let record = format!("@read\n{}\n+\n{}\n", "A".repeat(length), "h".repeat(length));
            let records_per_chunk = TARGET_CHUNK_BYTES.div_ceil(2 * length);
            let chunks = min_payload.div_ceil(TARGET_CHUNK_BYTES);
            for _ in 0..records_per_chunk * chunks {
                input.write_all(record.as_bytes()).unwrap();
            }
            // A parser error prevents EOF from flushing pending chunks.
            input.write_all(b"@broken\nAA\n+\n!\n").unwrap();
            input.flush().unwrap();
            let (tx, rx) = channel::unbounded();
            let result = run_producer(
                Input::Path(input.path().to_owned()),
                PhredOffsetConfig::Auto,
                mode,
                MemoryBudget {
                    limit: u64::MAX,
                    tiles_enabled: mode == Mode::Short,
                    ..Default::default()
                },
                tx,
                None,
                false,
            );
            assert!(result.is_err());
            let first = rx
                .try_recv()
                .expect("producer should have published a full chunk");
            assert_eq!(first.phred_offset, expected_offset);
        }
    }

    #[test]
    fn low_quality_bytes_mean_phred33() {
        assert_eq!(decide_phred_offset(35, 74, 1000, Mode::Short), 33);
    }

    #[test]
    fn classic_illumina_15_is_detected() {
        // Phred+64 data: nothing below '@' (64), scores up to 'h'.
        assert_eq!(decide_phred_offset(64, 104, 1000, Mode::Short), 64);
    }

    #[test]
    fn high_quality_phred33_is_not_mistaken_for_phred64() {
        // Binned NovaSeq output: no byte below 'F' (70), max 'F'. Under the old
        // rule min_q >= 64 forced Phred+64 and shifted every score by 31.
        assert_eq!(decide_phred_offset(70, 70, 1000, Mode::Short), 33);
    }

    #[test]
    fn pacbio_hifi_stays_phred33() {
        // HiFi reaches Q60+, i.e. bytes well past the Phred+64 ceiling.
        assert_eq!(decide_phred_offset(70, 126, 1000, Mode::Short), 33);
    }

    #[test]
    fn long_mode_never_selects_phred64() {
        assert_eq!(decide_phred_offset(64, 104, 1000, Mode::Long), 33);
    }

    #[test]
    fn empty_input_defaults_to_phred33() {
        assert_eq!(decide_phred_offset(u8::MAX, 0, 0, Mode::Short), 33);
    }

    #[test]
    fn detector_short_circuits_on_low_quality() {
        let mut d = PhredDetector::new(Mode::Short);
        d.observe_range(33, 33);
        assert!(d.is_confident());
        assert_eq!(d.decide(), 33);
    }
}
