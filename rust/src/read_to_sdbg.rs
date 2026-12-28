use crate::differential_sort::{
    DifferentialEngine, EngineStats, OffsetFetcher, run_engine_with_consumer,
};
use crate::kmsort::kmsort;
use crate::read_lib::{SequenceLib, SequenceLibCollection};
use crate::sdbg::{MAX_MULTIPLICITY, SdbgBucketRecord};
use crate::seq_to_sdbg::{
    BucketCountStats, BwtRow, NUM_BUCKETS, ParallelActivity, RowMultiplicity, SdbgBucketOutput,
    SdbgBuildStats, SdbgWriter, prepare_output_items, reverse_complement, sdbg_output_memory,
    sdbg_output_memory_bound, suffixed_path, unpack_sequence_key,
};
use crate::{Kmer, MAX_K};
use rayon::ThreadPool;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

const SENTINEL: u8 = 4;

#[derive(Clone, Debug)]
pub struct Read2SdbgOptions {
    pub k: usize,
    pub solid_threshold: u32,
    pub host_mem: f64,
    pub n_threads: usize,
    pub read_lib_file: PathBuf,
    pub output_prefix: PathBuf,
    pub mem_flag: i32,
    pub need_mercy: bool,
}

impl Default for Read2SdbgOptions {
    fn default() -> Self {
        Self {
            k: 21,
            solid_threshold: 2,
            host_mem: 0.0,
            n_threads: 0,
            read_lib_file: PathBuf::new(),
            output_prefix: PathBuf::from("out"),
            mem_flag: 1,
            need_mercy: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Read2SdbgStats {
    pub solid_edges: usize,
    pub mercy_edges: usize,
    pub sdbg: SdbgBuildStats,
    pub memory_passes: usize,
    pub parallel_workers: usize,
    pub resident_input_bytes: usize,
    pub estimated_peak_bytes: usize,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ReadRow {
    head: u8,
    tail: u8,
    previous: u8,
    next: u8,
    read_id: usize,
    offset: usize,
    strand: u8,
}

struct BitVector {
    words: Vec<AtomicU64>,
    len: usize,
}

impl BitVector {
    fn new(len: usize) -> Self {
        Self {
            words: (0..len.div_ceil(64)).map(|_| AtomicU64::new(0)).collect(),
            len,
        }
    }

    fn get(&self, index: usize) -> bool {
        assert!(index < self.len);
        self.words[index / 64].load(Ordering::Relaxed) & (1 << (index % 64)) != 0
    }

    fn set(&self, index: usize) {
        assert!(index < self.len);
        self.words[index / 64].fetch_or(1 << (index % 64), Ordering::Relaxed);
    }

    fn allocated_bytes(&self) -> usize {
        self.words.capacity() * size_of::<u64>()
    }
}

struct PackedReads {
    collection: SequenceLibCollection,
    solid: BitVector,
}

impl PackedReads {
    fn new(collection: SequenceLibCollection, solid_threshold: u32) -> Self {
        let solid_bits = if solid_threshold > 1 {
            collection.package.base_count()
        } else {
            0
        };
        Self {
            collection,
            solid: BitVector::new(solid_bits),
        }
    }

    fn len(&self) -> usize {
        self.collection.package.seq_count()
    }

    fn read_len(&self, read_id: usize) -> usize {
        self.collection.package.sequence_length(read_id)
    }

    fn base(&self, read_id: usize, index: usize) -> u8 {
        let len = self.read_len(read_id);
        self.collection
            .package
            .packed_base_at(read_id, len - 1 - index)
    }

    fn full_offset(&self, read_id: usize) -> usize {
        self.collection.package.sequence_start(read_id)
    }

    fn read_id_at(&self, full_offset: usize) -> usize {
        self.collection.package.get_seq_id(full_offset)
    }

    fn resident_bytes(&self) -> usize {
        self.collection.package.allocated_bytes()
            + self.collection.libraries.capacity() * size_of::<SequenceLib>()
            + self
                .collection
                .libraries
                .iter()
                .map(|library| library.description.capacity())
                .sum::<usize>()
            + self.solid.allocated_bytes()
    }
}

struct ReadBwtEngine<'a, const WORDS: usize> {
    options: &'a Read2SdbgOptions,
    reads: &'a PackedReads,
    activity: &'a ParallelActivity,
}

impl<const WORDS: usize> DifferentialEngine for ReadBwtEngine<'_, WORDS> {
    type Item = (Kmer<WORDS>, BwtRow);
    type Output = SdbgBucketOutput;

    fn num_sequences(&self) -> usize {
        self.reads.len()
    }

    fn memory_for_data(&self) -> u64 {
        self.reads.resident_bytes() as u64
    }

    fn output_memory(&self, output: &Self::Output) -> u64 {
        sdbg_output_memory(output, self.options.k.div_ceil(16))
    }

    fn output_memory_bound(&self, item_count: u64) -> u64 {
        sdbg_output_memory_bound(item_count, self.options.k.div_ceil(16))
    }

    fn encode_diff_base(&self, read_id: usize) -> i64 {
        (self.reads.full_offset(read_id) << 3) as i64
    }

    fn scan_sequence<F>(&self, read_id: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        let _active = self.activity.enter();
        for_each_read_bwt_occurrence_at::<WORDS>(self.options, self.reads, read_id, emit)
    }

    fn extract_bucket(
        &self,
        _bucket: usize,
        fetcher: &mut OffsetFetcher<'_>,
    ) -> Result<Vec<Self::Item>, String> {
        let mut items = Vec::new();
        while let Some(full_offset) = fetcher.next() {
            let absolute = (full_offset >> 3) as usize;
            let read_id = self.reads.read_id_at(absolute);
            let offset = absolute - self.reads.full_offset(read_id);
            let strand = (full_offset & 1) as u8;
            let edge_type = ((full_offset >> 1) & 3) as u8;
            let mut edge = (0..=self.options.k)
                .map(|index| self.reads.base(read_id, offset + index))
                .collect::<Vec<_>>();
            if strand != 0 {
                edge = reverse_complement(&edge);
            }
            items.push(read_bwt_item::<WORDS>(&edge, strand, edge_type));
        }
        kmsort(&mut items);
        Ok(items)
    }

    fn postprocess_bucket(
        &self,
        bucket: usize,
        items: Vec<Self::Item>,
    ) -> Result<Self::Output, String> {
        let _active = self.activity.enter();
        let mut output = Vec::new();
        let mut start = 0_usize;
        while start < items.len() {
            let key = items[start].0;
            let mut end = start + 1;
            while end < items.len() && items[end].0 == key {
                end += 1;
            }
            let sequence = unpack_sequence_key(key, self.options.k - 1);
            let rows = items[start..end]
                .iter()
                .map(|item| item.1)
                .collect::<Vec<_>>();
            output.extend(prepare_output_items(
                &sequence,
                rows,
                self.options.k.div_ceil(16),
                RowMultiplicity::GroupSize,
            ));
            start = end;
        }
        Ok(SdbgBucketOutput {
            bucket,
            items: output,
        })
    }
}

#[derive(Default)]
struct SolidBucketOutput {
    candidates: Vec<(usize, u64)>,
    multiplicities: Vec<(usize, u64)>,
    solid_edges: usize,
}

struct ReadSolidEngine<'a, const WORDS: usize> {
    options: &'a Read2SdbgOptions,
    reads: &'a PackedReads,
    activity: &'a ParallelActivity,
}

impl<const WORDS: usize> DifferentialEngine for ReadSolidEngine<'_, WORDS> {
    type Item = (Kmer<WORDS>, ReadRow);
    type Output = SolidBucketOutput;

    fn num_sequences(&self) -> usize {
        self.reads.len()
    }

    fn memory_for_data(&self) -> u64 {
        self.reads.resident_bytes() as u64
    }

    fn output_memory(&self, output: &Self::Output) -> u64 {
        (size_of::<SolidBucketOutput>()
            + output.candidates.capacity() * size_of::<(usize, u64)>()
            + output.multiplicities.capacity() * size_of::<(usize, u64)>()) as u64
    }

    fn output_memory_bound(&self, item_count: u64) -> u64 {
        let per_item = 6 * size_of::<(usize, u64)>() + size_of::<ReadRow>();
        size_of::<SolidBucketOutput>() as u64 + item_count.saturating_mul(per_item as u64)
    }

    fn encode_diff_base(&self, read_id: usize) -> i64 {
        (self.reads.full_offset(read_id) << 1) as i64
    }

    fn scan_sequence<F>(&self, read_id: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        let _active = self.activity.enter();
        for_each_stage1_row_at::<WORDS>(self.options, self.reads, read_id, |_, bucket, row| {
            emit(
                bucket,
                (((self.reads.full_offset(row.read_id) + row.offset) << 1)
                    | usize::from(row.strand)) as i64,
            )
        })
    }

    fn extract_bucket(
        &self,
        _bucket: usize,
        fetcher: &mut OffsetFetcher<'_>,
    ) -> Result<Vec<Self::Item>, String> {
        let mut items = Vec::new();
        while let Some(full_offset) = fetcher.next() {
            let absolute = (full_offset >> 1) as usize;
            let read_id = self.reads.read_id_at(absolute);
            let offset = absolute - self.reads.full_offset(read_id);
            let strand = (full_offset & 1) as u8;
            let forward = (0..self.options.k - 1)
                .map(|index| self.reads.base(read_id, offset + index))
                .collect::<Vec<_>>();
            let sequence = if strand == 0 {
                forward
            } else {
                reverse_complement(&forward)
            };
            items.push((
                Kmer::<WORDS>::from_ascii(&sequence),
                make_read_row(self.reads, read_id, offset, strand, self.options.k),
            ));
        }
        items.sort_unstable_by(|a, b| {
            (
                a.0,
                a.1.read_id,
                a.1.offset,
                a.1.strand,
                a.1.head,
                a.1.tail,
                a.1.previous,
                a.1.next,
            )
                .cmp(&(
                    b.0,
                    b.1.read_id,
                    b.1.offset,
                    b.1.strand,
                    b.1.head,
                    b.1.tail,
                    b.1.previous,
                    b.1.next,
                ))
        });
        Ok(items)
    }

    fn postprocess_bucket(
        &self,
        _bucket: usize,
        items: Vec<Self::Item>,
    ) -> Result<Self::Output, String> {
        let _active = self.activity.enter();
        let mut output = SolidBucketOutput::default();
        let mut start = 0_usize;
        while start < items.len() {
            let key = items[start].0;
            let mut end = start + 1;
            while end < items.len() && items[end].0 == key {
                end += 1;
            }
            let rows = items[start..end]
                .iter()
                .map(|item| item.1)
                .collect::<Vec<_>>();
            let mut group = process_solid_group_differential(
                self.options,
                self.reads,
                rows,
                mercy_file_count(self.reads.len()),
            )?;
            output.candidates.append(&mut group.candidates);
            output.multiplicities.append(&mut group.multiplicities);
            output.solid_edges += group.solid_edges;
            start = end;
        }
        Ok(output)
    }
}

fn prepare_read_solidity(
    options: &Read2SdbgOptions,
    reads: &mut PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
    resident_input_bytes: usize,
) -> Result<(usize, usize, usize, usize, usize), String> {
    let mut solid_edges = 0;
    let mut stage1_passes = 1;
    let mut stage1_peak = resident_input_bytes + sorting_overhead(options.n_threads);
    if options.solid_threshold > 1 {
        let (edges, passes, peak) =
            collect_solid_edges_differential(options, reads, pool, activity, resident_input_bytes)?;
        solid_edges = edges;
        stage1_passes = passes;
        stage1_peak = peak;
    } else {
        create_mercy_files(&options.output_prefix, mercy_file_count(reads.len()))?;
    }
    let (mercy_edges, mercy_allocation_bytes) = if options.need_mercy && options.solid_threshold > 1
    {
        add_mercy_edges(options, reads)?
    } else {
        (0, 0)
    };
    stage1_peak = stage1_peak
        .max(resident_input_bytes + sorting_overhead(options.n_threads) + mercy_allocation_bytes);
    Ok((
        solid_edges,
        stage1_passes,
        stage1_peak,
        mercy_edges,
        mercy_allocation_bytes,
    ))
}

pub fn count_read_buckets(options: &Read2SdbgOptions) -> Result<BucketCountStats, String> {
    validate(options)?;
    let collection = SequenceLibCollection::read(&options.read_lib_file)?;
    let mut reads = PackedReads::new(collection, options.solid_threshold);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.n_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let activity = ParallelActivity::default();
    let resident_input_bytes = reads.resident_bytes();
    let (_, _, stage1_peak, _, mercy_allocation_bytes) =
        prepare_read_solidity(options, &mut reads, &pool, &activity, resident_input_bytes)?;
    let bucket_sizes = parallel_read_bucket_sizes(options, &reads, &pool, &activity);
    let counting_peak = resident_input_bytes
        + 3 * NUM_BUCKETS * size_of::<usize>()
        + options.n_threads.max(1) * 131_072
        + 65_536;
    Ok(BucketCountStats {
        bucket_sizes: bucket_sizes.to_vec(),
        parallel_workers: activity.peak(),
        resident_input_bytes,
        estimated_peak_bytes: stage1_peak.max(counting_peak),
        auxiliary_lookup_bytes: mercy_allocation_bytes,
    })
}

pub fn run(options: &Read2SdbgOptions) -> Result<Read2SdbgStats, String> {
    validate(options)?;
    let collection = SequenceLibCollection::read(&options.read_lib_file)?;
    let mut reads = PackedReads::new(collection, options.solid_threshold);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.n_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let activity = ParallelActivity::default();
    let resident_input_bytes = reads.resident_bytes();
    let (solid_edges, stage1_passes, stage1_peak, mercy_edges, mercy_allocation_bytes) =
        prepare_read_solidity(options, &mut reads, &pool, &activity, resident_input_bytes)?;

    let mut writer = SdbgWriter::new(&options.output_prefix, options.k, options.n_threads)?;
    let engine_stats =
        stream_read_bwt_differential(&mut writer, options, &reads, &pool, &activity)?;
    let stage2_peak = resident_input_bytes
        + sorting_overhead(options.n_threads)
        + engine_stats.sort_working_bytes as usize;
    let mut sdbg = writer.finish()?;
    sdbg.auxiliary_lookup_bytes = mercy_allocation_bytes;
    let parallel_workers = activity.peak().max(sdbg.parallel_workers);
    sdbg.parallel_workers = parallel_workers;
    let memory_passes = stage1_passes + sdbg.memory_passes;
    Ok(Read2SdbgStats {
        solid_edges,
        mercy_edges,
        sdbg,
        memory_passes,
        parallel_workers,
        resident_input_bytes,
        estimated_peak_bytes: stage1_peak.max(stage2_peak),
    })
}

fn stream_read_bwt_differential(
    writer: &mut SdbgWriter,
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<EngineStats, String> {
    match options.k - 1 {
        0..=32 => run_packed_read_bwt_engine::<1>(writer, options, reads, pool, activity),
        33..=64 => run_packed_read_bwt_engine::<2>(writer, options, reads, pool, activity),
        65..=96 => run_packed_read_bwt_engine::<3>(writer, options, reads, pool, activity),
        97..=128 => run_packed_read_bwt_engine::<4>(writer, options, reads, pool, activity),
        129..=160 => run_packed_read_bwt_engine::<5>(writer, options, reads, pool, activity),
        161..=192 => run_packed_read_bwt_engine::<6>(writer, options, reads, pool, activity),
        193..=224 => run_packed_read_bwt_engine::<7>(writer, options, reads, pool, activity),
        225..=256 => run_packed_read_bwt_engine::<8>(writer, options, reads, pool, activity),
        _ => unreachable!(),
    }
}

fn run_packed_read_bwt_engine<const WORDS: usize>(
    writer: &mut SdbgWriter,
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<EngineStats, String> {
    let engine = ReadBwtEngine::<WORDS> {
        options,
        reads,
        activity,
    };
    let stats = run_engine_with_consumer(
        &engine,
        pool,
        options.host_mem as u64,
        options.mem_flag,
        options.n_threads,
        &mut |bucket| writer.write_prepared_bucket(bucket),
    )?;
    writer.memory_passes += stats.lv1_iterations;
    writer.engine_stats = stats;
    Ok(stats)
}

fn sorting_overhead(n_threads: usize) -> usize {
    3 * NUM_BUCKETS * size_of::<usize>()
        + NUM_BUCKETS * size_of::<SdbgBucketRecord>()
        + crate::differential_sort::metadata_bytes(n_threads)
        + n_threads.max(1) * 131_072
        + 65_536
}

fn parallel_read_bucket_sizes(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> [usize; NUM_BUCKETS] {
    match options.k - 1 {
        0..=32 => parallel_packed_read_bucket_sizes::<1>(options, reads, pool, activity),
        33..=64 => parallel_packed_read_bucket_sizes::<2>(options, reads, pool, activity),
        65..=96 => parallel_packed_read_bucket_sizes::<3>(options, reads, pool, activity),
        97..=128 => parallel_packed_read_bucket_sizes::<4>(options, reads, pool, activity),
        129..=160 => parallel_packed_read_bucket_sizes::<5>(options, reads, pool, activity),
        161..=192 => parallel_packed_read_bucket_sizes::<6>(options, reads, pool, activity),
        193..=224 => parallel_packed_read_bucket_sizes::<7>(options, reads, pool, activity),
        225..=256 => parallel_packed_read_bucket_sizes::<8>(options, reads, pool, activity),
        _ => unreachable!(),
    }
}

fn parallel_packed_read_bucket_sizes<const WORDS: usize>(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> [usize; NUM_BUCKETS] {
    let counts = (0..NUM_BUCKETS)
        .map(|_| AtomicUsize::new(0))
        .collect::<Vec<_>>();
    pool.install(|| {
        (0..reads.len()).into_par_iter().for_each(|read_id| {
            let _active = activity.enter();
            for_each_read_bwt_row_at::<WORDS>(options, reads, read_id, |_, bucket, _| {
                counts[bucket].fetch_add(1, Ordering::Relaxed);
                Ok(())
            })
            .expect("read row counting callback failed");
        });
    });
    let mut sizes = [0_usize; NUM_BUCKETS];
    for (bucket, count) in counts.iter().enumerate() {
        sizes[bucket] = count.load(Ordering::Relaxed);
    }
    sizes
}

fn for_each_read_bwt_row_at<const WORDS: usize>(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    read_id: usize,
    mut callback: impl FnMut(Kmer<WORDS>, usize, BwtRow) -> Result<(), String>,
) -> Result<(), String> {
    let read_len = reads.read_len(read_id);
    if read_len < options.k + 1 {
        return Ok(());
    }
    let full_offset = reads.full_offset(read_id);
    for offset in 0..=read_len - options.k - 1 {
        let for_sure_solid = options.solid_threshold == 1;
        if !for_sure_solid && !reads.solid.get(full_offset + offset) {
            continue;
        }
        let solid = |position: usize| for_sure_solid || reads.solid.get(full_offset + position);
        let left = offset == 0 || !solid(offset - 1);
        let right = offset + options.k == read_len - 1 || !solid(offset + 1);
        let edge = (0..=options.k)
            .map(|index| reads.base(read_id, offset + index))
            .collect::<Vec<_>>();
        let reverse = reverse_complement(&edge);
        add_read_rows::<WORDS>(&edge, false, left, right, &mut callback)?;
        if edge != reverse {
            add_read_rows::<WORDS>(&reverse, true, left, right, &mut callback)?;
        }
    }
    Ok(())
}

fn for_each_read_bwt_occurrence_at<const WORDS: usize>(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    read_id: usize,
    emit: &mut dyn FnMut(usize, i64) -> Result<(), String>,
) -> Result<(), String> {
    let read_len = reads.read_len(read_id);
    if read_len < options.k + 1 {
        return Ok(());
    }
    let full_offset = reads.full_offset(read_id);
    let sorted_occurrences = &mut Vec::with_capacity(6);
    for offset in 0..=read_len - options.k - 1 {
        let for_sure_solid = options.solid_threshold == 1;
        if !for_sure_solid && !reads.solid.get(full_offset + offset) {
            continue;
        }
        let solid = |position: usize| for_sure_solid || reads.solid.get(full_offset + position);
        let left = offset == 0 || !solid(offset - 1);
        let right = offset + options.k == read_len - 1 || !solid(offset + 1);
        let edge = (0..=options.k)
            .map(|index| reads.base(read_id, offset + index))
            .collect::<Vec<_>>();
        let reverse = reverse_complement(&edge);
        if options.k == 1 {
            sorted_occurrences.clear();
            let mut collect = |bucket, full_offset| {
                sorted_occurrences.push((bucket, full_offset));
                Ok(())
            };
            add_read_occurrences::<WORDS>(
                &edge,
                false,
                left,
                right,
                full_offset + offset,
                &mut collect,
            )?;
            if edge != reverse {
                add_read_occurrences::<WORDS>(
                    &reverse,
                    true,
                    left,
                    right,
                    full_offset + offset,
                    &mut collect,
                )?;
            }
            sorted_occurrences.sort_unstable();
            for &(bucket, full_offset) in sorted_occurrences.iter() {
                emit(bucket, full_offset)?;
            }
        } else {
            add_read_occurrences::<WORDS>(&edge, false, left, right, full_offset + offset, emit)?;
            if edge != reverse {
                add_read_occurrences::<WORDS>(
                    &reverse,
                    true,
                    left,
                    right,
                    full_offset + offset,
                    emit,
                )?;
            }
        }
    }
    Ok(())
}

fn edge_tip_sequence(edge: &[u8], k: usize) -> &[u8] {
    if k == 1 { &edge[2..] } else { &edge[2..=k] }
}

fn read_edge_bucket<const WORDS: usize>(
    key: &Kmer<WORDS>,
    edge: &[u8],
    edge_type: usize,
    reverse_strand: bool,
) -> usize {
    if edge.len() != 2 {
        return (key.words()[0] >> 48) as usize;
    }
    let base = match (edge_type, reverse_strand) {
        (0, false) | (2, true) => edge[0],
        (1, _) => edge[1],
        (0, true) | (2, false) => edge.get(2).copied().unwrap_or(0),
        _ => unreachable!(),
    };
    usize::from(base) << 14
}

fn add_read_occurrences<const WORDS: usize>(
    edge: &[u8],
    reverse_strand: bool,
    left: bool,
    right: bool,
    absolute_offset: usize,
    emit: &mut dyn FnMut(usize, i64) -> Result<(), String>,
) -> Result<(), String> {
    let k = edge.len() - 1;
    let strand = usize::from(reverse_strand);
    let mut write = |sequence: &[u8], edge_type: usize| -> Result<(), String> {
        let key = Kmer::<WORDS>::from_ascii(sequence);
        let bucket = read_edge_bucket(&key, edge, edge_type, reverse_strand);
        emit(
            bucket,
            ((absolute_offset << 3) | (edge_type << 1) | strand) as i64,
        )
    };
    if left {
        if reverse_strand {
            write(edge_tip_sequence(edge, k), 0)?;
        } else {
            write(&edge[..k - 1], 0)?;
        }
    }
    write(&edge[1..k], 1)?;
    if right {
        if reverse_strand {
            write(&edge[..k - 1], 2)?;
        } else {
            write(edge_tip_sequence(edge, k), 2)?;
        }
    }
    Ok(())
}

fn read_bwt_item<const WORDS: usize>(
    edge: &[u8],
    reverse_strand: u8,
    edge_type: u8,
) -> (Kmer<WORDS>, BwtRow) {
    let k = edge.len() - 1;
    let reverse_strand = reverse_strand != 0;
    let (sequence, row) = match (edge_type, reverse_strand) {
        (1, _) => (
            &edge[1..k],
            BwtRow {
                a: edge[k],
                b: edge[0],
                multiplicity: 0,
            },
        ),
        (0, false) | (2, true) => (
            &edge[..k - 1],
            BwtRow {
                a: edge[k - 1],
                b: SENTINEL,
                multiplicity: 0,
            },
        ),
        (0, true) | (2, false) => (
            edge_tip_sequence(edge, k),
            BwtRow {
                a: SENTINEL,
                b: edge[1],
                multiplicity: 0,
            },
        ),
        _ => unreachable!(),
    };
    (Kmer::from_ascii(sequence), row)
}

fn validate(options: &Read2SdbgOptions) -> Result<(), String> {
    if options.read_lib_file.as_os_str().is_empty() {
        return Err("No input file!".to_string());
    }
    if options.host_mem == 0.0 {
        return Err("Please specify the host memory!".to_string());
    }
    if options.k == 0 || options.k > MAX_K {
        return Err(format!("kmer size must be in 1..={MAX_K}"));
    }
    if options.solid_threshold == 0 {
        return Err("minimum k-mer frequency must be positive".to_string());
    }
    if options.n_threads == 0 {
        return Err("thread count must be positive".to_string());
    }
    Ok(())
}

fn mercy_file_count(read_count: usize) -> usize {
    let mut files = 1;
    while files * 10_485_760 < read_count && files < 64 {
        files <<= 1;
    }
    files
}

fn create_mercy_files(prefix: &Path, count: usize) -> Result<(), String> {
    for file_id in 0..count {
        File::create(suffixed_path(prefix, &format!(".mercy_cand.{file_id}")))
            .map_err(|error| error.to_string())?;
    }
    Ok(())
}

fn collect_solid_edges_differential(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
    resident_input_bytes: usize,
) -> Result<(usize, usize, usize), String> {
    let num_mercy_files = mercy_file_count(reads.len());
    let mut mercy_files = Vec::with_capacity(num_mercy_files);
    for file_id in 0..num_mercy_files {
        let file = File::create(suffixed_path(
            &options.output_prefix,
            &format!(".mercy_cand.{file_id}"),
        ))
        .map_err(|error| error.to_string())?;
        mercy_files.push(BufWriter::new(file));
    }
    let mut multiplicity_counts = vec![0_u64; MAX_MULTIPLICITY as usize + 1];
    let mut solid_edges = 0_usize;
    let mut consume = |output: SolidBucketOutput| -> Result<(), String> {
        for (file_id, candidate) in output.candidates {
            mercy_files[file_id]
                .write_all(&candidate.to_le_bytes())
                .map_err(|error| error.to_string())?;
        }
        for (multiplicity, count) in output.multiplicities {
            multiplicity_counts[multiplicity] += count;
        }
        solid_edges += output.solid_edges;
        Ok(())
    };
    let stats = match options.k - 1 {
        0..=32 => run_packed_solid_engine::<1>(options, reads, pool, activity, &mut consume),
        33..=64 => run_packed_solid_engine::<2>(options, reads, pool, activity, &mut consume),
        65..=96 => run_packed_solid_engine::<3>(options, reads, pool, activity, &mut consume),
        97..=128 => run_packed_solid_engine::<4>(options, reads, pool, activity, &mut consume),
        129..=160 => run_packed_solid_engine::<5>(options, reads, pool, activity, &mut consume),
        161..=192 => run_packed_solid_engine::<6>(options, reads, pool, activity, &mut consume),
        193..=224 => run_packed_solid_engine::<7>(options, reads, pool, activity, &mut consume),
        225..=256 => run_packed_solid_engine::<8>(options, reads, pool, activity, &mut consume),
        _ => unreachable!(),
    }?;
    for file in &mut mercy_files {
        file.flush().map_err(|error| error.to_string())?;
    }
    let counting = File::create(suffixed_path(&options.output_prefix, ".counting"))
        .map_err(|error| error.to_string())?;
    let mut counting = BufWriter::new(counting);
    for multiplicity in 1..=MAX_MULTIPLICITY as usize {
        writeln!(
            counting,
            "{multiplicity} {}",
            multiplicity_counts[multiplicity]
        )
        .map_err(|error| error.to_string())?;
    }
    counting.flush().map_err(|error| error.to_string())?;
    let estimated_peak = resident_input_bytes
        + sorting_overhead(options.n_threads)
        + stats.sort_working_bytes as usize;
    Ok((solid_edges, stats.lv1_iterations, estimated_peak))
}

fn run_packed_solid_engine<const WORDS: usize>(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
    consume: &mut (dyn FnMut(SolidBucketOutput) -> Result<(), String> + Send),
) -> Result<EngineStats, String> {
    let engine = ReadSolidEngine::<WORDS> {
        options,
        reads,
        activity,
    };
    run_engine_with_consumer(
        &engine,
        pool,
        options.host_mem as u64,
        options.mem_flag,
        options.n_threads,
        consume,
    )
}

fn process_solid_group_differential(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    mut rows: Vec<ReadRow>,
    num_mercy_files: usize,
) -> Result<SolidBucketOutput, String> {
    let mut output = SolidBucketOutput::default();
    rows.sort_by_key(|row| (row.head, row.tail));
    let mut count_previous_head = [[0_u64; 5]; 5];
    let mut count_tail_next = [[0_u64; 5]; 5];
    let mut count_head_tail = [[0_u64; 5]; 5];
    let first_previous = rows[0].previous;
    let first_next = rows[0].next;
    for row in &rows {
        count_previous_head[first_previous as usize][row.head as usize] += 1;
        count_tail_next[row.tail as usize][first_next as usize] += 1;
        count_head_tail[row.head as usize][row.tail as usize] += 1;
    }
    let mut has_in = 0_u8;
    let mut has_out = 0_u8;
    let mut left_has_out = 0_u8;
    let mut right_has_in = 0_u8;
    for base in 0..4 {
        for other in 0..4 {
            has_in |= u8::from(count_previous_head[other][base] >= options.solid_threshold as u64)
                << base;
            has_out |=
                u8::from(count_tail_next[base][other] >= options.solid_threshold as u64) << base;
            if count_head_tail[base][other] >= options.solid_threshold as u64 {
                left_has_out |= 1 << base;
                right_has_in |= 1 << other;
            }
        }
    }

    let mut start = 0;
    while start < rows.len() {
        let head = rows[start].head;
        let tail = rows[start].tail;
        let mut end = start + 1;
        while end < rows.len() && rows[end].head == head && rows[end].tail == tail {
            end += 1;
        }
        let count = end - start;
        if head != SENTINEL && tail != SENTINEL {
            let clipped = count.min(MAX_MULTIPLICITY as usize);
            output.multiplicities.push((clipped, 1));
        }
        let is_solid_edge =
            head != SENTINEL && tail != SENTINEL && count >= options.solid_threshold as usize;
        if is_solid_edge {
            output.solid_edges += 1;
        }
        for row in &rows[start..end] {
            let full_offset = reads.full_offset(row.read_id);
            let left_offset =
                full_offset as i64 + row.offset as i64 - if row.strand == 0 { 1 } else { 0 };
            let right_offset =
                full_offset as i64 + row.offset as i64 - if row.strand == 0 { 0 } else { 1 };
            if is_solid_edge {
                reads.solid.set(full_offset + row.offset - 1);
                if has_in & (1 << head) == 0 {
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        left_offset,
                        1 + row.strand,
                    )?;
                }
                if has_out & (1 << tail) == 0 {
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        right_offset,
                        2 - row.strand,
                    )?;
                }
                continue;
            }

            if head != SENTINEL {
                if left_has_out & (1 << head) != 0 {
                    let kind = if has_in & (1 << head) != 0 {
                        0
                    } else {
                        1 + row.strand
                    };
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        left_offset,
                        kind,
                    )?;
                } else if has_in & (1 << head) != 0 {
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        left_offset,
                        2 - row.strand,
                    )?;
                }
            }
            if tail != SENTINEL {
                if right_has_in & (1 << tail) != 0 {
                    let kind = if has_out & (1 << tail) != 0 {
                        0
                    } else {
                        2 - row.strand
                    };
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        right_offset,
                        kind,
                    )?;
                } else if has_out & (1 << tail) != 0 {
                    push_mercy_candidate(
                        &mut output,
                        row.read_id & (num_mercy_files - 1),
                        right_offset,
                        1 + row.strand,
                    )?;
                }
            }
        }
        start = end;
    }
    Ok(output)
}

fn push_mercy_candidate(
    output: &mut SolidBucketOutput,
    file_id: usize,
    full_offset: i64,
    kind: u8,
) -> Result<(), String> {
    output
        .candidates
        .push((file_id, ((full_offset as u64) << 2) | u64::from(kind)));
    Ok(())
}

fn for_each_stage1_row_at<const WORDS: usize>(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    read_id: usize,
    mut callback: impl FnMut(Kmer<WORDS>, usize, ReadRow) -> Result<(), String>,
) -> Result<(), String> {
    let read_len = reads.read_len(read_id);
    if read_len < options.k + 1 {
        return Ok(());
    }
    let last = read_len - options.k + 1;
    for offset in 0..=last {
        let forward = (0..options.k - 1)
            .map(|index| reads.base(read_id, offset + index))
            .collect::<Vec<_>>();
        let reverse = reverse_complement(&forward);
        if offset == 0 || offset == last {
            let key = Kmer::<WORDS>::from_ascii(&forward);
            callback(
                key,
                (key.words()[0] >> 48) as usize,
                make_read_row(reads, read_id, offset, 0, options.k),
            )?;
            let key = Kmer::<WORDS>::from_ascii(&reverse);
            callback(
                key,
                (key.words()[0] >> 48) as usize,
                make_read_row(reads, read_id, offset, 1, options.k),
            )?;
            continue;
        }
        let forward = Kmer::<WORDS>::from_ascii(&forward);
        let reverse = Kmer::<WORDS>::from_ascii(&reverse);
        match forward.cmp(&reverse) {
            std::cmp::Ordering::Less => callback(
                forward,
                (forward.words()[0] >> 48) as usize,
                make_read_row(reads, read_id, offset, 0, options.k),
            )?,
            std::cmp::Ordering::Greater => callback(
                reverse,
                (reverse.words()[0] >> 48) as usize,
                make_read_row(reads, read_id, offset, 1, options.k),
            )?,
            std::cmp::Ordering::Equal => {
                let previous = reads.base(read_id, offset - 1);
                let next = reads.base(read_id, offset + options.k - 1);
                let strand = u8::from(previous > 3 - next);
                let key = if strand == 0 { forward } else { reverse };
                callback(
                    key,
                    (key.words()[0] >> 48) as usize,
                    make_read_row(reads, read_id, offset, strand, options.k),
                )?;
            }
        }
    }
    Ok(())
}

fn make_read_row(
    reads: &PackedReads,
    read_id: usize,
    offset: usize,
    strand: u8,
    k: usize,
) -> ReadRow {
    let head = if offset > 0 {
        reads.base(read_id, offset - 1)
    } else {
        SENTINEL
    };
    let previous = if offset > 1 {
        reads.base(read_id, offset - 2)
    } else {
        SENTINEL
    };
    let read_len = reads.read_len(read_id);
    let tail = if offset + k - 1 < read_len {
        reads.base(read_id, offset + k - 1)
    } else {
        SENTINEL
    };
    let next = if offset + k < read_len {
        reads.base(read_id, offset + k)
    } else {
        SENTINEL
    };
    if strand == 0 {
        ReadRow {
            head,
            tail,
            previous,
            next,
            read_id,
            offset,
            strand,
        }
    } else {
        ReadRow {
            head: complement(tail),
            tail: complement(head),
            previous: complement(next),
            next: complement(previous),
            read_id,
            offset,
            strand,
        }
    }
}

fn complement(base: u8) -> u8 {
    if base == SENTINEL { SENTINEL } else { 3 - base }
}

fn add_mercy_edges(
    options: &Read2SdbgOptions,
    reads: &mut PackedReads,
) -> Result<(usize, usize), String> {
    let num_mercy_files = mercy_file_count(reads.len());
    let mut num_mercy = 0;
    let mut allocation_peak = 0;
    for file_id in 0..num_mercy_files {
        let path = suffixed_path(&options.output_prefix, &format!(".mercy_cand.{file_id}"));
        let mut file = File::open(path).map_err(|error| error.to_string())?;
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)
            .map_err(|error| error.to_string())?;
        if bytes.len() % 8 != 0 {
            return Err("truncated mercy candidate record".to_string());
        }
        let mut candidates = bytes
            .chunks_exact(8)
            .map(|record| u64::from_le_bytes(record.try_into().unwrap()))
            .collect::<Vec<_>>();
        kmsort(&mut candidates);
        let file_allocations = bytes.capacity() + candidates.capacity() * size_of::<u64>();
        allocation_peak = allocation_peak.max(file_allocations);
        let mut index = 0;
        while index < candidates.len() {
            let absolute = (candidates[index] >> 2) as usize;
            let read_id = reads.read_id_at(absolute);
            let read_len = reads.read_len(read_id);
            let full_offset = reads.full_offset(read_id);
            let mut end = index + 1;
            while end < candidates.len()
                && reads.read_id_at((candidates[end] >> 2) as usize) == read_id
            {
                end += 1;
            }
            let mut no_in = vec![false; read_len];
            let mut no_out = vec![false; read_len];
            let mut has_solid_kmer = vec![false; read_len];
            allocation_peak = allocation_peak.max(
                file_allocations
                    + (no_in.capacity() + no_out.capacity() + has_solid_kmer.capacity())
                        * size_of::<bool>(),
            );
            let mut first_zero_out = read_len + 1;
            let mut last_zero_in = None;
            for &candidate in &candidates[index..end] {
                let offset = (candidate >> 2) as usize - full_offset;
                match candidate & 3 {
                    2 => {
                        no_out[offset] = true;
                        first_zero_out = first_zero_out.min(offset);
                    }
                    1 => {
                        no_in[offset] = true;
                        last_zero_in =
                            Some(last_zero_in.map_or(offset, |value: usize| value.max(offset)));
                    }
                    _ => {}
                }
                has_solid_kmer[offset] = true;
            }
            index = end;
            if last_zero_in.is_none_or(|value| value < first_zero_out) {
                continue;
            }
            for position in 0..read_len.saturating_sub(options.k) {
                if reads.solid.get(full_offset + position) {
                    has_solid_kmer[position] = true;
                    has_solid_kmer[position + 1] = true;
                }
            }
            let mut last_no_out = None;
            for position in 0..=read_len - options.k {
                if no_in[position] {
                    if let Some(start) = last_no_out {
                        for value in start..position {
                            reads.solid.set(full_offset + value);
                        }
                        num_mercy += position - start;
                    }
                }
                if has_solid_kmer[position] {
                    last_no_out = None;
                }
                if no_out[position] {
                    last_no_out = Some(position);
                }
            }
        }
    }
    Ok((num_mercy, allocation_peak))
}

fn add_read_rows<const WORDS: usize>(
    edge: &[u8],
    reverse_strand: bool,
    left: bool,
    right: bool,
    callback: &mut impl FnMut(Kmer<WORDS>, usize, BwtRow) -> Result<(), String>,
) -> Result<(), String> {
    let k = edge.len() - 1;
    call_read_row::<WORDS>(
        &edge[1..k],
        edge,
        1,
        reverse_strand,
        BwtRow {
            a: edge[k],
            b: edge[0],
            multiplicity: 0,
        },
        callback,
    )?;
    let dollar = || {
        (
            &edge[..k - 1],
            BwtRow {
                a: edge[k - 1],
                b: SENTINEL,
                multiplicity: 0,
            },
        )
    };
    let tip = || {
        (
            edge_tip_sequence(edge, k),
            BwtRow {
                a: SENTINEL,
                b: edge[1],
                multiplicity: 0,
            },
        )
    };
    if left {
        let (s, row) = if reverse_strand { tip() } else { dollar() };
        call_read_row::<WORDS>(s, edge, 0, reverse_strand, row, callback)?;
    }
    if right {
        let (s, row) = if reverse_strand { dollar() } else { tip() };
        call_read_row::<WORDS>(s, edge, 2, reverse_strand, row, callback)?;
    }
    Ok(())
}

fn call_read_row<const WORDS: usize>(
    sequence: &[u8],
    edge: &[u8],
    edge_type: usize,
    reverse_strand: bool,
    row: BwtRow,
    callback: &mut impl FnMut(Kmer<WORDS>, usize, BwtRow) -> Result<(), String>,
) -> Result<(), String> {
    let key = Kmer::<WORDS>::from_ascii(sequence);
    let bucket = read_edge_bucket(&key, edge, edge_type, reverse_strand);
    callback(key, bucket, row)
}
