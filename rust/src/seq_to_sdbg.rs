use crate::differential_sort::{
    DifferentialEngine, EngineStats, OffsetFetcher, extract_offset_items, run_engine_with_consumer,
    sort_offset_items,
};
use crate::io::{Input, finish_input};
use crate::read_lib::SequencePackage;
use crate::sdbg::{
    MAX_MULTIPLICITY, MAX_SMALL_MUL, SMALL_MUL_SENTINEL, SdbgBucketRecord, SdbgItem, SdbgMeta,
};
use crate::sequence::FastxReader;
use crate::{Kmer, MAX_K};
use rayon::ThreadPool;
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::HashSet;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

pub(crate) const NUM_BUCKETS: usize = 1 << 16;
const BASES_PER_WORD: usize = 16;
const SENTINEL: u8 = 4;

pub(crate) struct ParallelActivity {
    active: AtomicUsize,
    peak: AtomicUsize,
}

impl ParallelActivity {
    pub fn enter(&self) -> ParallelActivityGuard<'_> {
        let active = self.active.fetch_add(1, Ordering::Relaxed) + 1;
        self.peak.fetch_max(active, Ordering::Relaxed);
        ParallelActivityGuard { activity: self }
    }

    pub fn peak(&self) -> usize {
        self.peak.load(Ordering::Relaxed)
    }
}

impl Default for ParallelActivity {
    fn default() -> Self {
        Self {
            active: AtomicUsize::new(0),
            peak: AtomicUsize::new(0),
        }
    }
}

pub(crate) struct ParallelActivityGuard<'a> {
    activity: &'a ParallelActivity,
}

impl Drop for ParallelActivityGuard<'_> {
    fn drop(&mut self) {
        self.activity.active.fetch_sub(1, Ordering::Relaxed);
    }
}

pub(crate) fn indexed_map<T, F>(
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
    item_count: usize,
    operation: F,
) -> Result<Vec<T>, String>
where
    T: Send,
    F: Fn(usize) -> Result<T, String> + Sync + Send,
{
    let Some(pool) = pool else {
        return (0..item_count).map(operation).collect();
    };
    let worker_count = pool.current_num_threads();
    let partition_size = item_count.div_ceil(worker_count).max(1);
    let partitions = pool.install(|| {
        (0..worker_count)
            .into_par_iter()
            .map(|worker_id| {
                let _active = activity.enter();
                let start = (worker_id * partition_size).min(item_count);
                let end = (start + partition_size).min(item_count);
                (start..end).map(&operation).collect::<Result<Vec<_>, _>>()
            })
            .collect::<Vec<_>>()
    });
    let mut results = Vec::with_capacity(item_count);
    for partition in partitions {
        results.extend(partition?);
    }
    Ok(results)
}

#[derive(Clone, Debug)]
pub struct Seq2SdbgOptions {
    pub host_mem: f64,
    pub n_threads: usize,
    pub k: usize,
    pub k_from: usize,
    pub contig: PathBuf,
    pub bubble_seq: PathBuf,
    pub addi_contig: PathBuf,
    pub local_contig: PathBuf,
    pub input_prefix: PathBuf,
    pub output_prefix: PathBuf,
    pub mem_flag: i32,
    pub need_mercy: bool,
}

impl Default for Seq2SdbgOptions {
    fn default() -> Self {
        Self {
            host_mem: 0.0,
            n_threads: 0,
            k: 0,
            k_from: 0,
            contig: PathBuf::new(),
            bubble_seq: PathBuf::new(),
            addi_contig: PathBuf::new(),
            local_contig: PathBuf::new(),
            input_prefix: PathBuf::new(),
            output_prefix: PathBuf::new(),
            mem_flag: 1,
            need_mercy: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct SdbgBuildStats {
    pub item_count: usize,
    pub tip_count: usize,
    pub ones_in_last: usize,
    pub mercy_edges: usize,
    pub memory_passes: usize,
    pub parallel_workers: usize,
    pub resident_input_bytes: usize,
    pub estimated_peak_bytes: usize,
    pub auxiliary_lookup_bytes: usize,
    pub temp_files_remaining: usize,
    pub lv1_iterations: usize,
    pub differential_offsets: u64,
    pub large_differences: u64,
    pub sort_working_bytes: u64,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct BucketCountStats {
    pub bucket_sizes: Vec<usize>,
    pub parallel_workers: usize,
    pub resident_input_bytes: usize,
    pub estimated_peak_bytes: usize,
    pub auxiliary_lookup_bytes: usize,
}

#[derive(Clone, Debug)]
struct SequenceRecord {
    sequence: Vec<u8>,
    multiplicity: u16,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct BwtRow {
    pub a: u8,
    pub b: u8,
    pub multiplicity: u16,
}

struct PackedSequenceInput {
    package: SequencePackage,
    multiplicities: Vec<u16>,
}

impl PackedSequenceInput {
    fn from_records(records: Vec<SequenceRecord>) -> Self {
        let mut package = SequencePackage::new();
        package.reserve_sequences(records.len());
        package.reserve_bases(records.iter().map(|record| record.sequence.len()).sum());
        let mut multiplicities = Vec::with_capacity(records.len());
        for record in records {
            let length = record.sequence.len();
            let packed = pack_bases(&record.sequence, length.div_ceil(BASES_PER_WORD));
            package.append_compact_sequence(&packed, length);
            multiplicities.push(record.multiplicity);
        }
        package.build_index();
        Self {
            package,
            multiplicities,
        }
    }

    fn resident_bytes(&self) -> usize {
        self.package.allocated_bytes() + self.multiplicities.capacity() * size_of::<u16>()
    }

    fn base(&self, sequence_id: usize, index: usize, strand: u8) -> u8 {
        if strand == 0 {
            self.package.packed_base_at(sequence_id, index)
        } else {
            let length = self.package.sequence_length(sequence_id);
            3 - self.package.packed_base_at(sequence_id, length - 1 - index)
        }
    }

    fn key_at<const WORDS: usize>(
        &self,
        sequence_id: usize,
        offset: usize,
        length: usize,
        strand: u8,
    ) -> Kmer<WORDS> {
        let (words, start_offset) = self.package.sequence_words(sequence_id);
        let packed_offset = if strand == 0 {
            start_offset + offset
        } else {
            start_offset + self.package.sequence_length(sequence_id) - offset - length
        };
        let mut key = Kmer::from_packed_u32(words, packed_offset, length);
        if strand != 0 {
            key.reverse_complement(length);
        }
        key
    }

    fn extract_occurrence<const WORDS: usize>(
        &self,
        sequence_id: usize,
        absolute: usize,
        strand: u8,
        k: usize,
    ) -> (Kmer<WORDS>, BwtRow) {
        let (read_start, length, words, start_offset) = self.package.sequence_metadata(sequence_id);
        let offset = absolute - read_start;
        let key_len = k - 1;
        let packed_offset = if strand == 0 {
            start_offset + offset
        } else {
            start_offset + length - offset - key_len
        };
        let mut key = Kmer::from_packed_u32(words, packed_offset, key_len);
        if strand != 0 {
            key.reverse_complement(key_len);
        }
        let base = |index| {
            let source = if strand == 0 {
                index
            } else {
                length - 1 - index
            };
            let base = compact_base(words, start_offset + source);
            if strand == 0 { base } else { 3 - base }
        };
        let full = offset + k <= length;
        let a = if full { base(offset + k - 1) } else { SENTINEL };
        let b = if offset == 0 {
            SENTINEL
        } else {
            base(offset - 1)
        };
        let multiplicity = if offset > 0 && full {
            self.multiplicities[sequence_id]
        } else {
            0
        };
        (key, BwtRow { a, b, multiplicity })
    }

    fn scan_buckets<F>(&self, sequence_id: usize, k: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        let (base_offset, length, words, start_offset) =
            self.package.sequence_metadata(sequence_id);
        if length < k + 1 {
            return Ok(());
        }
        if k >= 9 {
            let mut forward =
                (Kmer::<1>::from_packed_u32(words, start_offset, 8).words()[0] >> 48) as usize;
            let mut reverse_key = Kmer::<1>::from_packed_u32(words, start_offset + length - 8, 8);
            reverse_key.reverse_complement(8);
            let mut reverse = (reverse_key.words()[0] >> 48) as usize;
            for offset in 0..=length - k + 1 {
                emit(forward, ((base_offset + offset) << 1) as i64)?;
                emit(reverse, (((base_offset + offset) << 1) | 1) as i64)?;
                if offset + k - 1 < length {
                    forward = ((forward << 2)
                        | usize::from(compact_base(words, start_offset + offset + 8)))
                        & (NUM_BUCKETS - 1);
                    reverse = ((reverse << 2)
                        | usize::from(3 - compact_base(words, start_offset + length - offset - 9)))
                        & (NUM_BUCKETS - 1);
                }
            }
            return Ok(());
        }

        let mut forward = self.key_at::<8>(sequence_id, 0, k - 1, 0);
        let mut reverse = self.key_at::<8>(sequence_id, 0, k - 1, 1);
        for offset in 0..=length - k + 1 {
            for strand in 0..2_u8 {
                let key = if strand == 0 { &forward } else { &reverse };
                emit(
                    (key.words()[0] >> 48) as usize,
                    (((base_offset + offset) << 1) | usize::from(strand)) as i64,
                )?;
            }
            if offset + k - 1 < length {
                forward.shift_append(self.base(sequence_id, offset + k - 1, 0), k - 1);
                reverse.shift_append(self.base(sequence_id, offset + k - 1, 1), k - 1);
            }
        }
        Ok(())
    }
}

pub(crate) struct SdbgBucketOutput {
    pub bucket: usize,
    pub items: Vec<OutputItem>,
}

pub(crate) fn sdbg_output_memory(output: &SdbgBucketOutput, words_per_tip_label: usize) -> u64 {
    (size_of::<SdbgBucketOutput>()
        + output.items.capacity() * size_of::<OutputItem>()
        + output.items.len() * words_per_tip_label * size_of::<u32>()) as u64
}

pub(crate) fn sdbg_output_memory_bound(item_count: u64, words_per_tip_label: usize) -> u64 {
    let per_item = 2 * size_of::<OutputItem>()
        + 2 * words_per_tip_label * size_of::<u32>()
        + size_of::<BwtRow>();
    size_of::<SdbgBucketOutput>() as u64 + item_count.saturating_mul(per_item as u64)
}

struct SequenceEngine<'a, const WORDS: usize> {
    input: &'a PackedSequenceInput,
    k: usize,
    activity: &'a ParallelActivity,
}

impl<const WORDS: usize> DifferentialEngine for SequenceEngine<'_, WORDS> {
    type Item = (Kmer<WORDS>, BwtRow);
    type Output = SdbgBucketOutput;

    fn num_sequences(&self) -> usize {
        self.input.package.seq_count()
    }

    fn memory_for_data(&self) -> u64 {
        self.input.resident_bytes() as u64
    }

    fn output_memory(&self, output: &Self::Output) -> u64 {
        sdbg_output_memory(output, self.k.div_ceil(BASES_PER_WORD))
    }

    fn output_memory_bound(&self, item_count: u64) -> u64 {
        sdbg_output_memory_bound(item_count, self.k.div_ceil(BASES_PER_WORD))
    }

    fn extraction_scratch_bytes(&self) -> u64 {
        (65_536 * size_of::<i64>()) as u64
    }

    fn encode_diff_base(&self, sequence_id: usize) -> i64 {
        (self.input.package.sequence_start(sequence_id) << 1) as i64
    }

    fn scan_sequence<F>(&self, sequence_id: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        self.input.scan_buckets(sequence_id, self.k, emit)
    }

    fn extract_bucket(
        &self,
        _bucket: usize,
        fetcher: &mut OffsetFetcher<'_>,
    ) -> Result<Vec<Self::Item>, String> {
        let mut items = extract_offset_items(fetcher, 65_536, |full_offset| {
            let absolute = (full_offset >> 1) as usize;
            let sequence_id = self.input.package.get_seq_id(absolute);
            let strand = (full_offset & 1) as u8;
            self.input
                .extract_occurrence::<WORDS>(sequence_id, absolute, strand, self.k)
        });
        sort_offset_items(&mut items, 65_536);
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
            let sequence = unpack_sequence_key(key, self.k - 1);
            let rows = items[start..end]
                .iter()
                .map(|item| item.1)
                .collect::<Vec<_>>();
            output.extend(prepare_output_items(
                &sequence,
                rows,
                self.k.div_ceil(BASES_PER_WORD),
                RowMultiplicity::Maximum,
            ));
            start = end;
        }
        Ok(SdbgBucketOutput {
            bucket,
            items: output,
        })
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum RowMultiplicity {
    GroupSize,
    Maximum,
}

#[derive(Clone, Debug)]
pub(crate) struct OutputItem {
    w: u8,
    last: u8,
    tip: bool,
    multiplicity: u16,
    tip_label: Vec<u32>,
}

pub fn run(options: &Seq2SdbgOptions) -> Result<SdbgBuildStats, String> {
    validate(options)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.n_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let activity = ParallelActivity::default();
    let (sequences, mercy_edges, auxiliary_lookup_bytes) =
        prepare_sequences(options, &pool, &activity)?;
    let input = PackedSequenceInput::from_records(sequences);
    let resident_input_bytes = input.resident_bytes();
    let mut writer = SdbgWriter::new(&options.output_prefix, options.k, options.n_threads)?;
    let engine_stats =
        stream_sequence_differential(&mut writer, &input, options, &pool, &activity)?;
    let mut stats = writer.finish()?;
    stats.mercy_edges = mercy_edges;
    stats.parallel_workers = stats.parallel_workers.max(activity.peak());
    stats.resident_input_bytes = resident_input_bytes;
    stats.estimated_peak_bytes = resident_input_bytes
        + auxiliary_lookup_bytes
        + sorting_overhead(options.n_threads)
        + engine_stats.sort_working_bytes as usize;
    stats.auxiliary_lookup_bytes = auxiliary_lookup_bytes;
    Ok(stats)
}

fn stream_sequence_differential(
    writer: &mut SdbgWriter,
    input: &PackedSequenceInput,
    options: &Seq2SdbgOptions,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<EngineStats, String> {
    match options.k - 1 {
        1..=32 => run_packed_sequence_engine::<1>(writer, input, options, pool, activity),
        33..=64 => run_packed_sequence_engine::<2>(writer, input, options, pool, activity),
        65..=96 => run_packed_sequence_engine::<3>(writer, input, options, pool, activity),
        97..=128 => run_packed_sequence_engine::<4>(writer, input, options, pool, activity),
        129..=160 => run_packed_sequence_engine::<5>(writer, input, options, pool, activity),
        161..=192 => run_packed_sequence_engine::<6>(writer, input, options, pool, activity),
        193..=224 => run_packed_sequence_engine::<7>(writer, input, options, pool, activity),
        225..=256 => run_packed_sequence_engine::<8>(writer, input, options, pool, activity),
        _ => unreachable!(),
    }
}

fn run_packed_sequence_engine<const WORDS: usize>(
    writer: &mut SdbgWriter,
    input: &PackedSequenceInput,
    options: &Seq2SdbgOptions,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<EngineStats, String> {
    let engine = SequenceEngine::<WORDS> {
        input,
        k: options.k,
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

pub fn count_sequence_buckets(options: &Seq2SdbgOptions) -> Result<BucketCountStats, String> {
    validate(options)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.n_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let activity = ParallelActivity::default();
    let (sequences, _, auxiliary_lookup_bytes) = prepare_sequences(options, &pool, &activity)?;
    let resident_input_bytes = sequence_resident_bytes(&sequences);
    let bucket_sizes = parallel_sequence_bucket_sizes(&sequences, options.k, &pool, &activity);
    Ok(BucketCountStats {
        bucket_sizes: bucket_sizes.to_vec(),
        parallel_workers: activity.peak(),
        resident_input_bytes,
        estimated_peak_bytes: resident_input_bytes
            + auxiliary_lookup_bytes
            + 3 * NUM_BUCKETS * size_of::<usize>()
            + options.n_threads.max(1) * 131_072
            + 65_536,
        auxiliary_lookup_bytes,
    })
}

fn prepare_sequences(
    options: &Seq2SdbgOptions,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<(Vec<SequenceRecord>, usize, usize), String> {
    let mut sequences = Vec::new();
    if !options.input_prefix.as_os_str().is_empty() {
        sequences = read_edges(&options.input_prefix)?;
    }
    let mut mercy_edges = 0;
    let mut auxiliary_lookup_bytes = 0;
    if options.need_mercy {
        let solid_edges = sequences
            .iter()
            .map(|record| record.sequence.as_slice())
            .collect::<HashSet<_>>();
        auxiliary_lookup_bytes = solid_edges.len() * (size_of::<&[u8]>() + 64);
        let candidates = read_binary_sequences(&suffixed_path(&options.input_prefix, ".cand"))?;
        auxiliary_lookup_bytes += candidates.capacity() * size_of::<Vec<u8>>()
            + candidates
                .iter()
                .map(|candidate| candidate.capacity())
                .sum::<usize>();
        let max_candidate_len = candidates.iter().map(Vec::len).max().unwrap_or(0);
        auxiliary_lookup_bytes +=
            options.n_threads.max(1) * (2 * max_candidate_len + 4 * (options.k + 1) + 64);
        let additions = pool.install(|| {
            candidates
                .into_par_iter()
                .map(|candidate| {
                    let _active = activity.enter();
                    mercy_for_candidate(candidate, &solid_edges, options.k)
                })
                .collect::<Vec<_>>()
        });
        auxiliary_lookup_bytes += additions.capacity() * size_of::<Vec<SequenceRecord>>()
            + additions
                .iter()
                .map(|records| {
                    records.capacity() * size_of::<SequenceRecord>()
                        + records
                            .iter()
                            .map(|record| record.sequence.capacity())
                            .sum::<usize>()
                })
                .sum::<usize>();
        mercy_edges = additions.iter().map(Vec::len).sum();
        for mut addition in additions {
            sequences.append(&mut addition);
        }
    }

    if !options.contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.contig,
            options.k + 1,
            options.k_from,
            options.k,
            true,
        )?);
        if !options.bubble_seq.as_os_str().is_empty() {
            sequences.extend(read_contigs(
                &options.bubble_seq,
                options.k + 1,
                0,
                0,
                true,
            )?);
        }
    }
    if !options.addi_contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.addi_contig,
            options.k + 1,
            0,
            0,
            true,
        )?);
    }
    if !options.local_contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.local_contig,
            options.k + 1,
            0,
            0,
            true,
        )?);
    }
    Ok((sequences, mercy_edges, auxiliary_lookup_bytes))
}

fn sequence_resident_bytes(sequences: &Vec<SequenceRecord>) -> usize {
    sequences.capacity() * size_of::<SequenceRecord>()
        + sequences
            .iter()
            .map(|record| record.sequence.capacity())
            .sum::<usize>()
}

fn mercy_for_candidate(
    candidate: Vec<u8>,
    solid_edges: &HashSet<&[u8]>,
    k: usize,
) -> Vec<SequenceRecord> {
    let mut additions = Vec::new();
    if candidate.len() < k + 2 {
        return additions;
    }
    let mut has_in = vec![false; candidate.len()];
    let mut has_out = vec![false; candidate.len()];
    for offset in 0..=candidate.len() - k {
        let kmer = &candidate[offset..offset + k];
        for base in 0..4 {
            let mut incoming = Vec::with_capacity(k + 1);
            incoming.push(base);
            incoming.extend_from_slice(kmer);
            has_in[offset] |= contains_edge(solid_edges, &incoming);
            let mut outgoing = Vec::with_capacity(k + 1);
            outgoing.extend_from_slice(kmer);
            outgoing.push(base);
            has_out[offset] |= contains_edge(solid_edges, &outgoing);
        }
    }
    let mut last_no_out = None;
    for offset in 0..=candidate.len() - k {
        match (has_in[offset], has_out[offset]) {
            (true, false) => last_no_out = Some(offset),
            (false, true) => {
                if let Some(start) = last_no_out.take() {
                    for position in start..offset {
                        additions.push(SequenceRecord {
                            sequence: candidate[position..position + k + 1].to_vec(),
                            multiplicity: 1,
                        });
                    }
                }
            }
            (true, true) => last_no_out = None,
            (false, false) => {}
        }
    }
    additions
}

fn parallel_sequence_bucket_sizes(
    sequences: &[SequenceRecord],
    k: usize,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> [usize; NUM_BUCKETS] {
    match k - 1 {
        1..=32 => parallel_packed_sequence_bucket_sizes::<1>(sequences, k, pool, activity),
        33..=64 => parallel_packed_sequence_bucket_sizes::<2>(sequences, k, pool, activity),
        65..=96 => parallel_packed_sequence_bucket_sizes::<3>(sequences, k, pool, activity),
        97..=128 => parallel_packed_sequence_bucket_sizes::<4>(sequences, k, pool, activity),
        129..=160 => parallel_packed_sequence_bucket_sizes::<5>(sequences, k, pool, activity),
        161..=192 => parallel_packed_sequence_bucket_sizes::<6>(sequences, k, pool, activity),
        193..=224 => parallel_packed_sequence_bucket_sizes::<7>(sequences, k, pool, activity),
        225..=256 => parallel_packed_sequence_bucket_sizes::<8>(sequences, k, pool, activity),
        _ => parallel_generic_sequence_bucket_sizes(sequences, k, pool, activity),
    }
}

fn parallel_generic_sequence_bucket_sizes(
    sequences: &[SequenceRecord],
    k: usize,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> [usize; NUM_BUCKETS] {
    let counts = (0..NUM_BUCKETS)
        .map(|_| AtomicUsize::new(0))
        .collect::<Vec<_>>();
    pool.install(|| {
        (0..sequences.len())
            .into_par_iter()
            .for_each(|sequence_id| {
                let _active = activity.enter();
                for_each_sequence_row_at(sequences, sequence_id, k, |s, _| {
                    counts[bucket_for(&s)].fetch_add(1, Ordering::Relaxed);
                });
            });
    });
    let mut sizes = [0_usize; NUM_BUCKETS];
    for (bucket, count) in counts.iter().enumerate() {
        sizes[bucket] = count.load(Ordering::Relaxed);
    }
    sizes
}

fn parallel_packed_sequence_bucket_sizes<const WORDS: usize>(
    sequences: &[SequenceRecord],
    k: usize,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> [usize; NUM_BUCKETS] {
    let counts = (0..NUM_BUCKETS)
        .map(|_| AtomicUsize::new(0))
        .collect::<Vec<_>>();
    pool.install(|| {
        (0..sequences.len())
            .into_par_iter()
            .for_each(|sequence_id| {
                let _active = activity.enter();
                for_each_packed_sequence_row_at::<WORDS>(
                    sequences,
                    sequence_id,
                    k,
                    |_, bucket, _| {
                        counts[bucket].fetch_add(1, Ordering::Relaxed);
                        Ok(())
                    },
                )
                .expect("row counting callback failed");
            });
    });
    let mut sizes = [0_usize; NUM_BUCKETS];
    for (bucket, count) in counts.iter().enumerate() {
        sizes[bucket] = count.load(Ordering::Relaxed);
    }
    sizes
}

fn for_each_packed_sequence_row_at<const WORDS: usize>(
    sequences: &[SequenceRecord],
    sequence_id: usize,
    k: usize,
    mut callback: impl FnMut(Kmer<WORDS>, usize, BwtRow) -> Result<(), String>,
) -> Result<(), String> {
    let record = &sequences[sequence_id];
    if record.sequence.len() < k + 1 {
        return Ok(());
    }
    let reverse = reverse_complement(&record.sequence);
    for orientation in [&record.sequence, &reverse] {
        let mut key = Kmer::<WORDS>::from_ascii(&orientation[..k - 1]);
        for offset in 0..=orientation.len() - k + 1 {
            let full = offset + k <= orientation.len();
            let a = if full {
                orientation[offset + k - 1]
            } else {
                SENTINEL
            };
            let b = if offset == 0 {
                SENTINEL
            } else {
                orientation[offset - 1]
            };
            let multiplicity = if offset > 0 && full {
                record.multiplicity
            } else {
                0
            };
            let bucket = (key.words()[0] >> 48) as usize;
            callback(key, bucket, BwtRow { a, b, multiplicity })?;
            if offset + k - 1 < orientation.len() {
                key.shift_append(orientation[offset + k - 1], k - 1);
            }
        }
    }
    Ok(())
}

pub(crate) fn unpack_sequence_key<const WORDS: usize>(key: Kmer<WORDS>, len: usize) -> Vec<u8> {
    (0..len).map(|index| key.base_at(index)).collect()
}

fn sorting_overhead(n_threads: usize) -> usize {
    3 * NUM_BUCKETS * size_of::<usize>()
        + NUM_BUCKETS * size_of::<SdbgBucketRecord>()
        + crate::differential_sort::metadata_bytes(n_threads)
        + n_threads.max(1) * 131_072
        + 65_536
}

fn validate(options: &Seq2SdbgOptions) -> Result<(), String> {
    if options.input_prefix.as_os_str().is_empty()
        && options.contig.as_os_str().is_empty()
        && options.addi_contig.as_os_str().is_empty()
    {
        return Err("No input files!".to_string());
    }
    if options.k < 9 {
        return Err("kmer size must be >= 9!".to_string());
    }
    if options.k > MAX_K {
        return Err(format!("kmer size must be in 9..={MAX_K}"));
    }
    if options.host_mem == 0.0 {
        return Err("Please specify the host memory!".to_string());
    }
    if options.need_mercy && options.input_prefix.as_os_str().is_empty() {
        return Err("Mercy edge generation requires --input_prefix".to_string());
    }
    Ok(())
}

fn for_each_sequence_row_at(
    sequences: &[SequenceRecord],
    sequence_id: usize,
    k: usize,
    mut callback: impl FnMut(Vec<u8>, BwtRow),
) {
    let record = &sequences[sequence_id];
    if record.sequence.len() < k + 1 {
        return;
    }
    let reverse = reverse_complement(&record.sequence);
    for orientation in [&record.sequence, &reverse] {
        for offset in 0..=orientation.len() - k + 1 {
            let full = offset + k <= orientation.len();
            let s = orientation[offset..offset + k - 1].to_vec();
            let a = if full {
                orientation[offset + k - 1]
            } else {
                SENTINEL
            };
            let b = if offset == 0 {
                SENTINEL
            } else {
                orientation[offset - 1]
            };
            let multiplicity = if offset > 0 && full {
                record.multiplicity
            } else {
                0
            };
            callback(s, BwtRow { a, b, multiplicity });
        }
    }
}

fn read_edges(prefix: &Path) -> Result<Vec<SequenceRecord>, String> {
    let metadata = std::fs::read_to_string(suffixed_path(prefix, ".edges.info"))
        .map_err(|error| error.to_string())?;
    let mut tokens = metadata.split_whitespace();
    expect_token(&mut tokens, "kmer_size")?;
    let edge_k = parse_next(&mut tokens, "k-mer size")?;
    expect_token(&mut tokens, "words_per_edge")?;
    let words_per_edge: usize = parse_next(&mut tokens, "words per edge")?;
    expect_token(&mut tokens, "num_files")?;
    let num_files: usize = parse_next(&mut tokens, "number of files")?;
    expect_token(&mut tokens, "num_buckets")?;
    let num_buckets: usize = parse_next(&mut tokens, "number of buckets")?;
    expect_token(&mut tokens, "num_edges")?;
    let num_edges: usize = parse_next(&mut tokens, "number of edges")?;
    expect_token(&mut tokens, "is_sorted")?;
    let is_sorted: usize = parse_next(&mut tokens, "sorted flag")?;
    let mut buckets = Vec::with_capacity(num_buckets);
    for _ in 0..num_buckets {
        let bucket_id: usize = parse_next(&mut tokens, "bucket ID")?;
        let file_id: i64 = parse_next(&mut tokens, "file ID")?;
        let file_offset: u64 = parse_next(&mut tokens, "file offset")?;
        let total: usize = parse_next(&mut tokens, "bucket size")?;
        buckets.push((bucket_id, file_id, file_offset, total));
    }
    let mut records = Vec::with_capacity(num_edges);
    let mut words = vec![0_u32; words_per_edge];
    if is_sorted != 0 {
        for (_, file_id, file_offset, total) in buckets {
            if file_id < 0 {
                continue;
            }
            let file = File::open(suffixed_path(prefix, &format!(".edges.{file_id}")))
                .map_err(|error| error.to_string())?;
            let mut reader = BufReader::new(file);
            reader
                .seek(SeekFrom::Start(
                    file_offset * words_per_edge as u64 * size_of::<u32>() as u64,
                ))
                .map_err(|error| error.to_string())?;
            for _ in 0..total {
                records.push(read_edge(&mut reader, edge_k, &mut words)?);
            }
        }
    } else {
        if num_files == 0 && num_edges > 0 {
            return Err("unordered edge metadata has no input file".to_string());
        }
        if num_edges > 0 {
            let file =
                File::open(suffixed_path(prefix, ".edges.0")).map_err(|error| error.to_string())?;
            let mut reader = BufReader::new(file);
            for _ in 0..num_edges {
                records.push(read_edge(&mut reader, edge_k, &mut words)?);
            }
        }
    }
    Ok(records)
}

fn read_edge(
    reader: &mut dyn Read,
    edge_k: usize,
    words: &mut [u32],
) -> Result<SequenceRecord, String> {
    for word in words.iter_mut() {
        let mut bytes = [0; 4];
        reader
            .read_exact(&mut bytes)
            .map_err(|error| format!("truncated edge record: {error}"))?;
        *word = u32::from_le_bytes(bytes);
    }
    let sequence = (0..edge_k + 1)
        .map(|index| compact_base(&words, index))
        .collect();
    let multiplicity = (words[words.len() - 1] & MAX_MULTIPLICITY as u32) as u16;
    Ok(SequenceRecord {
        sequence,
        multiplicity,
    })
}

pub(crate) fn read_binary_package(path: &Path) -> Result<SequencePackage, String> {
    let file = File::open(path).map_err(|error| error.to_string())?;
    let mut reader = BufReader::new(file);
    let mut package = SequencePackage::new();
    let mut words = Vec::new();
    loop {
        let mut length_bytes = [0; 4];
        match reader.read(&mut length_bytes[..1]) {
            Ok(0) => break,
            Ok(1) => {}
            Ok(_) => unreachable!(),
            Err(error) => return Err(error.to_string()),
        }
        reader
            .read_exact(&mut length_bytes[1..])
            .map_err(|error| format!("truncated binary sequence length: {error}"))?;
        let length = u32::from_le_bytes(length_bytes) as usize;
        words.clear();
        words.resize(length.div_ceil(BASES_PER_WORD), 0_u32);
        for word in &mut words {
            let mut bytes = [0; 4];
            reader
                .read_exact(&mut bytes)
                .map_err(|error| format!("truncated binary sequence: {error}"))?;
            *word = u32::from_le_bytes(bytes);
        }
        package.append_compact_sequence(&words, length);
    }
    package.build_index();
    Ok(package)
}

pub(crate) fn read_binary_sequences(path: &Path) -> Result<Vec<Vec<u8>>, String> {
    let file = File::open(path).map_err(|error| error.to_string())?;
    let mut reader = BufReader::new(file);
    let mut sequences = Vec::new();
    loop {
        let mut length_bytes = [0; 4];
        match reader.read(&mut length_bytes[..1]) {
            Ok(0) => break,
            Ok(1) => {}
            Ok(_) => unreachable!(),
            Err(error) => return Err(error.to_string()),
        }
        reader
            .read_exact(&mut length_bytes[1..])
            .map_err(|error| format!("truncated binary sequence length: {error}"))?;
        let length = u32::from_le_bytes(length_bytes) as usize;
        let mut words = vec![0; length.div_ceil(BASES_PER_WORD)];
        for word in &mut words {
            let mut bytes = [0; 4];
            reader
                .read_exact(&mut bytes)
                .map_err(|error| format!("truncated binary sequence: {error}"))?;
            *word = u32::from_le_bytes(bytes);
        }
        sequences.push(
            (0..length)
                .map(|index| compact_base(&words, index))
                .collect(),
        );
    }
    Ok(sequences)
}

fn read_contigs(
    path: &Path,
    min_len: usize,
    k_from: usize,
    k_to: usize,
    reverse: bool,
) -> Result<Vec<SequenceRecord>, String> {
    let mut input = Input::file(path)?;
    let result = read_contig_records(input.reader(), min_len, k_from, k_to, reverse);
    finish_input(input, result)
}

fn read_contig_records(
    reader: &mut dyn std::io::BufRead,
    min_len: usize,
    k_from: usize,
    k_to: usize,
    reverse: bool,
) -> Result<Vec<SequenceRecord>, String> {
    let mut fastx = FastxReader::new(reader);
    let mut records = Vec::new();
    while let Some(record) = fastx.next_record()? {
        if record.sequence.len() < min_len {
            continue;
        }
        let flag = record
            .comment
            .get(5)
            .and_then(|value| (*value as char).to_digit(10))
            .ok_or_else(|| "invalid contig flag".to_string())? as usize;
        let multiplicity_text = record
            .comment
            .get(13..)
            .and_then(|tail| tail.split(|byte| byte.is_ascii_whitespace()).next())
            .ok_or_else(|| "invalid contig multiplicity".to_string())?;
        let multiplicity = std::str::from_utf8(multiplicity_text)
            .map_err(|error| error.to_string())?
            .parse::<f64>()
            .map_err(|error| error.to_string())?;
        let mut sequence = record.sequence;
        if k_from < k_to && flag & 0x2 != 0 {
            if sequence.len() < k_to + 1 {
                continue;
            }
            let extension = sequence[k_from..k_to].to_vec();
            sequence.extend_from_slice(&extension);
        }
        let mut sequence = sequence
            .iter()
            .map(|base| match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' | b'N' | b'n' => 2,
                b'T' | b't' => 3,
                _ => 0,
            })
            .collect::<Vec<u8>>();
        if reverse {
            sequence.reverse();
        }
        records.push(SequenceRecord {
            sequence,
            multiplicity: (multiplicity + 0.5) as u16,
        });
    }
    Ok(records)
}

fn contains_edge(edges: &HashSet<&[u8]>, edge: &[u8]) -> bool {
    if edges.contains(edge) {
        return true;
    }
    edges.contains(reverse_complement(edge).as_slice())
}

fn expect_token<'a>(
    tokens: &mut impl Iterator<Item = &'a str>,
    expected: &str,
) -> Result<(), String> {
    match tokens.next() {
        Some(token) if token == expected => Ok(()),
        _ => Err(format!("invalid edge metadata: expected {expected}")),
    }
}

fn parse_next<'a, T: std::str::FromStr>(
    tokens: &mut impl Iterator<Item = &'a str>,
    name: &str,
) -> Result<T, String> {
    tokens
        .next()
        .ok_or_else(|| format!("truncated edge metadata: missing {name}"))?
        .parse()
        .map_err(|_| format!("invalid edge metadata {name}"))
}

pub(crate) fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence.iter().rev().map(|base| 3 - *base).collect()
}

#[inline(always)]
pub(crate) fn compact_base(words: &[u32], index: usize) -> u8 {
    let shift = 2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD);
    ((words[index / BASES_PER_WORD] >> shift) & 3) as u8
}

pub(crate) fn pack_bases(sequence: &[u8], words: usize) -> Vec<u32> {
    let mut packed = vec![0_u32; words];
    for (index, base) in sequence.iter().take(words * BASES_PER_WORD).enumerate() {
        packed[index / BASES_PER_WORD] |=
            (*base as u32) << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
    }
    packed
}

pub(crate) fn bucket_for(sequence: &[u8]) -> usize {
    let packed = pack_bases(sequence, 1);
    (packed[0] >> 16) as usize
}

pub(crate) struct SdbgWriter {
    files: Vec<BufWriter<File>>,
    offsets: Vec<usize>,
    records: Vec<SdbgBucketRecord>,
    prefix: PathBuf,
    k: usize,
    n_threads: usize,
    words_per_tip_label: usize,
    rank: usize,
    pub(crate) memory_passes: usize,
    activity: ParallelActivity,
    pub(crate) engine_stats: EngineStats,
    current_bucket: Option<(usize, SdbgBucketRecord)>,
}

impl SdbgWriter {
    pub fn new(prefix: &Path, k: usize, n_threads: usize) -> Result<Self, String> {
        if n_threads == 0 {
            return Err("thread count must be positive".to_string());
        }
        let mut files = Vec::with_capacity(n_threads);
        for file_id in 0..n_threads {
            let file = File::create(suffixed_path(prefix, &format!(".sdbg.{file_id}")))
                .map_err(|error| error.to_string())?;
            files.push(BufWriter::new(file));
        }
        Ok(Self {
            files,
            offsets: vec![0; n_threads],
            records: vec![SdbgBucketRecord::default(); NUM_BUCKETS],
            prefix: prefix.to_path_buf(),
            k,
            n_threads,
            words_per_tip_label: k.div_ceil(BASES_PER_WORD),
            rank: 0,
            memory_passes: 0,
            activity: ParallelActivity::default(),
            engine_stats: EngineStats::default(),
            current_bucket: None,
        })
    }

    pub(crate) fn begin_bucket(&mut self, bucket_id: usize) {
        debug_assert!(self.current_bucket.is_none());
        let file_id = self.rank % self.n_threads;
        self.rank += 1;
        self.current_bucket = Some((
            bucket_id,
            SdbgBucketRecord {
                file_id,
                bucket_id,
                starting_offset: self.offsets[file_id],
                ..Default::default()
            },
        ));
    }

    pub(crate) fn write_prepared_bucket(&mut self, bucket: SdbgBucketOutput) -> Result<(), String> {
        self.begin_bucket(bucket.bucket);
        for item in bucket.items {
            self.write_item(item)?;
        }
        self.finish_bucket();
        Ok(())
    }

    fn write_item(&mut self, item: OutputItem) -> Result<(), String> {
        let (_, record) = self.current_bucket.as_mut().expect("bucket not started");
        let file_id = record.file_id;
        record.num_items += 1;
        record.num_w[item.w as usize] += 1;
        record.ones_in_last += item.last as usize;
        let small_multiplicity = item.multiplicity.min(SMALL_MUL_SENTINEL as u16) as u8;
        let packed = SdbgItem::new(item.w, item.last, u8::from(item.tip), small_multiplicity);
        self.files[file_id]
            .write_all(&packed.to_le_bytes())
            .map_err(|error| error.to_string())?;
        self.offsets[file_id] += 2;
        if item.multiplicity > MAX_SMALL_MUL as u16 {
            self.files[file_id]
                .write_all(&item.multiplicity.to_le_bytes())
                .map_err(|error| error.to_string())?;
            self.offsets[file_id] += 2;
            record.num_large_mul += 1;
        }
        if item.tip {
            record.num_tips += 1;
            for word in item.tip_label {
                self.files[file_id]
                    .write_all(&word.to_le_bytes())
                    .map_err(|error| error.to_string())?;
                self.offsets[file_id] += 4;
            }
        }
        Ok(())
    }

    pub(crate) fn finish_bucket(&mut self) {
        let (bucket_id, record) = self.current_bucket.take().expect("bucket not started");
        if record.num_items > 0 {
            self.records[bucket_id] = record;
        }
    }

    pub fn finish(mut self) -> Result<SdbgBuildStats, String> {
        if self.current_bucket.is_some() {
            return Err("unfinished SdBG bucket".to_string());
        }
        for file in &mut self.files {
            file.flush().map_err(|error| error.to_string())?;
        }
        let meta = SdbgMeta::from_bucket_records(
            self.records,
            self.k as u32,
            self.words_per_tip_label as u32,
        );
        let stats = SdbgBuildStats {
            item_count: meta.item_count(),
            tip_count: meta.tip_count(),
            ones_in_last: meta.ones_in_last(),
            mercy_edges: 0,
            memory_passes: self.memory_passes,
            parallel_workers: self.activity.peak(),
            resident_input_bytes: 0,
            estimated_peak_bytes: 0,
            auxiliary_lookup_bytes: 0,
            temp_files_remaining: self.engine_stats.temp_files_remaining,
            lv1_iterations: self.engine_stats.lv1_iterations,
            differential_offsets: self.engine_stats.differential_offsets,
            large_differences: self.engine_stats.large_differences,
            sort_working_bytes: self.engine_stats.sort_working_bytes,
        };
        let info = File::create(suffixed_path(&self.prefix, ".sdbg_info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info);
        meta.serialize(&mut info)?;
        info.flush().map_err(|error| error.to_string())?;
        Ok(stats)
    }
}

pub(crate) fn prepare_output_items(
    sequence: &[u8],
    mut rows: Vec<BwtRow>,
    words_per_tip_label: usize,
    multiplicity_mode: RowMultiplicity,
) -> Vec<OutputItem> {
    rows.sort_unstable_by_key(|row| {
        (
            u8::from(row.a != SENTINEL),
            row.a,
            row.b,
            Reverse(row.multiplicity),
        )
    });
    postprocess_rows(sequence, &rows, words_per_tip_label, multiplicity_mode)
}

fn postprocess_rows(
    s: &[u8],
    rows: &[BwtRow],
    words_per_tip_label: usize,
    multiplicity_mode: RowMultiplicity,
) -> Vec<OutputItem> {
    let mut has_solid_a = 0_u8;
    let mut has_solid_b = 0_u8;
    let mut last_a = [0_usize; 4];
    for (index, row) in rows.iter().enumerate() {
        if row.a != SENTINEL && row.b != SENTINEL {
            has_solid_a |= 1 << row.a;
            has_solid_b |= 1 << row.b;
        }
        if row.a != SENTINEL && (row.b != SENTINEL || has_solid_a & (1 << row.a) == 0) {
            last_a[row.a as usize] = index;
        }
    }

    let mut output = Vec::new();
    let mut outputed_b = 0_u8;
    let mut start = 0;
    while start < rows.len() {
        let mut end = start + 1;
        while end < rows.len() && rows[end].a == rows[start].a && rows[end].b == rows[start].b {
            end += 1;
        }
        let row = rows[start];
        let mut skip = false;
        let mut tip = false;
        if row.a == SENTINEL {
            if has_solid_b & (1 << row.b) != 0 {
                skip = true;
            } else {
                tip = true;
            }
        }
        if row.b == SENTINEL && has_solid_a & (1 << row.a) != 0 {
            skip = true;
        }
        if !skip {
            let w = if row.b == SENTINEL {
                0
            } else if outputed_b & (1 << row.b) != 0 {
                row.b + 5
            } else {
                row.b + 1
            };
            let last = if row.a != SENTINEL && last_a[row.a as usize] == end - 1 {
                1
            } else {
                0
            };
            let multiplicity = match multiplicity_mode {
                RowMultiplicity::GroupSize => (end - start).min(MAX_MULTIPLICITY as usize) as u16,
                RowMultiplicity::Maximum => row.multiplicity,
            };
            outputed_b |= 1 << row.b;
            output.push(OutputItem {
                w,
                last,
                tip,
                multiplicity,
                tip_label: if tip {
                    let mut label = pack_bases(s, words_per_tip_label);
                    let k = s.len() + 1;
                    let words_per_substring = match multiplicity_mode {
                        RowMultiplicity::GroupSize => (2 * k + 4).div_ceil(32),
                        RowMultiplicity::Maximum => (2 * k + 20).div_ceil(32),
                    };
                    if words_per_substring == words_per_tip_label {
                        let last = label.last_mut().unwrap();
                        match multiplicity_mode {
                            RowMultiplicity::GroupSize => *last |= row.b as u32,
                            RowMultiplicity::Maximum => {
                                *last |= (row.b as u32) << 16;
                                *last |= (MAX_MULTIPLICITY - row.multiplicity) as u32;
                            }
                        }
                    }
                    label
                } else {
                    Vec::new()
                },
            });
        }
        start = end;
    }
    output
}

pub(crate) fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexed_map_executes_partitions_concurrently_on_distinct_threads() {
        use std::collections::HashSet;
        use std::sync::{Condvar, Mutex};
        use std::time::{Duration, Instant};

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let activity = ParallelActivity::default();
        let state = std::sync::Arc::new((
            Mutex::new(Vec::<std::thread::ThreadId>::new()),
            Condvar::new(),
        ));
        let shared = std::sync::Arc::clone(&state);
        let results = indexed_map(Some(&pool), &activity, 4, move |index| {
            let (lock, cvar) = &*shared;
            let mut ids = lock.lock().unwrap();
            ids.push(std::thread::current().id());
            cvar.notify_all();
            let deadline = Instant::now() + Duration::from_secs(10);
            while ids.len() < 4 {
                let remaining = deadline.saturating_duration_since(Instant::now());
                assert!(
                    !remaining.is_zero(),
                    "partitions did not overlap concurrently: got {} threads",
                    ids.len()
                );
                let (next_ids, timeout) = cvar.wait_timeout(ids, remaining).unwrap();
                ids = next_ids;
                assert!(
                    !timeout.timed_out() || ids.len() >= 4,
                    "timed out waiting for concurrent partitions"
                );
            }
            drop(ids);
            Ok(index)
        })
        .unwrap();
        assert_eq!(results, vec![0, 1, 2, 3]);
        assert_eq!(activity.peak(), 4);
        let (lock, _) = &*state;
        let ids = lock.lock().unwrap();
        let distinct: HashSet<_> = ids.iter().collect();
        assert_eq!(distinct.len(), 4);
    }

    #[test]
    fn packed_bucket_scan_matches_full_kmer_oracle() {
        let input = PackedSequenceInput::from_records(
            (0..4)
                .map(|sequence_id| SequenceRecord {
                    sequence: (0..300 + sequence_id)
                        .map(|index| ((index * 5 + sequence_id + index / 7) % 4) as u8)
                        .collect(),
                    multiplicity: 1,
                })
                .collect(),
        );
        for sequence_id in 0..input.package.seq_count() {
            for k in [3, 5, 7, 9, 21, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255] {
                let mut actual = Vec::new();
                input
                    .scan_buckets(sequence_id, k, &mut |bucket, offset| {
                        actual.push((bucket, offset));
                        Ok(())
                    })
                    .unwrap();
                let length = input.package.sequence_length(sequence_id);
                let base_offset = input.package.sequence_start(sequence_id);
                let mut expected = Vec::new();
                for offset in 0..=length - k + 1 {
                    for strand in 0..2_u8 {
                        let key = input.key_at::<8>(sequence_id, offset, k - 1, strand);
                        expected.push((
                            (key.words()[0] >> 48) as usize,
                            (((base_offset + offset) << 1) | usize::from(strand)) as i64,
                        ));
                    }
                }
                assert_eq!(actual, expected, "sequence={sequence_id} k={k}");
            }
        }
    }

    #[test]
    fn packed_sequence_keys_match_base_oracle_at_all_alignments() {
        let input = PackedSequenceInput::from_records(
            (0..4)
                .map(|sequence_id| SequenceRecord {
                    sequence: (0..300 + sequence_id)
                        .map(|index| ((index * 5 + sequence_id + index / 7) % 4) as u8)
                        .collect(),
                    multiplicity: 1,
                })
                .collect(),
        );
        for sequence_id in 0..input.package.seq_count() {
            for key_len in [1, 2, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255] {
                for offset in [0, 1, 7, 15, 16, 17, 31, 44] {
                    for strand in [0, 1] {
                        let expected = (0..key_len)
                            .map(|index| input.base(sequence_id, offset + index, strand))
                            .collect::<Vec<_>>();
                        let actual = unpack_sequence_key(
                            input.key_at::<8>(sequence_id, offset, key_len, strand),
                            key_len,
                        );
                        assert_eq!(
                            actual, expected,
                            "sequence={sequence_id} offset={offset} len={key_len} strand={strand}"
                        );
                    }
                }
            }
        }
    }
}
