use crate::MAX_K;
use crate::read_lib::{SequenceLib, SequenceLibCollection};
use crate::sdbg::{MAX_MULTIPLICITY, SdbgBucketRecord};
use crate::seq_to_sdbg::{
    BucketCountStats, BwtRow, NUM_BUCKETS, ParallelActivity, RowMultiplicity, SdbgBuildStats,
    SdbgWriter, bounded_bucket_batches, bucket_for, reverse_complement, suffixed_path,
};
use rayon::ThreadPool;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const SENTINEL: u8 = 4;
const READ_CHUNK: usize = 64;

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

#[derive(Clone, Debug)]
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
    words: Vec<u64>,
    len: usize,
}

impl BitVector {
    fn new(len: usize) -> Self {
        Self {
            words: vec![0; len.div_ceil(64)],
            len,
        }
    }

    fn get(&self, index: usize) -> bool {
        assert!(index < self.len);
        self.words[index / 64] & (1 << (index % 64)) != 0
    }

    fn set(&mut self, index: usize) {
        assert!(index < self.len);
        self.words[index / 64] |= 1 << (index % 64);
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
            collect_solid_edges(options, reads, pool, activity, resident_input_bytes)?;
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

    let bucket_sizes = parallel_read_bucket_sizes(options, &reads, &pool, &activity);
    let row_bytes = estimated_row_bytes::<BwtRow>(options.k);
    let memory_for_data = resident_input_bytes + sorting_overhead(options.n_threads);
    let batches = bounded_bucket_batches(
        &bucket_sizes,
        options.host_mem,
        options.mem_flag,
        options.n_threads,
        3 * row_bytes,
        memory_for_data,
    );
    let stage2_peak = resident_input_bytes
        + sorting_overhead(options.n_threads)
        + 3 * largest_batch(&batches, &bucket_sizes) * row_bytes;
    let mut writer = SdbgWriter::new(&options.output_prefix, options.k, options.n_threads)?;
    for batch in batches {
        let selected = selection_table(&batch);
        let groups = parallel_read_groups(options, &reads, &pool, &activity, &selected);
        writer.write_groups(groups, RowMultiplicity::GroupSize)?;
    }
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

fn sorting_overhead(n_threads: usize) -> usize {
    3 * NUM_BUCKETS * size_of::<usize>()
        + NUM_BUCKETS * size_of::<SdbgBucketRecord>()
        + n_threads.max(1) * 131_072
        + 65_536
}

fn estimated_row_bytes<T>(k: usize) -> usize {
    3 * size_of::<T>() + 3 * k + 768
}

fn largest_batch(batches: &[Vec<usize>], bucket_sizes: &[usize; NUM_BUCKETS]) -> usize {
    batches
        .iter()
        .map(|batch| batch.iter().map(|bucket| bucket_sizes[*bucket]).sum())
        .max()
        .unwrap_or(0)
}

fn selection_table(batch: &[usize]) -> [bool; NUM_BUCKETS] {
    let mut selected = [false; NUM_BUCKETS];
    for bucket in batch {
        selected[*bucket] = true;
    }
    selected
}

fn parallel_read_bucket_sizes(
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
            for_each_read_bwt_row_at(options, reads, read_id, |s, _| {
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

fn parallel_read_groups(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
    selected: &[bool; NUM_BUCKETS],
) -> BTreeMap<Vec<u8>, Vec<BwtRow>> {
    let mut groups = BTreeMap::<Vec<u8>, Vec<BwtRow>>::new();
    for chunk_start in (0..reads.len()).step_by(READ_CHUNK) {
        let end = (chunk_start + READ_CHUNK).min(reads.len());
        let partials = pool.install(|| {
            (chunk_start..end)
                .into_par_iter()
                .map(|read_id| {
                    let _active = activity.enter();
                    let mut local = Vec::new();
                    for_each_read_bwt_row_at(options, reads, read_id, |s, row| {
                        if selected[bucket_for(&s)] {
                            local.push((s, row));
                        }
                    });
                    local
                })
                .collect::<Vec<_>>()
        });
        for local in partials {
            for (s, row) in local {
                groups.entry(s).or_default().push(row);
            }
        }
    }
    groups
}

fn for_each_read_bwt_row_at(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    read_id: usize,
    mut callback: impl FnMut(Vec<u8>, BwtRow),
) {
    let read_len = reads.read_len(read_id);
    if read_len < options.k + 1 {
        return;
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
        add_read_rows(&edge, false, left, right, &mut callback);
        if edge != reverse {
            add_read_rows(&reverse, true, left, right, &mut callback);
        }
    }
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

fn collect_solid_edges(
    options: &Read2SdbgOptions,
    reads: &mut PackedReads,
    pool: &ThreadPool,
    activity: &ParallelActivity,
    resident_input_bytes: usize,
) -> Result<(usize, usize, usize), String> {
    let counts = (0..NUM_BUCKETS)
        .map(|_| AtomicUsize::new(0))
        .collect::<Vec<_>>();
    pool.install(|| {
        (0..reads.len()).into_par_iter().for_each(|read_id| {
            let _active = activity.enter();
            for_each_stage1_row_at(options, reads, read_id, |s, _| {
                counts[bucket_for(&s)].fetch_add(1, Ordering::Relaxed);
            });
        });
    });
    let mut bucket_sizes = [0_usize; NUM_BUCKETS];
    for (bucket, count) in counts.iter().enumerate() {
        bucket_sizes[bucket] = count.load(Ordering::Relaxed);
    }
    let row_bytes = estimated_row_bytes::<ReadRow>(options.k);
    let memory_for_data = resident_input_bytes + sorting_overhead(options.n_threads);
    let batches = bounded_bucket_batches(
        &bucket_sizes,
        options.host_mem,
        options.mem_flag,
        options.n_threads,
        3 * row_bytes,
        memory_for_data,
    );
    let memory_passes = batches.len();
    let estimated_peak = resident_input_bytes
        + sorting_overhead(options.n_threads)
        + 3 * largest_batch(&batches, &bucket_sizes) * row_bytes;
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
    let mut solid_edges = 0;

    for batch in batches {
        let selected = selection_table(&batch);
        let rank = batch
            .iter()
            .enumerate()
            .map(|(index, bucket)| (*bucket, index))
            .collect::<BTreeMap<_, _>>();
        let mut groups = BTreeMap::<Vec<u8>, Vec<ReadRow>>::new();
        for chunk_start in (0..reads.len()).step_by(READ_CHUNK) {
            let end = (chunk_start + READ_CHUNK).min(reads.len());
            let partials = pool.install(|| {
                (chunk_start..end)
                    .into_par_iter()
                    .map(|read_id| {
                        let _active = activity.enter();
                        let mut local = Vec::new();
                        for_each_stage1_row_at(options, reads, read_id, |s, row| {
                            if selected[bucket_for(&s)] {
                                local.push((s, row));
                            }
                        });
                        local
                    })
                    .collect::<Vec<_>>()
            });
            for local in partials {
                for (s, row) in local {
                    groups.entry(s).or_default().push(row);
                }
            }
        }
        let mut ranked = groups.into_iter().collect::<Vec<_>>();
        ranked.sort_unstable_by(|a, b| {
            rank[&bucket_for(&a.0)]
                .cmp(&rank[&bucket_for(&b.0)])
                .then(a.0.cmp(&b.0))
        });
        for (_, mut rows) in ranked {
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
                    has_in |= u8::from(
                        count_previous_head[other][base] >= options.solid_threshold as u64,
                    ) << base;
                    has_out |=
                        u8::from(count_tail_next[base][other] >= options.solid_threshold as u64)
                            << base;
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
                    multiplicity_counts[clipped] += 1;
                }
                let is_solid_edge = head != SENTINEL
                    && tail != SENTINEL
                    && count >= options.solid_threshold as usize;
                if is_solid_edge {
                    solid_edges += 1;
                }
                for row in &rows[start..end] {
                    let full_offset = reads.full_offset(row.read_id);
                    let left_offset = full_offset as i64 + row.offset as i64
                        - if row.strand == 0 { 1 } else { 0 };
                    let right_offset = full_offset as i64 + row.offset as i64
                        - if row.strand == 0 { 0 } else { 1 };
                    if is_solid_edge {
                        reads.solid.set(full_offset + row.offset - 1);
                        if has_in & (1 << head) == 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                left_offset,
                                1 + row.strand,
                            )?;
                        }
                        if has_out & (1 << tail) == 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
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
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                left_offset,
                                kind,
                            )?;
                        } else if has_in & (1 << head) != 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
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
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                right_offset,
                                kind,
                            )?;
                        } else if has_out & (1 << tail) != 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                right_offset,
                                1 + row.strand,
                            )?;
                        }
                    }
                }
                start = end;
            }
        }
    }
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
    Ok((solid_edges, memory_passes, estimated_peak))
}

fn for_each_stage1_row_at(
    options: &Read2SdbgOptions,
    reads: &PackedReads,
    read_id: usize,
    mut callback: impl FnMut(Vec<u8>, ReadRow),
) {
    let read_len = reads.read_len(read_id);
    if read_len < options.k + 1 {
        return;
    }
    let last = read_len - options.k + 1;
    for offset in 0..=last {
        let forward = (0..options.k - 1)
            .map(|index| reads.base(read_id, offset + index))
            .collect::<Vec<_>>();
        let reverse = reverse_complement(&forward);
        if offset == 0 || offset == last {
            callback(forward, make_read_row(reads, read_id, offset, 0, options.k));
            callback(reverse, make_read_row(reads, read_id, offset, 1, options.k));
            continue;
        }
        match forward.cmp(&reverse) {
            std::cmp::Ordering::Less => {
                callback(forward, make_read_row(reads, read_id, offset, 0, options.k))
            }
            std::cmp::Ordering::Greater => {
                callback(reverse, make_read_row(reads, read_id, offset, 1, options.k))
            }
            std::cmp::Ordering::Equal => {
                let previous = reads.base(read_id, offset - 1);
                let next = reads.base(read_id, offset + options.k - 1);
                let strand = u8::from(previous > 3 - next);
                let key = if strand == 0 { forward } else { reverse };
                callback(
                    key,
                    make_read_row(reads, read_id, offset, strand, options.k),
                );
            }
        }
    }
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

fn write_mercy_candidate(output: &mut dyn Write, full_offset: i64, kind: u8) -> Result<(), String> {
    let packed = ((full_offset as u64) << 2) | kind as u64;
    output
        .write_all(&packed.to_le_bytes())
        .map_err(|error| error.to_string())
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
        candidates.sort_unstable();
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

fn add_read_rows(
    edge: &[u8],
    reverse_strand: bool,
    left: bool,
    right: bool,
    callback: &mut impl FnMut(Vec<u8>, BwtRow),
) {
    let k = edge.len() - 1;
    callback(
        edge[1..k].to_vec(),
        BwtRow {
            a: edge[k],
            b: edge[0],
            multiplicity: 0,
        },
    );
    let dollar = || {
        (
            edge[..k - 1].to_vec(),
            BwtRow {
                a: edge[k - 1],
                b: SENTINEL,
                multiplicity: 0,
            },
        )
    };
    let tip = || {
        (
            edge[2..=k].to_vec(),
            BwtRow {
                a: SENTINEL,
                b: edge[1],
                multiplicity: 0,
            },
        )
    };
    if left {
        let (s, row) = if reverse_strand { tip() } else { dollar() };
        callback(s, row);
    }
    if right {
        let (s, row) = if reverse_strand { dollar() } else { tip() };
        callback(s, row);
    }
}
