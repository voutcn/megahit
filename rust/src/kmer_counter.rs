#[cfg(test)]
use crate::differential_sort::run_engine;
use crate::differential_sort::{
    DifferentialEngine, EngineStats, OffsetFetcher, extract_offset_items, run_engine_with_consumer,
    sort_offset_items,
};
use crate::kmsort::KmsortItem;
use crate::read_lib::{SequenceLibCollection, SequencePackage};
use crate::{Kmer, MAX_K, sdbg::MAX_MULTIPLICITY};
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};

const BASES_PER_WORD: usize = 16;
const NUM_BUCKETS: usize = 1 << 16;
const SENTINEL_BASE: u8 = 4;
const SENTINEL_OFFSET: u32 = u32::MAX;

#[derive(Clone, Debug)]
pub struct KmerCounterOptions {
    pub k: usize,
    pub solid_threshold: u32,
    pub host_mem: f64,
    pub n_threads: usize,
    pub read_lib_file: PathBuf,
    pub output_prefix: PathBuf,
    pub mem_flag: i32,
}

impl Default for KmerCounterOptions {
    fn default() -> Self {
        Self {
            k: 21,
            solid_threshold: 2,
            host_mem: 0.0,
            n_threads: 0,
            read_lib_file: PathBuf::new(),
            output_prefix: PathBuf::from("out"),
            mem_flag: 1,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct CountStats {
    pub candidate_reads: u64,
    pub reads_with_tips: u64,
    pub solid_edges: u64,
    pub lv1_iterations: usize,
    pub differential_offsets: u64,
    pub large_differences: u64,
    pub sort_working_bytes: u64,
    pub temp_files_remaining: usize,
}

#[derive(Clone, Copy, Debug)]
struct BucketInfo {
    file_id: i64,
    file_offset: u64,
    total_number: u64,
}

impl Default for BucketInfo {
    fn default() -> Self {
        Self {
            file_id: -1,
            file_offset: 0,
            total_number: 0,
        }
    }
}

trait CountKey: Copy + Ord + KmsortItem + Send + Sync + 'static {
    fn scan<F>(
        package: &SequencePackage,
        read_id: usize,
        edge_len: usize,
        emit: &mut F,
    ) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>;
    fn extract(
        package: &SequencePackage,
        read_id: usize,
        absolute: usize,
        strand: u8,
        edge_len: usize,
    ) -> (Self, u64);
    fn pack(self, k: usize, multiplicity: u16, buffer: &mut [u32; 17]) -> usize;
}

struct CountBucketOutput<K> {
    bucket: usize,
    solid_keys: Vec<(K, u16)>,
    multiplicities: Vec<usize>,
}

struct CountEngine<'a, K> {
    package: &'a SequencePackage,
    edge_len: usize,
    solid_threshold: u32,
    first_out: &'a [AtomicU32],
    last_in: &'a [AtomicU32],
    key: PhantomData<K>,
}

impl<K: CountKey> DifferentialEngine for CountEngine<'_, K> {
    type Item = (K, u64);
    type Output = CountBucketOutput<K>;

    fn num_sequences(&self) -> usize {
        self.package.seq_count()
    }

    fn memory_for_data(&self) -> u64 {
        (self.package.allocated_bytes() + self.package.seq_count() * 2 * size_of::<AtomicU32>())
            as u64
    }

    fn output_memory(&self, output: &Self::Output) -> u64 {
        (size_of::<CountBucketOutput<K>>()
            + output.solid_keys.capacity() * size_of::<(K, u16)>()
            + output.multiplicities.capacity() * size_of::<usize>()) as u64
    }

    fn output_memory_bound(&self, item_count: u64) -> u64 {
        let per_item = 2 * (size_of::<(K, u16)>() + size_of::<usize>());
        size_of::<CountBucketOutput<K>>() as u64 + item_count.saturating_mul(per_item as u64)
    }

    fn extraction_scratch_bytes(&self) -> u64 {
        (65_536 * size_of::<i64>()) as u64
    }

    fn encode_diff_base(&self, read_id: usize) -> i64 {
        (self.package.sequence_start(read_id) << 1) as i64
    }

    fn scan_sequence<F>(&self, read_id: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        K::scan(self.package, read_id, self.edge_len, emit)
    }

    fn extract_bucket(
        &self,
        _bucket: usize,
        fetcher: &mut OffsetFetcher<'_>,
    ) -> Result<Vec<Self::Item>, String> {
        let mut items = extract_offset_items(fetcher, 65_536, |full_offset| {
            let absolute = (full_offset >> 1) as usize;
            let read_id = self.package.get_seq_id(absolute);
            K::extract(
                self.package,
                read_id,
                absolute,
                (full_offset & 1) as u8,
                self.edge_len,
            )
        });
        sort_offset_items(&mut items, 65_536);
        Ok(items)
    }

    fn postprocess_bucket(
        &self,
        bucket: usize,
        items: Vec<Self::Item>,
    ) -> Result<Self::Output, String> {
        let mut output = CountBucketOutput {
            bucket,
            solid_keys: Vec::new(),
            multiplicities: Vec::new(),
        };
        let mut start = 0_usize;
        while start < items.len() {
            let key = items[start].0;
            let mut end = start + 1;
            while end < items.len() && items[end].0 == key {
                end += 1;
            }
            let occurrences = &items[start..end];
            let clipped = occurrences.len().min(MAX_MULTIPLICITY as usize);
            output.multiplicities.push(clipped);
            if occurrences.len() >= self.solid_threshold as usize {
                let mut previous = [0_u64; 5];
                let mut next = [0_u64; 5];
                for occurrence in occurrences {
                    previous[((occurrence.1 >> 3) & 7) as usize] += 1;
                    next[(occurrence.1 & 7) as usize] += 1;
                }
                let has_in = previous[..4]
                    .iter()
                    .any(|count| *count >= u64::from(self.solid_threshold));
                let has_out = next[..4]
                    .iter()
                    .any(|count| *count >= u64::from(self.solid_threshold));
                if !has_in || !has_out {
                    for occurrence in occurrences {
                        let full_offset = (occurrence.1 >> 7) as usize;
                        let read_id = self.package.get_seq_id(full_offset);
                        let offset = (full_offset - self.package.sequence_start(read_id)) as u32;
                        let strand = (occurrence.1 >> 6) & 1;
                        if (!has_in && strand == 0) || (!has_out && strand == 1) {
                            let mut current = self.last_in[read_id].load(Ordering::Relaxed);
                            while current == SENTINEL_OFFSET || current < offset {
                                match self.last_in[read_id].compare_exchange_weak(
                                    current,
                                    offset,
                                    Ordering::Relaxed,
                                    Ordering::Relaxed,
                                ) {
                                    Ok(_) => break,
                                    Err(actual) => current = actual,
                                }
                            }
                        }
                        if (!has_in && strand == 1) || (!has_out && strand == 0) {
                            self.first_out[read_id].fetch_min(offset + 1, Ordering::Relaxed);
                        }
                    }
                }
                output.solid_keys.push((key, clipped as u16));
            }
            start = end;
        }
        Ok(output)
    }
}

pub fn count(options: &KmerCounterOptions) -> Result<CountStats, String> {
    match options.k + 1 {
        1..=32 => count_with_key::<u64>(options),
        33..=64 => count_with_key::<Kmer<2>>(options),
        65..=96 => count_with_key::<Kmer<3>>(options),
        97..=128 => count_with_key::<Kmer<4>>(options),
        129..=160 => count_with_key::<Kmer<5>>(options),
        161..=192 => count_with_key::<Kmer<6>>(options),
        193..=224 => count_with_key::<Kmer<7>>(options),
        225..=256 => count_with_key::<Kmer<8>>(options),
        _ => Err(format!("kmer size must be in 1..={MAX_K}")),
    }
}

fn count_with_key<K: CountKey>(options: &KmerCounterOptions) -> Result<CountStats, String> {
    if !(1..=MAX_K).contains(&options.k) {
        return Err(format!("kmer size must be in 1..={MAX_K}"));
    }
    if options.solid_threshold == 0 {
        return Err("minimum k-mer frequency must be positive".to_string());
    }
    let num_threads = if options.n_threads == 0 {
        std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get()
    } else {
        options.n_threads
    };
    let collection = SequenceLibCollection::read(&options.read_lib_file)?;
    let package = &collection.package;
    if package.base_count() as u64 >= 1_u64 << 57 {
        return Err("read package is too large for packed k-mer offsets".to_string());
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let first_out = (0..package.seq_count())
        .map(|_| AtomicU32::new(SENTINEL_OFFSET))
        .collect::<Vec<_>>();
    let last_in = (0..package.seq_count())
        .map(|_| AtomicU32::new(SENTINEL_OFFSET))
        .collect::<Vec<_>>();
    let engine = CountEngine::<K> {
        package,
        edge_len: options.k + 1,
        solid_threshold: options.solid_threshold,
        first_out: &first_out,
        last_in: &last_in,
        key: PhantomData,
    };
    let mut sink = CountOutputSink::new(&options.output_prefix, num_threads, options.k)?;
    let engine_stats = run_engine_with_consumer(
        &engine,
        &pool,
        options.host_mem as u64,
        options.mem_flag,
        num_threads,
        &mut |output| sink.consume(output),
    )?;
    sink.finish(options, package, &first_out, &last_in, engine_stats)
}

struct CountOutputSink {
    k: usize,
    files: Vec<BufWriter<File>>,
    multiplicity_counts: Vec<u64>,
    solid_edges: u64,
    buckets: Vec<BucketInfo>,
    offsets: Vec<u64>,
}

impl CountOutputSink {
    fn new(prefix: &Path, num_threads: usize, k: usize) -> Result<Self, String> {
        let mut files = Vec::with_capacity(num_threads);
        for file_id in 0..num_threads {
            let file = File::create(suffixed_path(prefix, &format!(".edges.{file_id}")))
                .map_err(|error| error.to_string())?;
            files.push(BufWriter::new(file));
        }
        Ok(Self {
            k,
            files,
            multiplicity_counts: vec![0_u64; MAX_MULTIPLICITY as usize + 1],
            solid_edges: 0,
            buckets: vec![BucketInfo::default(); NUM_BUCKETS],
            offsets: vec![0; num_threads],
        })
    }

    fn consume<K: CountKey>(&mut self, output: CountBucketOutput<K>) -> Result<(), String> {
        for multiplicity in output.multiplicities {
            self.multiplicity_counts[multiplicity] += 1;
        }
        let file_id = output.bucket % self.files.len();
        let solid_count = output.solid_keys.len() as u64;
        if solid_count > 0 {
            let bucket = &mut self.buckets[output.bucket];
            if bucket.file_id < 0 {
                bucket.file_id = file_id as i64;
                bucket.file_offset = self.offsets[file_id];
            }
            bucket.total_number += solid_count;
            self.offsets[file_id] += solid_count;
        }
        let mut buffer = [0_u32; 17];
        for (key, multiplicity) in output.solid_keys {
            let words = key.pack(self.k, multiplicity, &mut buffer);
            for word in &buffer[..words] {
                self.files[file_id]
                    .write_all(&word.to_le_bytes())
                    .map_err(|error| error.to_string())?;
            }
            self.solid_edges += 1;
        }
        Ok(())
    }

    fn finish(
        mut self,
        options: &KmerCounterOptions,
        package: &SequencePackage,
        first_out: &[AtomicU32],
        last_in: &[AtomicU32],
        engine_stats: EngineStats,
    ) -> Result<CountStats, String> {
        for file in &mut self.files {
            file.flush().map_err(|error| error.to_string())?;
        }
        let num_threads = self.files.len();
        let buckets = self.buckets;
        let mut stats = CountStats {
            solid_edges: self.solid_edges,
            lv1_iterations: engine_stats.lv1_iterations,
            differential_offsets: engine_stats.differential_offsets,
            large_differences: engine_stats.large_differences,
            sort_working_bytes: engine_stats.sort_working_bytes,
            temp_files_remaining: engine_stats.temp_files_remaining,
            ..Default::default()
        };
        write_candidates(options, package, first_out, last_in, &mut stats)?;
        let counting_file = File::create(suffixed_path(&options.output_prefix, ".counting"))
            .map_err(|error| error.to_string())?;
        let mut counting = BufWriter::new(counting_file);
        for multiplicity in 1..=MAX_MULTIPLICITY as usize {
            writeln!(
                counting,
                "{multiplicity} {}",
                self.multiplicity_counts[multiplicity]
            )
            .map_err(|error| error.to_string())?;
        }
        counting.flush().map_err(|error| error.to_string())?;
        let info_file = File::create(suffixed_path(&options.output_prefix, ".edges.info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info_file);
        let words_per_edge = ((options.k + 1) * 2 + 16).div_ceil(32);
        writeln!(info, "kmer_size {}", options.k).map_err(|error| error.to_string())?;
        writeln!(info, "words_per_edge {words_per_edge}").map_err(|error| error.to_string())?;
        writeln!(info, "num_files {num_threads}").map_err(|error| error.to_string())?;
        writeln!(info, "num_buckets {NUM_BUCKETS}").map_err(|error| error.to_string())?;
        writeln!(info, "num_edges {}", stats.solid_edges).map_err(|error| error.to_string())?;
        writeln!(info, "is_sorted 1").map_err(|error| error.to_string())?;
        for (bucket_id, bucket) in buckets.iter().enumerate() {
            writeln!(
                info,
                "{bucket_id} {} {} {}",
                bucket.file_id, bucket.file_offset, bucket.total_number
            )
            .map_err(|error| error.to_string())?;
        }
        info.flush().map_err(|error| error.to_string())?;
        Ok(stats)
    }
}

fn write_candidates(
    options: &KmerCounterOptions,
    package: &SequencePackage,
    first_out: &[AtomicU32],
    last_in: &[AtomicU32],
    stats: &mut CountStats,
) -> Result<(), String> {
    let candidate_file = File::create(suffixed_path(&options.output_prefix, ".cand"))
        .map_err(|error| error.to_string())?;
    let mut candidates = BufWriter::new(candidate_file);
    for read_id in 0..package.seq_count() {
        let first = first_out[read_id].load(Ordering::Relaxed);
        let last = last_in[read_id].load(Ordering::Relaxed);
        if first == SENTINEL_OFFSET || last == SENTINEL_OFFSET {
            continue;
        }
        stats.reads_with_tips += 1;
        if last > first {
            stats.candidate_reads += 1;
            let length = u32::try_from(package.sequence_length(read_id))
                .map_err(|_| "read is too long for a candidate record".to_string())?;
            candidates
                .write_all(&length.to_le_bytes())
                .map_err(|error| error.to_string())?;
            for word in fetch_reversed_sequence(package, read_id) {
                candidates
                    .write_all(&word.to_le_bytes())
                    .map_err(|error| error.to_string())?;
            }
        }
    }
    candidates.flush().map_err(|error| error.to_string())
}

impl CountKey for u64 {
    fn scan<F>(
        package: &SequencePackage,
        read_id: usize,
        edge_len: usize,
        emit: &mut F,
    ) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        let (base_offset, read_len, words, start_offset) = package.sequence_metadata(read_id);
        if read_len < edge_len {
            return Ok(());
        }
        let base_at = |index| base_at_packed(words, start_offset + read_len - 1 - index);
        let shift_append = 64 - 2 * edge_len;
        let kmer_mask = if edge_len == 32 {
            u64::MAX
        } else {
            u64::MAX << shift_append
        };
        let (mut forward, mut reverse) =
            load_reversed_u64(words, start_offset + read_len - edge_len, edge_len);
        for offset in 0..=read_len - edge_len {
            let use_reverse = reverse < forward;
            let key = if use_reverse { reverse } else { forward };
            emit(
                (key >> 48) as usize,
                (((base_offset + offset) << 1) | usize::from(use_reverse)) as i64,
            )?;
            if offset + edge_len < read_len {
                let original_next = base_at(offset + edge_len);
                forward = (forward << 2) | (u64::from(original_next) << shift_append);
                reverse = ((reverse >> 2) | (u64::from(3 - original_next) << 62)) & kmer_mask;
            }
        }
        Ok(())
    }

    #[inline(always)]
    fn extract(
        package: &SequencePackage,
        read_id: usize,
        absolute: usize,
        strand: u8,
        edge_len: usize,
    ) -> (Self, u64) {
        let (read_start, read_len, words, start_offset) = package.sequence_metadata(read_id);
        let offset = absolute - read_start;
        let base_at = |index| base_at_packed(words, start_offset + read_len - 1 - index);
        let key = load_oriented_u64(
            words,
            start_offset + read_len - offset - edge_len,
            edge_len,
            strand,
        );
        let use_reverse = strand != 0;
        let previous = if offset == 0 {
            SENTINEL_BASE
        } else {
            base_at(offset - 1)
        };
        let next = if offset + edge_len < read_len {
            base_at(offset + edge_len)
        } else {
            SENTINEL_BASE
        };
        let info = pack_occurrence_info(read_start, offset, use_reverse, previous, next);
        (key, info)
    }

    fn pack(self, k: usize, multiplicity: u16, buffer: &mut [u32; 17]) -> usize {
        let edge_len = k + 1;
        let words_per_edge = (edge_len * 2 + 16).div_ceil(32);
        buffer[..words_per_edge].fill(0);
        buffer[0] = (self >> 32) as u32;
        if words_per_edge > 1 {
            buffer[1] = self as u32;
        }
        buffer[words_per_edge - 1] |= u32::from(multiplicity);
        words_per_edge
    }
}

impl<const WORDS: usize> CountKey for Kmer<WORDS> {
    fn scan<F>(
        package: &SequencePackage,
        read_id: usize,
        edge_len: usize,
        emit: &mut F,
    ) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>,
    {
        let (base_offset, read_len, words, start_offset) = package.sequence_metadata(read_id);
        if read_len < edge_len {
            return Ok(());
        }
        let base_at = |index| base_at_packed(words, start_offset + read_len - 1 - index);
        let initial = (0..edge_len).map(base_at).collect::<Vec<_>>();
        let mut forward = Kmer::<WORDS>::from_ascii(&initial);
        let mut reverse = forward;
        reverse.reverse_complement(edge_len);
        for offset in 0..=read_len - edge_len {
            let use_reverse = reverse < forward;
            let key = if use_reverse { reverse } else { forward };
            emit(
                (key.words()[0] >> 48) as usize,
                (((base_offset + offset) << 1) | usize::from(use_reverse)) as i64,
            )?;
            if offset + edge_len < read_len {
                let next = base_at(offset + edge_len);
                forward.shift_append(next, edge_len);
                reverse.shift_preappend(3 - next, edge_len);
            }
        }
        Ok(())
    }

    #[inline(always)]
    fn extract(
        package: &SequencePackage,
        read_id: usize,
        absolute: usize,
        strand: u8,
        edge_len: usize,
    ) -> (Self, u64) {
        let (read_start, read_len, words, start_offset) = package.sequence_metadata(read_id);
        let offset = absolute - read_start;
        let base_at = |index| base_at_packed(words, start_offset + read_len - 1 - index);
        let sequence = (0..edge_len)
            .map(|index| base_at(offset + index))
            .collect::<Vec<_>>();
        let forward = Kmer::<WORDS>::from_ascii(&sequence);
        let (key, use_reverse) = if strand == 0 {
            (forward, false)
        } else {
            let mut reverse = forward;
            reverse.reverse_complement(edge_len);
            (reverse, true)
        };
        let previous = if offset == 0 {
            SENTINEL_BASE
        } else {
            base_at(offset - 1)
        };
        let next = if offset + edge_len < read_len {
            base_at(offset + edge_len)
        } else {
            SENTINEL_BASE
        };
        let info = pack_occurrence_info(read_start, offset, use_reverse, previous, next);
        (key, info)
    }

    fn pack(self, k: usize, multiplicity: u16, buffer: &mut [u32; 17]) -> usize {
        let edge_len = k + 1;
        let words_per_edge = (edge_len * 2 + 16).div_ceil(32);
        buffer[..words_per_edge].fill(0);
        for index in 0..edge_len {
            buffer[index / BASES_PER_WORD] |= u32::from(self.base_at(index))
                << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
        }
        buffer[words_per_edge - 1] |= u32::from(multiplicity);
        words_per_edge
    }
}

fn pack_occurrence_info(
    read_start: usize,
    offset: usize,
    use_reverse: bool,
    previous: u8,
    next: u8,
) -> u64 {
    let (previous, next) = if use_reverse {
        (complement_sentinel(next), complement_sentinel(previous))
    } else {
        (previous, next)
    };
    let full_offset = (read_start + offset) as u64;
    (full_offset << 7)
        | (u64::from(use_reverse) << 6)
        | (u64::from(previous) << 3)
        | u64::from(next)
}

fn fetch_reversed_sequence(package: &SequencePackage, read_id: usize) -> Vec<u32> {
    let words = package.fetch_sequence(read_id);
    let length = package.sequence_length(read_id);
    let mut reversed = vec![0_u32; words.len()];
    for index in 0..length {
        let base = u32::from(base_at_packed(&words, length - 1 - index));
        reversed[index / BASES_PER_WORD] |=
            base << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
    }
    reversed
}

#[inline(always)]
fn load_reversed_u64(words: &[u32], offset: usize, len: usize) -> (u64, u64) {
    let shift = 64 - 2 * len;
    let mask = if len == 32 {
        u64::MAX
    } else {
        u64::MAX << shift
    };
    let source = &words[offset / BASES_PER_WORD..];
    let bit_offset = 2 * (offset % BASES_PER_WORD);
    let total_bits = bit_offset + 2 * len;
    let mut original = u64::from(source[0]) << 32;
    if total_bits > 32 {
        original |= u64::from(source[1]);
    }
    if bit_offset != 0 {
        original <<= bit_offset;
        if total_bits > 64 {
            original |= u64::from(source[2]) >> (32 - bit_offset);
        }
    }
    original &= mask;
    let swapped =
        ((original & 0x5555_5555_5555_5555) << 1) | ((original & 0xaaaa_aaaa_aaaa_aaaa) >> 1);
    (swapped.reverse_bits() << shift, !original & mask)
}

#[inline(always)]
fn load_oriented_u64(words: &[u32], offset: usize, len: usize, strand: u8) -> u64 {
    let shift = 64 - 2 * len;
    let mask = if len == 32 {
        u64::MAX
    } else {
        u64::MAX << shift
    };
    let source = &words[offset / BASES_PER_WORD..];
    let bit_offset = 2 * (offset % BASES_PER_WORD);
    let total_bits = bit_offset + 2 * len;
    let mut original = u64::from(source[0]) << 32;
    if total_bits > 32 {
        original |= u64::from(source[1]);
    }
    if bit_offset != 0 {
        original <<= bit_offset;
        if total_bits > 64 {
            original |= u64::from(source[2]) >> (32 - bit_offset);
        }
    }
    original &= mask;
    if strand == 0 {
        let swapped =
            ((original & 0x5555_5555_5555_5555) << 1) | ((original & 0xaaaa_aaaa_aaaa_aaaa) >> 1);
        swapped.reverse_bits() << shift
    } else {
        !original & mask
    }
}

#[inline(always)]
fn base_at_packed(words: &[u32], index: usize) -> u8 {
    let shift = 2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD);
    ((words[index / BASES_PER_WORD] >> shift) & 3) as u8
}

fn complement_sentinel(base: u8) -> u8 {
    if base == SENTINEL_BASE {
        SENTINEL_BASE
    } else {
        3 - base
    }
}

fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stack_pack_matches_edge_word_oracle() {
        let mut buffer = [u32::MAX; 17];
        let words = <u64 as CountKey>::pack(0xfedc_ba98_7654_3210, 21, 2, &mut buffer);
        assert_eq!(words, 2);
        assert_eq!(&buffer[..words], &[0xfedc_ba98, 0x7654_3212]);

        let sequence = (0..256).map(|index| (index % 4) as u8).collect::<Vec<_>>();
        let key = Kmer::<8>::from_ascii(&sequence);
        let words = <Kmer<8> as CountKey>::pack(key, 255, 5, &mut buffer);
        assert_eq!(words, 17);
        let mut expected = [0_u32; 17];
        for index in 0..256 {
            expected[index / 16] |= u32::from(sequence[index]) << (2 * (15 - index % 16));
        }
        expected[16] |= 5;
        assert_eq!(&buffer[..words], &expected);
    }

    #[test]
    fn packed_u64_windows_match_reversed_base_oracle() {
        let words = [
            0x1b93_e4ac,
            0x72d0_396f,
            0xa4e1_58c3,
            0x06b7_2d91,
            0xf305_9a6c,
        ];
        for edge_len in 1..=32 {
            for offset in 0..=32 {
                let shift = 64 - 2 * edge_len;
                let mut forward = 0_u64;
                let mut reverse = 0_u64;
                for index in 0..edge_len {
                    let base = base_at_packed(&words, offset + edge_len - 1 - index);
                    forward |= u64::from(base) << (64 - 2 * (index + 1));
                    reverse |= u64::from(3 - base) << (2 * index);
                }
                reverse <<= shift;
                assert_eq!(
                    load_reversed_u64(&words, offset, edge_len),
                    (forward, reverse),
                    "offset={offset} edge_len={edge_len}"
                );
                for strand in 0..=1 {
                    assert_eq!(
                        load_oriented_u64(&words, offset, edge_len, strand),
                        if strand == 0 { forward } else { reverse },
                        "offset={offset} edge_len={edge_len} strand={strand}"
                    );
                }
            }
        }
    }

    #[test]
    fn stranded_u64_extract_matches_canonical_oracle() {
        fn canonical_extract(
            package: &SequencePackage,
            read_id: usize,
            absolute: usize,
            edge_len: usize,
        ) -> (u64, u64) {
            let (read_start, read_len, words, start_offset) = package.sequence_metadata(read_id);
            let offset = absolute - read_start;
            let base_at = |index| base_at_packed(words, start_offset + read_len - 1 - index);
            let (forward, reverse) =
                load_reversed_u64(words, start_offset + read_len - offset - edge_len, edge_len);
            let use_reverse = reverse < forward;
            let key = if use_reverse { reverse } else { forward };
            let previous = if offset == 0 {
                SENTINEL_BASE
            } else {
                base_at(offset - 1)
            };
            let next = if offset + edge_len < read_len {
                base_at(offset + edge_len)
            } else {
                SENTINEL_BASE
            };
            let info = pack_occurrence_info(read_start, offset, use_reverse, previous, next);
            (key, info)
        }

        let mut package = SequencePackage::new();
        package.append_string_sequence(b"GGTTTTTTCAATCATCGCCACCAGGTGGTTGG");
        package.append_string_sequence(b"ACGTACGTACGTACGTAACCGGTTAACCGGTTAACCGGTT");
        package.build_index();
        let edge_len = 8;
        for read_id in 0..package.seq_count() {
            let read_start = package.sequence_start(read_id);
            let read_len = package.sequence_length(read_id);
            for offset in 0..=read_len - edge_len {
                let absolute = read_start + offset;
                let (expected_key, expected_info) =
                    canonical_extract(&package, read_id, absolute, edge_len);
                let strand = ((expected_info >> 6) & 1) as u8;
                let (actual_key, actual_info) =
                    u64::extract(&package, read_id, absolute, strand, edge_len);
                assert_eq!(actual_key, expected_key, "read={read_id} offset={offset}");
                assert_eq!(actual_info, expected_info, "read={read_id} offset={offset}");
            }
        }
    }

    #[test]
    fn packed_u64_view_matches_generic_fixed_length_reads() {
        let mut package = SequencePackage::new();
        for _ in 0..2 {
            package.append_string_sequence(b"GGTTTTTTCAATCATCGCCACCAGGTGGTTGG");
        }
        package.build_index();
        for read_id in 0..package.seq_count() {
            let absolute = package.sequence_start(read_id);
            let (generic, _) = Kmer::<1>::extract(&package, read_id, absolute, 0, 8);
            let (packed, _) = u64::extract(&package, read_id, absolute, 0, 8);
            assert_eq!((packed >> 48) as usize, (generic.words()[0] >> 48) as usize);
        }
        let first = (0..package.seq_count())
            .map(|_| AtomicU32::new(SENTINEL_OFFSET))
            .collect::<Vec<_>>();
        let last = (0..package.seq_count())
            .map(|_| AtomicU32::new(SENTINEL_OFFSET))
            .collect::<Vec<_>>();
        let engine = CountEngine::<u64> {
            package: &package,
            edge_len: 8,
            solid_threshold: 2,
            first_out: &first,
            last_in: &last,
            key: PhantomData,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        run_engine(&engine, &pool, 1_000_000_000, 1, 1).unwrap();
        for read_id in 0..package.seq_count() {
            assert_ne!(first[read_id].load(Ordering::Relaxed), SENTINEL_OFFSET);
            assert_ne!(last[read_id].load(Ordering::Relaxed), SENTINEL_OFFSET);
        }
    }
}
