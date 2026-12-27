use crate::read_lib::{SequenceLibCollection, SequencePackage};
use crate::{MAX_K, sdbg::MAX_MULTIPLICITY};
use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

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
}

#[derive(Clone, Copy, Debug)]
struct Observation {
    read_id: u32,
    offset: u32,
    strand: u8,
}

#[derive(Debug, Default)]
struct EdgeObservations {
    count: u64,
    previous: [u64; 5],
    next: [u64; 5],
    observations: Vec<Observation>,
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

pub fn count(options: &KmerCounterOptions) -> Result<CountStats, String> {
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
    let package = reverse_package(&collection.package);
    let mut edges = BTreeMap::<Vec<u32>, EdgeObservations>::new();
    let edge_len = options.k + 1;

    for read_id in 0..package.seq_count() {
        let read_len = package.sequence_length(read_id);
        if read_len < edge_len {
            continue;
        }
        let read = package.fetch_sequence(read_id);
        let mut forward = extract_edge(&read, 0, edge_len);
        let mut reverse = reverse_complement(&forward, edge_len);
        for offset in 0..=read_len - edge_len {
            let use_reverse = reverse < forward;
            let canonical = if use_reverse {
                reverse.clone()
            } else {
                forward.clone()
            };
            let previous = if offset == 0 {
                SENTINEL_BASE
            } else {
                base_at(&read, offset - 1)
            };
            let next = if offset + edge_len < read_len {
                base_at(&read, offset + edge_len)
            } else {
                SENTINEL_BASE
            };
            let (previous, next) = if use_reverse {
                (complement_sentinel(next), complement_sentinel(previous))
            } else {
                (previous, next)
            };
            let observation = edges.entry(canonical).or_default();
            observation.count += 1;
            observation.previous[previous as usize] += 1;
            observation.next[next as usize] += 1;
            observation.observations.push(Observation {
                read_id: read_id as u32,
                offset: offset as u32,
                strand: u8::from(use_reverse),
            });
            if offset + edge_len < read_len {
                let base = base_at(&read, offset + edge_len);
                shift_append(&mut forward, base, edge_len);
                reverse = reverse_complement(&forward, edge_len);
            }
        }
    }

    let mut bucket_sizes = vec![0_u64; NUM_BUCKETS];
    for (canonical, observation) in &edges {
        bucket_sizes[(canonical[0] >> 16) as usize] += observation.count;
    }
    let mut edges = edges.into_iter().collect::<Vec<_>>();
    edges.sort_unstable_by(|a, b| {
        let bucket_a = (a.0[0] >> 16) as usize;
        let bucket_b = (b.0[0] >> 16) as usize;
        bucket_sizes[bucket_b]
            .cmp(&bucket_sizes[bucket_a])
            .then(bucket_b.cmp(&bucket_a))
            .then_with(|| a.0.cmp(&b.0))
    });

    let mut first_out = vec![SENTINEL_OFFSET; package.seq_count()];
    let mut last_in = vec![SENTINEL_OFFSET; package.seq_count()];
    let mut multiplicity_counts = vec![0_u64; MAX_MULTIPLICITY as usize + 1];
    let mut buckets = vec![BucketInfo::default(); NUM_BUCKETS];
    let mut file_offsets = vec![0_u64; num_threads];
    let mut files = Vec::with_capacity(num_threads);
    for file_id in 0..num_threads {
        let file = File::create(suffixed_path(
            &options.output_prefix,
            &format!(".edges.{file_id}"),
        ))
        .map_err(|error| error.to_string())?;
        files.push(BufWriter::new(file));
    }
    let mut stats = CountStats::default();

    for (canonical, observation) in edges {
        let clipped_count = observation.count.min(MAX_MULTIPLICITY as u64) as usize;
        multiplicity_counts[clipped_count] += 1;
        if observation.count < options.solid_threshold as u64 {
            continue;
        }
        stats.solid_edges += 1;
        let has_in = observation.previous[..4]
            .iter()
            .any(|&count| count >= options.solid_threshold as u64);
        let has_out = observation.next[..4]
            .iter()
            .any(|&count| count >= options.solid_threshold as u64);
        if !has_in || !has_out {
            let update_in = !has_in;
            let update_out = !has_out;
            for occurrence in &observation.observations {
                let read_id = occurrence.read_id as usize;
                if (update_in && occurrence.strand == 0) || (update_out && occurrence.strand == 1) {
                    if last_in[read_id] == SENTINEL_OFFSET || last_in[read_id] < occurrence.offset {
                        last_in[read_id] = occurrence.offset;
                    }
                }
                if (update_in && occurrence.strand == 1) || (update_out && occurrence.strand == 0) {
                    first_out[read_id] = first_out[read_id].min(occurrence.offset + 1);
                }
            }
        }

        let bucket = (canonical[0] >> 16) as usize;
        let file_id = bucket % num_threads;
        if buckets[bucket].file_id == -1 {
            buckets[bucket].file_id = file_id as i64;
            buckets[bucket].file_offset = file_offsets[file_id];
        }
        let packed = pack_edge(&canonical, options.k, clipped_count as u16);
        for word in packed {
            files[file_id]
                .write_all(&word.to_le_bytes())
                .map_err(|error| error.to_string())?;
        }
        buckets[bucket].total_number += 1;
        file_offsets[file_id] += 1;
    }
    for file in &mut files {
        file.flush().map_err(|error| error.to_string())?;
    }

    let candidate_file = File::create(suffixed_path(&options.output_prefix, ".cand"))
        .map_err(|error| error.to_string())?;
    let mut candidates = BufWriter::new(candidate_file);
    for read_id in 0..package.seq_count() {
        if first_out[read_id] == SENTINEL_OFFSET || last_in[read_id] == SENTINEL_OFFSET {
            continue;
        }
        stats.reads_with_tips += 1;
        if last_in[read_id] > first_out[read_id] {
            stats.candidate_reads += 1;
            let length = u32::try_from(package.sequence_length(read_id))
                .map_err(|_| "read is too long for a candidate record".to_string())?;
            candidates
                .write_all(&length.to_le_bytes())
                .map_err(|error| error.to_string())?;
            for word in package.fetch_sequence(read_id) {
                candidates
                    .write_all(&word.to_le_bytes())
                    .map_err(|error| error.to_string())?;
            }
        }
    }
    candidates.flush().map_err(|error| error.to_string())?;

    let counting_file = File::create(suffixed_path(&options.output_prefix, ".counting"))
        .map_err(|error| error.to_string())?;
    let mut counting = BufWriter::new(counting_file);
    for multiplicity in 1..=MAX_MULTIPLICITY as usize {
        writeln!(
            counting,
            "{multiplicity} {}",
            multiplicity_counts[multiplicity]
        )
        .map_err(|error| error.to_string())?;
    }
    counting.flush().map_err(|error| error.to_string())?;

    let info_file = File::create(suffixed_path(&options.output_prefix, ".edges.info"))
        .map_err(|error| error.to_string())?;
    let mut info = BufWriter::new(info_file);
    let words_per_edge = (edge_len * 2 + 16).div_ceil(32);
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

fn reverse_package(package: &SequencePackage) -> SequencePackage {
    let mut reversed = SequencePackage::new();
    reversed.reserve_sequences(package.seq_count());
    reversed.reserve_bases(package.base_count());
    for read_id in 0..package.seq_count() {
        reversed.append_reversed_compact_sequence(
            &package.fetch_sequence(read_id),
            package.sequence_length(read_id),
        );
    }
    reversed.build_index();
    reversed
}

fn extract_edge(read: &[u32], offset: usize, length: usize) -> Vec<u32> {
    let mut edge = vec![0_u32; length.div_ceil(BASES_PER_WORD)];
    for index in 0..length {
        edge[index / BASES_PER_WORD] |= (base_at(read, offset + index) as u32)
            << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
    }
    edge
}

fn reverse_complement(edge: &[u32], length: usize) -> Vec<u32> {
    let mut reverse = vec![0_u32; edge.len()];
    for index in 0..length {
        let base = 3 - base_at(edge, length - 1 - index);
        reverse[index / BASES_PER_WORD] |=
            (base as u32) << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
    }
    reverse
}

fn shift_append(edge: &mut [u32], base: u8, length: usize) {
    for index in 0..edge.len() - 1 {
        edge[index] = (edge[index] << 2) | (edge[index + 1] >> 30);
    }
    let shift = 2 * (BASES_PER_WORD - 1 - (length - 1) % BASES_PER_WORD);
    let last = edge.len() - 1;
    edge[last] = (edge[last] << 2) | ((base as u32) << shift);
}

fn pack_edge(canonical: &[u32], k: usize, multiplicity: u16) -> Vec<u32> {
    let edge_len = k + 1;
    let words_per_edge = (edge_len * 2 + 16).div_ceil(32);
    let mut packed = vec![0_u32; words_per_edge];
    packed[..canonical.len()].copy_from_slice(canonical);
    let chars_in_last_word = edge_len % BASES_PER_WORD;
    let which_word = edge_len / BASES_PER_WORD;
    if chars_in_last_word > 0 {
        let clean_shift = (BASES_PER_WORD - chars_in_last_word) * 2;
        packed[which_word] = (packed[which_word] >> clean_shift) << clean_shift;
    } else {
        packed[which_word] = 0;
    }
    packed[words_per_edge - 1] |= multiplicity as u32;
    packed
}

fn base_at(words: &[u32], index: usize) -> u8 {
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
