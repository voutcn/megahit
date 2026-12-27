use crate::io::{Input, finish_input};
use crate::read_lib::SequencePackage;
use crate::sdbg::MAX_MULTIPLICITY;
use crate::seq_to_sdbg::{
    ParallelActivity, read_binary_sequences, reverse_complement, suffixed_path,
};
use crate::sequence::FastxReader;
use rayon::ThreadPool;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

#[derive(Clone, Debug)]
pub struct IterateOptions {
    pub contig_file: PathBuf,
    pub bubble_file: PathBuf,
    pub read_file: PathBuf,
    pub num_cpu_threads: usize,
    pub kmer_k: usize,
    pub step: usize,
    pub output_prefix: PathBuf,
}

impl Default for IterateOptions {
    fn default() -> Self {
        Self {
            contig_file: PathBuf::new(),
            bubble_file: PathBuf::new(),
            read_file: PathBuf::new(),
            num_cpu_threads: 0,
            kmer_k: 0,
            step: 0,
            output_prefix: PathBuf::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct IterateStats {
    pub total_reads: usize,
    pub aligned_reads: usize,
    pub iterative_edges: usize,
    pub parallel_workers: usize,
}

#[derive(Clone, Copy, Debug)]
struct FlankInfo {
    ext_seq: u64,
    ext_len: usize,
    mul: f32,
}

pub struct ContigFlankIndex {
    k: usize,
    step: usize,
    hash_index: BTreeMap<Vec<u8>, FlankInfo>,
}

impl ContigFlankIndex {
    pub fn new(k: usize, step: usize) -> Self {
        Self {
            k,
            step,
            hash_index: BTreeMap::new(),
        }
    }

    pub fn size(&self) -> usize {
        self.hash_index.len()
    }

    pub fn feed_batch_contigs(&mut self, seq_pkg: &SequencePackage, _mul: &[f32]) {
        for seq_id in 0..seq_pkg.seq_count() {
            let length = seq_pkg.sequence_length(seq_id);
            if length < self.k + 1 {
                continue;
            }
            let words = seq_pkg.fetch_sequence(seq_id);
            let sequence = (0..length)
                .map(|index| {
                    let shift = 2 * (15 - index % 16);
                    ((words[index / 16] >> shift) & 3) as u8
                })
                .collect::<Vec<_>>();
            let reverse = reverse_complement(&sequence);
            for (strand, orientation) in [&sequence, &reverse].into_iter().enumerate() {
                let flank = orientation[..self.k + 1].to_vec();
                if flank == reverse_complement(&flank) {
                    continue;
                }
                let ext_len = (self.step - 1).min(length - (self.k + 1));
                let mut ext_seq = 0_u64;
                for index in 0..ext_len {
                    ext_seq |= (orientation[self.k + 1 + index] as u64) << (index * 2);
                }
                let new = FlankInfo {
                    ext_seq,
                    ext_len,
                    mul: 0.0,
                };
                match self.hash_index.get_mut(&flank) {
                    Some(old)
                        if old.ext_len < new.ext_len
                            || (old.ext_len == new.ext_len && old.ext_seq < new.ext_seq) =>
                    {
                        *old = new;
                    }
                    Some(_) => {}
                    None => {
                        self.hash_index.insert(flank, new);
                    }
                }
                if length == self.k + 1 && strand == 0 {
                    break;
                }
            }
        }
    }

    pub fn find_next_kmers_from_reads(
        &self,
        seq_pkg: &SequencePackage,
        out: &mut KmerCollector,
    ) -> usize {
        if self.hash_index.is_empty() {
            return 0;
        }
        let mut num_aligned_reads = 0;
        for seq_id in 0..seq_pkg.seq_count() {
            let length = seq_pkg.sequence_length(seq_id);
            if length < self.k + self.step + 1 {
                continue;
            }
            let words = seq_pkg.fetch_sequence(seq_id);
            let read = (0..length)
                .map(|index| {
                    let shift = 2 * (15 - index % 16);
                    ((words[index / 16] >> shift) & 3) as u8
                })
                .collect::<Vec<_>>();
            if self.process_read(&read, out) {
                num_aligned_reads += 1;
            }
        }
        num_aligned_reads
    }

    fn find_next_kmers_from_reads_parallel(
        &self,
        seq_pkg: &SequencePackage,
        out: &mut KmerCollector,
        pool: &ThreadPool,
        activity: &ParallelActivity,
    ) -> usize {
        if self.hash_index.is_empty() {
            return 0;
        }
        let mut num_aligned_reads = 0;
        for chunk_start in (0..seq_pkg.seq_count()).step_by(64) {
            let end = (chunk_start + 64).min(seq_pkg.seq_count());
            let partials = pool.install(|| {
                (chunk_start..end)
                    .into_par_iter()
                    .map(|seq_id| {
                        let _active = activity.enter();
                        let length = seq_pkg.sequence_length(seq_id);
                        let mut local = KmerCollector::new(out.k, PathBuf::new());
                        if length < self.k + self.step + 1 {
                            return (false, local);
                        }
                        let words = seq_pkg.fetch_sequence(seq_id);
                        let read = (0..length)
                            .map(|index| {
                                let shift = 2 * (15 - index % 16);
                                ((words[index / 16] >> shift) & 3) as u8
                            })
                            .collect::<Vec<_>>();
                        (self.process_read(&read, &mut local), local)
                    })
                    .collect::<Vec<_>>()
            });
            for (aligned, local) in partials {
                num_aligned_reads += usize::from(aligned);
                for (kmer, multiplicity) in local.collection {
                    out.insert(kmer, multiplicity);
                }
            }
        }
        num_aligned_reads
    }

    fn process_read(&self, read: &[u8], out: &mut KmerCollector) -> bool {
        let length = read.len();
        let mut kmer_exist = vec![false; length];
        let mut kmer_mul = vec![0.0_f32; length];
        let mut any_match = false;
        for position in 0..length - self.k {
            if kmer_exist[position] {
                continue;
            }
            let flank = &read[position..position + self.k + 1];
            if let Some(info) = self.hash_index.get(flank) {
                any_match = true;
                kmer_exist[position] = true;
                kmer_mul[position] = info.mul;
                for index in 0..info.ext_len {
                    if position + self.k + 1 + index >= length {
                        break;
                    }
                    if read[position + self.k + 1 + index]
                        == ((info.ext_seq >> (index * 2)) & 3) as u8
                    {
                        kmer_exist[position + index + 1] = true;
                        kmer_mul[position + index + 1] = info.mul;
                    } else {
                        break;
                    }
                }
            }
            let reverse = reverse_complement(flank);
            if let Some(info) = self.hash_index.get(&reverse) {
                any_match = true;
                kmer_mul[position] = if kmer_exist[position] {
                    (kmer_mul[position] + info.mul) / 2.0
                } else {
                    info.mul
                };
                kmer_exist[position] = true;
                for index in 0..info.ext_len {
                    if position < index + 1 {
                        break;
                    }
                    if (3 ^ read[position - 1 - index]) == ((info.ext_seq >> (index * 2)) & 3) as u8
                    {
                        let target = position - 1 - index;
                        kmer_mul[target] = if kmer_exist[target] {
                            (kmer_mul[target] + info.mul) / 2.0
                        } else {
                            info.mul
                        };
                        kmer_exist[target] = true;
                    } else {
                        break;
                    }
                }
            }
        }
        if !any_match {
            return false;
        }
        for position in 1..=length - self.k - 1 {
            kmer_mul[position] += kmer_mul[position - 1];
        }

        let mut success = false;
        let mut accumulated_len = 0;
        for position in 0..length - self.k {
            accumulated_len = if kmer_exist[position] {
                accumulated_len + 1
            } else {
                0
            };
            if accumulated_len >= self.step + 1 {
                let new_kmer = read[position - self.step..position + self.k + 1].to_vec();
                let reverse = reverse_complement(&new_kmer);
                let canonical = if new_kmer < reverse {
                    new_kmer
                } else {
                    reverse
                };
                let subtract = if position >= self.step + 1 {
                    kmer_mul[position - self.step - 1]
                } else {
                    0.0
                };
                let mul = ((kmer_mul[position] - subtract) / (self.step + 1) as f32 + 0.5) as usize;
                out.insert(canonical, mul.min(MAX_MULTIPLICITY as usize) as u16);
                success = true;
            }
        }
        success
    }
}

pub struct KmerCollector {
    k: usize,
    output_prefix: PathBuf,
    collection: BTreeMap<Vec<u8>, u16>,
}

impl KmerCollector {
    pub fn new(k: usize, output_prefix: PathBuf) -> Self {
        Self {
            k,
            output_prefix,
            collection: BTreeMap::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.collection.len()
    }

    pub fn is_empty(&self) -> bool {
        self.collection.is_empty()
    }

    pub fn insert(&mut self, kmer: Vec<u8>, mul: u16) {
        assert_eq!(kmer.len(), self.k, "wrong iterative k-mer length");
        self.collection.entry(kmer).or_insert(mul);
    }

    pub fn flush_to_file(&self) -> Result<(), String> {
        let words_per_edge = (self.k * 2 + 16).div_ceil(32);
        let file = File::create(suffixed_path(&self.output_prefix, ".edges.0"))
            .map_err(|error| error.to_string())?;
        let mut output = BufWriter::new(file);
        for (kmer, multiplicity) in &self.collection {
            let mut buffer = vec![0_u32; words_per_edge];
            let mut word = 0_u32;
            let mut output_word = 0;
            for index in 0..self.k {
                word = (word << 2) | kmer[self.k - 1 - index] as u32;
                if index % 16 == 15 {
                    buffer[output_word] = word;
                    output_word += 1;
                    word = 0;
                }
            }
            let last_shift = if self.k % 16 == 0 {
                0
            } else {
                (16 - self.k % 16) * 2
            };
            buffer[output_word] = word << last_shift;
            *buffer.last_mut().unwrap() |= *multiplicity as u32;
            for word in buffer {
                output
                    .write_all(&word.to_le_bytes())
                    .map_err(|error| error.to_string())?;
            }
        }
        output.flush().map_err(|error| error.to_string())?;

        let info = File::create(suffixed_path(&self.output_prefix, ".edges.info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info);
        writeln!(info, "kmer_size {}", self.k - 1).map_err(|error| error.to_string())?;
        writeln!(info, "words_per_edge {words_per_edge}").map_err(|error| error.to_string())?;
        writeln!(info, "num_files 1").map_err(|error| error.to_string())?;
        writeln!(info, "num_buckets 0").map_err(|error| error.to_string())?;
        writeln!(info, "num_edges {}", self.collection.len()).map_err(|error| error.to_string())?;
        writeln!(info, "is_sorted 0").map_err(|error| error.to_string())?;
        info.flush().map_err(|error| error.to_string())
    }
}

pub fn run(options: &IterateOptions) -> Result<IterateStats, String> {
    validate(options)?;
    let mut index = ContigFlankIndex::new(options.kmer_k, options.step);
    for path in [&options.contig_file, &options.bubble_file] {
        let package = read_contigs(path)?;
        let multiplicities = vec![0.0; package.seq_count()];
        index.feed_batch_contigs(&package, &multiplicities);
    }
    let mut reads = SequencePackage::new();
    for sequence in read_binary_sequences(&options.read_file)? {
        let ascii = sequence
            .into_iter()
            .map(|base| b"ACGT"[base as usize])
            .collect::<Vec<_>>();
        reads.append_string_sequence(&ascii);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.num_cpu_threads)
        .build()
        .map_err(|error| error.to_string())?;
    let activity = ParallelActivity::default();
    let mut collector = KmerCollector::new(
        options.kmer_k + options.step + 1,
        options.output_prefix.clone(),
    );
    let total_reads = reads.seq_count();
    let aligned_reads =
        index.find_next_kmers_from_reads_parallel(&reads, &mut collector, &pool, &activity);
    let iterative_edges = collector.len();
    collector.flush_to_file()?;
    Ok(IterateStats {
        total_reads,
        aligned_reads,
        iterative_edges,
        parallel_workers: activity.peak(),
    })
}

fn validate(options: &IterateOptions) -> Result<(), String> {
    if options.kmer_k + options.step >= 256 {
        return Err("kmer_k + step must less than 256".to_string());
    }
    if options.contig_file.as_os_str().is_empty() {
        return Err("No contig file!".to_string());
    }
    if options.bubble_file.as_os_str().is_empty() {
        return Err("No bubble file!".to_string());
    }
    if options.read_file.as_os_str().is_empty() {
        return Err("No reads file!".to_string());
    }
    if options.kmer_k == 0 {
        return Err("Invalid kmer size!".to_string());
    }
    if options.step == 0 || options.step > 28 || options.step % 2 == 1 {
        return Err("Invalid step size!".to_string());
    }
    if options.output_prefix.as_os_str().is_empty() {
        return Err("No output prefix!".to_string());
    }
    Ok(())
}

fn read_contigs(path: &PathBuf) -> Result<SequencePackage, String> {
    let mut input = Input::file(path)?;
    let result = read_contig_package(input.reader());
    finish_input(input, result)
}

fn read_contig_package(reader: &mut dyn std::io::BufRead) -> Result<SequencePackage, String> {
    let mut reader = FastxReader::new(reader);
    let mut package = SequencePackage::new();
    while let Some(record) = reader.next_record()? {
        let flag = record
            .comment
            .get(5)
            .and_then(|value| (*value as char).to_digit(10))
            .ok_or_else(|| "invalid contig flag".to_string())? as usize;
        if flag & 0x3 != 0 {
            continue;
        }
        package.append_string_sequence(&record.sequence);
    }
    Ok(package)
}
