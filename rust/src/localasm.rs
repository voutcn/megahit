use crate::idba::launch_idba;
use crate::io::{Input, finish_input};
use crate::read_lib::{SequenceLib, SequenceLibCollection, SequencePackage};
use crate::sequence::FastxReader;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

const MAX_LOCAL_RANGE: i32 = 650;
const MIN_HIST_SIZE_FOR_ESTIMATION: usize = 1 << 18;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InsertSize {
    pub mean: f64,
    pub sd: f64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct MappingRecord {
    pub contig_id: u32,
    pub contig_from: i32,
    pub contig_to: i32,
    pub query_id: u64,
    pub query_from: i32,
    pub query_to: i32,
    pub mismatch: u32,
    pub strand: u8,
    pub valid: bool,
}

impl MappingRecord {
    fn invalid(query_id: u64) -> Self {
        Self {
            contig_id: 0,
            contig_from: 0,
            contig_to: 0,
            query_id,
            query_from: 0,
            query_to: 0,
            mismatch: 0,
            strand: 0,
            valid: false,
        }
    }

    fn same_alignment(&self, other: &Self) -> bool {
        self.contig_id == other.contig_id
            && self.contig_from == other.contig_from
            && self.contig_to == other.contig_to
            && self.query_id == other.query_id
            && self.query_from == other.query_from
            && self.query_to == other.query_to
            && self.strand == other.strand
    }

    fn alignment_cmp(&self, other: &Self) -> Ordering {
        (
            self.contig_id,
            self.contig_from,
            self.contig_to,
            self.query_id,
            self.query_from,
            self.query_to,
            self.strand,
        )
            .cmp(&(
                other.contig_id,
                other.contig_from,
                other.contig_to,
                other.query_id,
                other.query_from,
                other.query_to,
                other.strand,
            ))
    }
}

#[derive(Clone, Copy, Debug)]
struct SeedEntry {
    contig_id: u32,
    contig_offset: u32,
    strand: u8,
    ambiguous: bool,
}

#[derive(Debug)]
pub struct HashMapper {
    index: HashMap<u128, SeedEntry>,
    refseq: SequencePackage,
    seed_kmer_size: usize,
    min_mapped_len: i32,
    similarity: f64,
}

impl Default for HashMapper {
    fn default() -> Self {
        Self {
            index: HashMap::new(),
            refseq: SequencePackage::new(),
            seed_kmer_size: 31,
            min_mapped_len: 50,
            similarity: 0.95,
        }
    }
}

impl HashMapper {
    pub fn load_and_build(
        &mut self,
        contig_file: impl AsRef<Path>,
        min_len: u32,
        seed_kmer_size: u32,
        sparsity: u32,
    ) -> Result<(), String> {
        if seed_kmer_size == 0 || seed_kmer_size > 64 {
            return Err("local: seed_kmer must be in 1..=64".to_string());
        }
        if sparsity == 0 {
            return Err("local: sparsity must be positive".to_string());
        }
        self.seed_kmer_size = seed_kmer_size as usize;
        self.index.clear();
        self.refseq.clear();
        validate_contig_info(contig_file.as_ref())?;
        let mut input = Input::file(contig_file.as_ref())?;
        let package = read_contigs(input.reader(), min_len as usize);
        self.refseq = finish_input(input, package)?;

        for contig_id in 0..self.refseq.seq_count() {
            let sequence = sequence(&self.refseq, contig_id);
            if sequence.len() < self.seed_kmer_size {
                continue;
            }
            for offset in (0..=sequence.len() - self.seed_kmer_size).step_by(sparsity as usize) {
                let (key, reverse) = seed_key(
                    &sequence[offset..offset + self.seed_kmer_size],
                    self.seed_kmer_size,
                );
                self.index
                    .entry(key)
                    .and_modify(|entry| entry.ambiguous = true)
                    .or_insert(SeedEntry {
                        contig_id: contig_id as u32,
                        contig_offset: offset as u32,
                        strand: u8::from(reverse),
                        ambiguous: false,
                    });
            }
        }
        Ok(())
    }

    pub fn set_mapping_threshold(&mut self, mapping_len: u32, similarity: f64) {
        self.min_mapped_len = mapping_len as i32;
        self.similarity = similarity;
    }

    pub fn refseq(&self) -> &SequencePackage {
        &self.refseq
    }

    pub fn try_map(&self, query: &[u8], query_id: u64) -> MappingRecord {
        self.try_map_encoded(&normalize_sequence(query), query_id)
    }

    fn try_map_encoded(&self, query: &[u8], query_id: u64) -> MappingRecord {
        let bad = MappingRecord::invalid(query_id);
        if query.len() < self.seed_kmer_size || query.len() < 50 || self.index.is_empty() {
            return bad;
        }
        let mut first = Vec::with_capacity(3);
        let mut overflow = Vec::new();
        for seed_start in 0..=query.len() - self.seed_kmer_size {
            let (key, query_strand) = seed_key(
                &query[seed_start..seed_start + self.seed_kmer_size],
                self.seed_kmer_size,
            );
            let Some(seed) = self.index.get(&key) else {
                continue;
            };
            if seed.ambiguous {
                continue;
            }
            let seed_end = seed_start + self.seed_kmer_size - 1;
            let contig_len = self.refseq.sequence_length(seed.contig_id as usize) as i32;
            let mapping_strand = seed.strand ^ u8::from(query_strand);
            let mut contig_from = if mapping_strand == 0 {
                seed.contig_offset as i32 - seed_start as i32
            } else {
                seed.contig_offset as i32 - (query.len() - self.seed_kmer_size - seed_start) as i32
            };
            let mut contig_to = if mapping_strand == 0 {
                seed.contig_offset as i32 + self.seed_kmer_size as i32 - 1
                    + (query.len() - self.seed_kmer_size - seed_start) as i32
            } else {
                seed.contig_offset as i32 + seed_end as i32
            };
            contig_from = contig_from.max(0);
            contig_to = contig_to.min(contig_len - 1);
            let mapped_len = contig_to - contig_from + 1;
            if mapped_len < query.len() as i32 && mapped_len < self.min_mapped_len {
                continue;
            }
            let query_from = if mapping_strand == 0 {
                seed_start as i32 - (seed.contig_offset as i32 - contig_from)
            } else {
                seed_end as i32 - (contig_to - seed.contig_offset as i32)
            };
            let query_to = if mapping_strand == 0 {
                seed_start as i32 + (contig_to - seed.contig_offset as i32)
            } else {
                seed_end as i32 + (seed.contig_offset as i32 - contig_from)
            };
            let record = MappingRecord {
                contig_id: seed.contig_id,
                contig_from,
                contig_to,
                query_id,
                query_from,
                query_to,
                mismatch: 0,
                strand: mapping_strand,
                valid: true,
            };
            if first
                .iter()
                .any(|candidate: &MappingRecord| candidate.same_alignment(&record))
            {
                continue;
            }
            if first.len() < 3 {
                first.push(record);
            } else {
                overflow.push(record);
            }
        }
        if first.is_empty() {
            return bad;
        }
        overflow.sort_by(MappingRecord::alignment_cmp);
        overflow.dedup_by(|left, right| left.same_alignment(right));

        let mut best = bad;
        let mut max_match = 0;
        for record in overflow.iter_mut().chain(first.iter_mut()) {
            let contig = sequence(&self.refseq, record.contig_id as usize);
            let match_bases = self.match_record(&query, &contig, record);
            if match_bases == max_match {
                best = bad;
            } else if match_bases > max_match {
                max_match = match_bases;
                record.mismatch = (record.query_to - record.query_from + 1 - match_bases) as u32;
                best = *record;
            }
        }
        best
    }

    fn match_record(&self, query: &[u8], contig: &[u8], record: &MappingRecord) -> i32 {
        let aligned_len = record.query_to - record.query_from + 1;
        let threshold = (self.similarity * f64::from(aligned_len)).round() as i32;
        let mut mismatches = 0;
        let mut start = record.query_from;
        while start <= record.query_to {
            let len = (record.query_to - start + 1).min(16);
            for offset in 0..len {
                let reference = if record.strand == 0 {
                    contig[(record.contig_from + start - record.query_from + offset) as usize]
                } else {
                    3 - contig[(record.contig_to - (start - record.query_from) - offset) as usize]
                };
                if query[(start + offset) as usize] != reference {
                    mismatches += 1;
                }
            }
            if aligned_len - mismatches < threshold {
                return 0;
            }
            start += 16;
        }
        aligned_len - mismatches
    }

    pub fn estimate_insert_size(&self, lib_collection: &SequenceLibCollection) -> Vec<InsertSize> {
        lib_collection
            .libraries
            .iter()
            .map(|library| {
                if !library.is_paired {
                    return InsertSize { mean: 0.0, sd: 0.0 };
                }
                let mut histogram = BTreeMap::<i32, usize>::new();
                let mut processed = 0_usize;
                let count = library_count(library);
                while histogram.values().sum::<usize>() < MIN_HIST_SIZE_FOR_ESTIMATION
                    && processed < count
                {
                    let start = processed;
                    processed = (start + MIN_HIST_SIZE_FOR_ESTIMATION).min(count);
                    let estimates = (start..processed)
                        .step_by(2)
                        .collect::<Vec<_>>()
                        .into_par_iter()
                        .filter_map(|index| {
                            let first_id = library.begin as usize + index;
                            let second_id = first_id + 1;
                            let first = sequence(&lib_collection.package, first_id);
                            let second = sequence(&lib_collection.package, second_id);
                            let rec1 = self.try_map_encoded(&first, first_id as u64);
                            let rec2 = self.try_map_encoded(&second, second_id as u64);
                            if !rec1.valid
                                || !rec2.valid
                                || rec1.contig_id != rec2.contig_id
                                || rec1.strand == rec2.strand
                            {
                                return None;
                            }
                            let insert = if rec1.strand == 0 {
                                rec2.contig_to + second.len() as i32
                                    - rec2.query_to
                                    - (rec1.contig_from - rec1.query_from)
                            } else {
                                rec1.contig_to + first.len() as i32
                                    - rec1.query_to
                                    - (rec2.contig_from - rec2.query_from)
                            };
                            if insert >= first.len() as i32 && insert >= second.len() as i32 {
                                Some(insert)
                            } else {
                                None
                            }
                        })
                        .collect::<Vec<_>>();
                    for insert in estimates {
                        *histogram.entry(insert).or_default() += 1;
                    }
                }
                trim_histogram(&mut histogram, 0.01);
                histogram_stats(&histogram)
            })
            .collect()
    }

    pub fn map_to_contigs(
        &self,
        lib_collection: &SequenceLibCollection,
        insert_sizes: &[InsertSize],
        collector: &mut MappingResultCollector,
    ) -> Result<MappingStats, String> {
        if insert_sizes.len() != lib_collection.libraries.len() {
            return Err("local: insert-size/library count mismatch".to_string());
        }
        let mut total_stats = MappingStats::default();
        for (lib_id, library) in lib_collection.libraries.iter().enumerate() {
            let range = local_range(library, insert_sizes[lib_id]);
            let count = library_count(library);
            let stride = if library.is_paired { 2 } else { 1 };
            let records = (0..count)
                .step_by(stride)
                .collect::<Vec<_>>()
                .into_par_iter()
                .map(|index| {
                    let first_id = library.begin as usize + index;
                    let first = sequence(&lib_collection.package, first_id);
                    let rec1 = self.try_map_encoded(&first, first_id as u64);
                    if library.is_paired {
                        let second_id = first_id + 1;
                        let second = sequence(&lib_collection.package, second_id);
                        let rec2 = self.try_map_encoded(&second, second_id as u64);
                        (rec1, Some(rec2))
                    } else {
                        (rec1, None)
                    }
                })
                .collect::<Vec<_>>();
            let mut stats = MappingStats {
                total_reads: count as u64,
                ..MappingStats::default()
            };
            for (rec1, rec2) in records {
                if rec1.valid {
                    stats.num_mapped += 1;
                    let contig_len = self.refseq.sequence_length(rec1.contig_id as usize) as i32;
                    let read_len = read_length(lib_collection, rec1.query_id);
                    stats.num_added +=
                        collector.add_single(&rec1, contig_len, read_len, range) as u64;
                    if let Some(rec2) = rec2 {
                        stats.num_added +=
                            collector.add_mate(&rec1, &rec2, contig_len, rec2.query_id, range)
                                as u64;
                    }
                }
                if let Some(rec2) = rec2
                    && rec2.valid
                {
                    stats.num_mapped += 1;
                    let contig_len = self.refseq.sequence_length(rec2.contig_id as usize) as i32;
                    let read_len = read_length(lib_collection, rec2.query_id);
                    stats.num_added +=
                        collector.add_single(&rec2, contig_len, read_len, range) as u64;
                    stats.num_added +=
                        collector.add_mate(&rec2, &rec1, contig_len, rec1.query_id, range) as u64;
                }
            }
            total_stats.total_reads += stats.total_reads;
            total_stats.num_mapped += stats.num_mapped;
            total_stats.num_added += stats.num_added;
        }
        Ok(total_stats)
    }
}

fn read_length(collection: &SequenceLibCollection, query_id: u64) -> i32 {
    collection.package.sequence_length(query_id as usize) as i32
}

fn library_count(library: &SequenceLib) -> usize {
    (library.end - library.begin) as usize
}

fn validate_contig_info(path: &Path) -> Result<(), String> {
    let info = std::fs::read_to_string(suffixed(path, ".info"))
        .map_err(|error| format!("invalid contig info file: {error}"))?;
    let values = info.split_whitespace().collect::<Vec<_>>();
    if values.len() != 2 || values[0].parse::<i64>().is_err() || values[1].parse::<i64>().is_err() {
        return Err("invalid contig info format".to_string());
    }
    Ok(())
}

fn read_contigs(
    reader: &mut dyn std::io::BufRead,
    min_len: usize,
) -> Result<SequencePackage, String> {
    let mut package = SequencePackage::new();
    let mut reader = FastxReader::new(reader);
    while let Some(record) = reader.next_record()? {
        if record.sequence.len() < min_len {
            continue;
        }
        if record.comment.len() <= 5 {
            return Err("invalid contig flag".to_string());
        }
        let flag = (record.comment[5] as char)
            .to_digit(10)
            .ok_or_else(|| "invalid contig flag".to_string())?;
        if flag & 2 != 0 {
            continue;
        }
        package.append_string_sequence(&record.sequence);
    }
    Ok(package)
}

fn normalize_sequence(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .map(|base| match base {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' | b'N' | b'n' => 2,
            b'T' | b't' => 3,
            _ => 0,
        })
        .collect()
}

fn sequence(package: &SequencePackage, id: usize) -> Vec<u8> {
    (0..package.sequence_length(id))
        .map(|index| package.packed_base_at(id, index))
        .collect()
}

fn seed_key(seed: &[u8], k: usize) -> (u128, bool) {
    debug_assert_eq!(seed.len(), k);
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    for base in seed {
        forward = (forward << 2) | u128::from(*base & 3);
    }
    for base in seed.iter().rev() {
        reverse = (reverse << 2) | u128::from(3 - (*base & 3));
    }
    if forward <= reverse {
        (forward, false)
    } else {
        (reverse, true)
    }
}

fn trim_histogram(histogram: &mut BTreeMap<i32, usize>, fraction: f64) {
    let size = histogram.values().sum::<usize>();
    let trim_size = (size as f64 * fraction / 2.0 + 0.5) as usize;
    let mut trim_values = Vec::new();
    let mut sum = 0;
    for (value, count) in histogram.iter() {
        if sum + *count <= trim_size {
            sum += *count;
            trim_values.push(*value);
        } else {
            break;
        }
    }
    sum = 0;
    for (value, count) in histogram.iter().rev() {
        if sum + *count <= trim_size {
            sum += *count;
            trim_values.push(*value);
        } else {
            break;
        }
    }
    for value in trim_values {
        histogram.remove(&value);
    }
}

fn histogram_stats(histogram: &BTreeMap<i32, usize>) -> InsertSize {
    let size = histogram.values().sum::<usize>();
    if size == 0 {
        return InsertSize {
            mean: 0.0,
            sd: f64::NAN,
        };
    }
    let sum = histogram
        .iter()
        .map(|(value, count)| f64::from(*value) * *count as f64)
        .sum::<f64>();
    let square_sum = histogram
        .iter()
        .map(|(value, count)| f64::from(*value) * f64::from(*value) * *count as f64)
        .sum::<f64>();
    let mean = sum / size as f64;
    InsertSize {
        mean,
        sd: (square_sum / size as f64 - mean * mean).sqrt(),
    }
}

fn local_range(library: &SequenceLib, insert_size: InsertSize) -> i32 {
    let mut range = library.max_length as i32 - 1;
    if library.is_paired && insert_size.mean >= library.max_length as f64 {
        range = (2.0 * insert_size.mean).min(insert_size.mean + 3.0 * insert_size.sd) as i32;
    }
    range.min(MAX_LOCAL_RANGE)
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct MappingStats {
    pub total_reads: u64,
    pub num_mapped: u64,
    pub num_added: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CollectedMapping {
    pub contig_id: u32,
    pub assembly_strand: u8,
    pub contig_offset: u32,
    pub is_mate: bool,
    pub mismatch: u8,
    pub mapping_strand: u8,
    pub read_id: u64,
}

#[derive(Debug)]
pub struct MappingResultCollector {
    mappings: Vec<[Vec<u64>; 2]>,
}

impl MappingResultCollector {
    pub fn new(num_contigs: usize) -> Self {
        Self {
            mappings: (0..num_contigs).map(|_| [Vec::new(), Vec::new()]).collect(),
        }
    }

    pub fn add_single(
        &mut self,
        record: &MappingRecord,
        contig_len: i32,
        read_len: i32,
        range: i32,
    ) -> u32 {
        if record.contig_to < range && record.query_from != 0 && record.query_to == read_len - 1 {
            self.push(
                record.contig_id,
                0,
                record.contig_to as u32,
                false,
                record,
                record.query_id,
            );
            1
        } else if record.contig_from + range >= contig_len
            && record.query_to < read_len - 1
            && record.query_from == 0
        {
            self.push(
                record.contig_id,
                1,
                (contig_len - 1 - record.contig_from) as u32,
                false,
                record,
                record.query_id,
            );
            1
        } else {
            0
        }
    }

    fn add_mate(
        &mut self,
        record: &MappingRecord,
        mate: &MappingRecord,
        contig_len: i32,
        mate_id: u64,
        range: i32,
    ) -> u32 {
        if mate.valid && mate.contig_id == record.contig_id {
            return 0;
        }
        if record.contig_to < range && record.strand == 1 {
            self.push(
                record.contig_id,
                0,
                record.contig_to as u32,
                true,
                record,
                mate_id,
            );
            1
        } else if record.contig_from + range >= contig_len && record.strand == 0 {
            self.push(
                record.contig_id,
                1,
                (contig_len - 1 - record.contig_from) as u32,
                true,
                record,
                mate_id,
            );
            1
        } else {
            0
        }
    }

    fn push(
        &mut self,
        contig_id: u32,
        assembly_strand: usize,
        offset: u32,
        is_mate: bool,
        record: &MappingRecord,
        read_id: u64,
    ) {
        let mut encoded = u64::from(offset);
        encoded = (encoded << 1) | u64::from(is_mate);
        encoded = (encoded << 4) | u64::from(record.mismatch.min(15));
        encoded = (encoded << 1) | u64::from(record.strand);
        encoded = (encoded << 44) | read_id;
        self.mappings[contig_id as usize][assembly_strand].push(encoded);
    }

    pub fn mappings(&self) -> Vec<CollectedMapping> {
        let mut result = Vec::new();
        for (contig_id, strands) in self.mappings.iter().enumerate() {
            for (assembly_strand, mappings) in strands.iter().enumerate() {
                let mut mappings = mappings.clone();
                mappings.sort_unstable();
                for encoded in mappings {
                    result.push(decode_mapping(
                        contig_id as u32,
                        assembly_strand as u8,
                        encoded,
                    ));
                }
            }
        }
        result
    }

    pub fn selected_read_ids(&self, contig_id: usize, assembly_strand: usize) -> Vec<u64> {
        let mut encoded = self.mappings[contig_id][assembly_strand].clone();
        encoded.sort_unstable();
        select_read_ids(&encoded)
    }

    fn into_sorted(mut self) -> Vec<[Vec<u64>; 2]> {
        for strands in &mut self.mappings {
            for mappings in strands {
                mappings.sort_unstable();
            }
        }
        self.mappings
    }
}

fn select_read_ids(encoded: &[u64]) -> Vec<u64> {
    let mut result = Vec::new();
    let mut last_position = u64::MAX;
    let mut position_count = 0;
    for record in encoded {
        let position = record >> 49;
        position_count = if position == last_position {
            position_count + 1
        } else {
            1
        };
        last_position = position;
        if position_count <= 3 {
            result.push(record & ((1_u64 << 44) - 1));
        }
    }
    result
}

fn decode_mapping(contig_id: u32, assembly_strand: u8, encoded: u64) -> CollectedMapping {
    let read_id = encoded & ((1_u64 << 44) - 1);
    let rest = encoded >> 44;
    CollectedMapping {
        contig_id,
        assembly_strand,
        contig_offset: (rest >> 6) as u32,
        is_mate: (rest >> 5) & 1 != 0,
        mismatch: ((rest >> 1) & 15) as u8,
        mapping_strand: (rest & 1) as u8,
        read_id,
    }
}

#[derive(Clone, Debug)]
pub struct LocalAsmOption {
    pub contig_file: PathBuf,
    pub lib_file_prefix: PathBuf,
    pub kmin: u32,
    pub kmax: u32,
    pub step: u32,
    pub seed_kmer: u32,
    pub min_contig_len: u32,
    pub sparsity: u32,
    pub similarity: f64,
    pub min_mapping_len: u32,
    pub num_threads: u32,
    pub output_file: PathBuf,
}

impl Default for LocalAsmOption {
    fn default() -> Self {
        Self {
            contig_file: PathBuf::new(),
            lib_file_prefix: PathBuf::new(),
            kmin: 11,
            kmax: 41,
            step: 6,
            seed_kmer: 31,
            min_contig_len: 200,
            sparsity: 8,
            similarity: 0.8,
            min_mapping_len: 75,
            num_threads: 0,
            output_file: PathBuf::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct LocalAssemblyStats {
    pub num_contigs: u64,
    pub num_bases: u64,
}

#[allow(non_snake_case)]
pub fn RunLocalAssembly(options: &LocalAsmOption) -> Result<LocalAssemblyStats, String> {
    if options.step == 0 {
        return Err("local: step must be positive".to_string());
    }
    if options.kmin == 0 || options.kmax > 255 || options.kmin > options.kmax {
        return Err("local: invalid IDBA k-mer range".to_string());
    }
    let threads = if options.num_threads == 0 {
        std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get()
    } else {
        options.num_threads as usize
    };
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|error| error.to_string())?
        .install(|| run_local_assembly(options))
}

fn run_local_assembly(options: &LocalAsmOption) -> Result<LocalAssemblyStats, String> {
    let mut mapper = HashMapper::default();
    mapper.load_and_build(
        &options.contig_file,
        options.min_contig_len,
        options.seed_kmer,
        options.sparsity,
    )?;
    mapper.set_mapping_threshold(options.min_mapping_len, options.similarity);
    let libraries = SequenceLibCollection::read(&options.lib_file_prefix)?;
    let insert_sizes = mapper.estimate_insert_size(&libraries);
    let mut collector = MappingResultCollector::new(mapper.refseq().seq_count());
    mapper.map_to_contigs(&libraries, &insert_sizes, &mut collector)?;
    let max_local_range = libraries
        .libraries
        .iter()
        .zip(&insert_sizes)
        .map(|(library, insert)| local_range(library, *insert))
        .max()
        .unwrap_or(0);
    let min_num_reads = if libraries.package.max_length() > 0 {
        (max_local_range.max(0) as usize) / libraries.package.max_length()
    } else {
        1
    };
    let mappings = collector.into_sorted();
    let jobs = (0..mapper.refseq().seq_count())
        .flat_map(|contig_id| [(contig_id, 0), (contig_id, 1)])
        .collect::<Vec<_>>();
    let package = &libraries.package;
    let refseq = mapper.refseq();
    let outputs = jobs
        .into_par_iter()
        .map(|(contig_id, assembly_strand)| {
            let encoded = &mappings[contig_id][assembly_strand];
            if encoded.len() <= min_num_reads {
                return Vec::new();
            }
            let reads = select_read_ids(encoded)
                .into_iter()
                .map(|read_id| {
                    let read_id = read_id as usize;
                    (0..package.sequence_length(read_id))
                        .map(|index| b"ACGT"[package.packed_base_at(read_id, index) as usize])
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let contig = sequence(refseq, contig_id)
                .into_iter()
                .map(|base| b"ACGT"[base as usize])
                .collect::<Vec<_>>();
            let range = max_local_range.max(0) as usize;
            let contig_end = if assembly_strand == 0 {
                &contig[..range.min(contig.len())]
            } else {
                &contig[contig.len().saturating_sub(range)..]
            };
            let assembled =
                launch_idba(&reads, contig_end, options.kmin, options.kmax, options.step);
            assembled
                .into_iter()
                .enumerate()
                .filter(|(_, contig)| {
                    contig.sequence.len() > options.min_contig_len as usize
                        && contig.sequence.len() > options.kmax as usize
                })
                .map(|(index, contig)| LocalRecord {
                    origin_id: contig_id,
                    strand: assembly_strand,
                    local_id: index,
                    sequence: contig.sequence,
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();

    let file = File::create(&options.output_file).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    let mut stats = LocalAssemblyStats::default();
    for records in outputs {
        for record in records {
            writeln!(
                writer,
                ">lc_{}_strand_{}_id_{} flag=0 multi=1",
                record.origin_id, record.strand, record.local_id
            )
            .map_err(|error| error.to_string())?;
            writer
                .write_all(&record.sequence)
                .map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
            stats.num_contigs += 1;
            stats.num_bases += record.sequence.len() as u64;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    let info =
        File::create(suffixed(&options.output_file, ".info")).map_err(|error| error.to_string())?;
    let mut info = BufWriter::new(info);
    writeln!(info, "{} {}", stats.num_contigs, stats.num_bases)
        .map_err(|error| error.to_string())?;
    info.flush().map_err(|error| error.to_string())?;
    Ok(stats)
}

struct LocalRecord {
    origin_id: usize,
    strand: usize,
    local_id: usize,
    sequence: Vec<u8>,
}

fn suffixed(path: &Path, suffix: &str) -> PathBuf {
    let mut value = OsString::from(path.as_os_str());
    value.push(suffix);
    value.into()
}
