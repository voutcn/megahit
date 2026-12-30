use crate::flat_hash::{FlatXxhMap, Xxh3Key};
use crate::idba::launch_idba_encoded;
use crate::io::{Input, finish_input};
use crate::read_lib::{SequenceLib, SequenceLibCollection, SequencePackage};
use crate::sequence::FastxReader;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::BTreeMap;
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

const SEED_AMBIGUOUS: u64 = 1_u64 << 63;

#[inline(always)]
fn encode_seed_entry(contig_id: u32, contig_offset: u32, strand: u8) -> u64 {
    (u64::from(contig_id) << 32) | (u64::from(contig_offset) << 1) | u64::from(strand)
}

#[inline(always)]
fn decode_seed_entry(encoded: u64) -> (u32, u32, u8) {
    (
        (encoded >> 32) as u32,
        ((encoded & 0xffff_ffff) >> 1) as u32,
        (encoded & 1) as u8,
    )
}

trait EncodedQuery {
    fn len(&self) -> usize;
    fn base(&self, index: usize) -> u8;

    fn packed_words(&self) -> Option<(&[u32], usize)> {
        None
    }
}

struct PackedQuery<'a> {
    words: &'a [u32],
    start_offset: usize,
    length: usize,
}

impl<'a> PackedQuery<'a> {
    fn new(package: &'a SequencePackage, id: usize) -> Self {
        let (_, length, words, start_offset) = package.sequence_metadata(id);
        Self {
            words,
            start_offset,
            length,
        }
    }
}

impl EncodedQuery for PackedQuery<'_> {
    fn len(&self) -> usize {
        self.length
    }

    fn base(&self, index: usize) -> u8 {
        let index = self.start_offset + index;
        ((self.words[index / 16] >> (2 * (15 - index % 16))) & 3) as u8
    }

    fn packed_words(&self) -> Option<(&[u32], usize)> {
        Some((self.words, self.start_offset))
    }
}

#[inline(always)]
fn packed_match_word(
    words: &[u32],
    start_offset: usize,
    from: usize,
    len: usize,
    strand: u8,
) -> u32 {
    debug_assert!((1..=16).contains(&len));
    let packed_from = start_offset + from;
    let word_index = packed_from / 16;
    let word_shift = packed_from % 16;
    let mut word = words[word_index] << (word_shift * 2);
    if 16 - word_shift < len {
        word |= words[word_index + 1] >> ((16 - word_shift) * 2);
    }
    if len < 16 {
        word >>= (16 - len) * 2;
        word <<= (16 - len) * 2;
    }
    if strand != 0 {
        let swapped = ((word & 0x5555_5555) << 1) | ((word & 0xaaaa_aaaa) >> 1);
        word = !swapped.reverse_bits();
        word <<= (16 - len) * 2;
    }
    word
}

#[inline(always)]
fn packed_mismatch(left: u32, right: u32) -> i32 {
    let mut difference = left ^ right;
    difference |= difference >> 1;
    (difference & 0x5555_5555).count_ones() as i32
}

struct AsciiQuery<'a>(&'a [u8]);

impl EncodedQuery for AsciiQuery<'_> {
    fn len(&self) -> usize {
        self.0.len()
    }

    fn base(&self, index: usize) -> u8 {
        match self.0[index] {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' | b'N' | b'n' => 2,
            b'T' | b't' => 3,
            _ => 0,
        }
    }
}

struct SliceQuery<'a>(&'a [u8]);

impl EncodedQuery for SliceQuery<'_> {
    fn len(&self) -> usize {
        self.0.len()
    }

    fn base(&self, index: usize) -> u8 {
        self.0[index]
    }
}

trait LocalSeedKey: Xxh3Key + Default + Copy + Eq {
    fn from_u128(key: u128) -> Self;
}

impl LocalSeedKey for u64 {
    fn from_u128(key: u128) -> Self {
        key as u64
    }
}

impl LocalSeedKey for u128 {
    fn from_u128(key: u128) -> Self {
        key
    }
}

#[derive(Clone, Copy)]
struct SeedSlot<K> {
    key: K,
    hash: u64,
    query_strand: bool,
}

#[inline(always)]
fn fill_seed_slot<Q: EncodedQuery, K: LocalSeedKey>(
    position: usize,
    query: &Q,
    k: usize,
    mask: u128,
    forward: &mut u128,
    reverse: &mut u128,
    index: &FlatXxhMap<K, u64>,
    slots: &mut [SeedSlot<K>; 8],
) {
    if position > 0 {
        let base = u128::from(query.base(k - 1 + position) & 3);
        *forward = ((*forward << 2) | base) & mask;
        *reverse = (*reverse >> 2) | ((3 - base) << (2 * (k - 1)));
    }
    let (key, query_strand) = canonical_seed(*forward, *reverse);
    let key = K::from_u128(key);
    let hash = key.xxh3_hash();
    index.prefetch_hash(hash);
    slots[position & 7] = SeedSlot {
        key,
        hash,
        query_strand,
    };
}

#[derive(Debug)]
enum SeedIndex {
    Narrow(FlatXxhMap<u64, u64>),
    Wide(FlatXxhMap<u128, u64>),
}

impl SeedIndex {
    fn new(seed_kmer_size: usize) -> Self {
        if seed_kmer_size <= 32 {
            Self::Narrow(FlatXxhMap::new())
        } else {
            Self::Wide(FlatXxhMap::new())
        }
    }

    fn is_empty(&self) -> bool {
        match self {
            Self::Narrow(index) => index.is_empty(),
            Self::Wide(index) => index.is_empty(),
        }
    }
}

fn insert_seed<K: LocalSeedKey>(index: &mut FlatXxhMap<K, u64>, key: u128, entry: u64) {
    let key = K::from_u128(key);
    if let Some(old) = index.get_mut(&key) {
        *old |= SEED_AMBIGUOUS;
    } else {
        index.get_or_insert(key, entry);
    }
}

#[derive(Debug)]
pub struct HashMapper {
    index: SeedIndex,
    refseq: SequencePackage,
    seed_kmer_size: usize,
    min_mapped_len: i32,
    similarity: f64,
}

impl Default for HashMapper {
    fn default() -> Self {
        Self {
            index: SeedIndex::new(31),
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
        self.index = SeedIndex::new(self.seed_kmer_size);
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
                let entry = encode_seed_entry(contig_id as u32, offset as u32, u8::from(reverse));
                match &mut self.index {
                    SeedIndex::Narrow(index) => insert_seed(index, key, entry),
                    SeedIndex::Wide(index) => insert_seed(index, key, entry),
                }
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
        self.try_map_encoded(&AsciiQuery(query), query_id)
    }

    fn try_map_encoded<Q: EncodedQuery>(&self, query: &Q, query_id: u64) -> MappingRecord {
        let bad = MappingRecord::invalid(query_id);
        if query.len() < self.seed_kmer_size || query.len() < 50 || self.index.is_empty() {
            return bad;
        }
        match &self.index {
            SeedIndex::Narrow(index) => self.try_map_with_index(query, query_id, index),
            SeedIndex::Wide(index) => self.try_map_with_index(query, query_id, index),
        }
    }

    fn try_map_with_index<Q: EncodedQuery, K: LocalSeedKey>(
        &self,
        query: &Q,
        query_id: u64,
        index: &FlatXxhMap<K, u64>,
    ) -> MappingRecord {
        let bad = MappingRecord::invalid(query_id);
        let mut first = [bad; 3];
        let mut first_len = 0_usize;
        let mut overflow = Vec::new();
        let (mut forward, mut reverse) = seed_pair(query, self.seed_kmer_size);
        let mask = if self.seed_kmer_size == 64 {
            u128::MAX
        } else {
            (1_u128 << (2 * self.seed_kmer_size)) - 1
        };
        let total_seeds = query.len() - self.seed_kmer_size + 1;
        let warmup = total_seeds.min(8);
        let empty_slot = SeedSlot {
            key: K::default(),
            hash: 0,
            query_strand: false,
        };
        let mut slots = [empty_slot; 8];
        for position in 0..warmup {
            fill_seed_slot(
                position,
                query,
                self.seed_kmer_size,
                mask,
                &mut forward,
                &mut reverse,
                index,
                &mut slots,
            );
        }
        for seed_start in 0..total_seeds {
            let slot = slots[seed_start & 7];
            if seed_start + warmup < total_seeds {
                fill_seed_slot(
                    seed_start + warmup,
                    query,
                    self.seed_kmer_size,
                    mask,
                    &mut forward,
                    &mut reverse,
                    index,
                    &mut slots,
                );
            }
            let Some(seed) = index.get_with_hash(&slot.key, slot.hash) else {
                continue;
            };
            if seed & SEED_AMBIGUOUS != 0 {
                continue;
            }
            let (contig_id, contig_offset, contig_strand) = decode_seed_entry(*seed);
            let seed_end = seed_start + self.seed_kmer_size - 1;
            let contig_len = self.refseq.sequence_length(contig_id as usize) as i32;
            let mapping_strand = contig_strand ^ u8::from(slot.query_strand);
            let mut contig_from = if mapping_strand == 0 {
                contig_offset as i32 - seed_start as i32
            } else {
                contig_offset as i32 - (query.len() - self.seed_kmer_size - seed_start) as i32
            };
            let mut contig_to = if mapping_strand == 0 {
                contig_offset as i32 + self.seed_kmer_size as i32 - 1
                    + (query.len() - self.seed_kmer_size - seed_start) as i32
            } else {
                contig_offset as i32 + seed_end as i32
            };
            contig_from = contig_from.max(0);
            contig_to = contig_to.min(contig_len - 1);
            let mapped_len = contig_to - contig_from + 1;
            if mapped_len < query.len() as i32 && mapped_len < self.min_mapped_len {
                continue;
            }
            let query_from = if mapping_strand == 0 {
                seed_start as i32 - (contig_offset as i32 - contig_from)
            } else {
                seed_end as i32 - (contig_to - contig_offset as i32)
            };
            let query_to = if mapping_strand == 0 {
                seed_start as i32 + (contig_to - contig_offset as i32)
            } else {
                seed_end as i32 + (contig_offset as i32 - contig_from)
            };
            let record = MappingRecord {
                contig_id,
                contig_from,
                contig_to,
                query_id,
                query_from,
                query_to,
                mismatch: 0,
                strand: mapping_strand,
                valid: true,
            };
            if first[..first_len]
                .iter()
                .any(|candidate: &MappingRecord| candidate.same_alignment(&record))
            {
                continue;
            }
            if first_len < first.len() {
                first[first_len] = record;
                first_len += 1;
            } else {
                overflow.push(record);
            }
        }
        if first_len == 0 {
            return bad;
        }
        overflow.sort_by(MappingRecord::alignment_cmp);
        overflow.dedup_by(|left, right| left.same_alignment(right));

        let mut best = bad;
        let mut max_match = 0;
        for record in overflow.iter_mut().chain(first[..first_len].iter_mut()) {
            let match_bases = self.match_record(query, record);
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

    fn match_record<Q: EncodedQuery>(&self, query: &Q, record: &MappingRecord) -> i32 {
        if let Some((words, start_offset)) = query.packed_words() {
            return self.match_packed(words, start_offset, record);
        }
        let aligned_len = record.query_to - record.query_from + 1;
        let threshold = (self.similarity * f64::from(aligned_len)).round() as i32;
        let mut mismatches = 0;
        let mut start = record.query_from;
        while start <= record.query_to {
            let len = (record.query_to - start + 1).min(16);
            for offset in 0..len {
                let contig_offset = if record.strand == 0 {
                    record.contig_from + start - record.query_from + offset
                } else {
                    record.contig_to - (start - record.query_from) - offset
                };
                let mut reference = self
                    .refseq
                    .packed_base_at(record.contig_id as usize, contig_offset as usize);
                if record.strand != 0 {
                    reference = 3 - reference;
                }
                if query.base((start + offset) as usize) != reference {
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

    fn match_packed(
        &self,
        query_words: &[u32],
        query_offset: usize,
        record: &MappingRecord,
    ) -> i32 {
        let aligned_len = record.query_to - record.query_from + 1;
        let threshold = (self.similarity * f64::from(aligned_len)).round() as i32;
        let (reference_words, reference_offset) =
            self.refseq.sequence_words(record.contig_id as usize);
        let mut match_len = aligned_len;
        let mut start = record.query_from;
        while start <= record.query_to {
            let len = (record.query_to - start + 1).min(16) as usize;
            let query = packed_match_word(query_words, query_offset, start as usize, len, 0);
            let relative = start - record.query_from;
            let reference_from = if record.strand == 0 {
                record.contig_from + relative
            } else {
                record.contig_to - relative - len as i32 + 1
            };
            let reference = packed_match_word(
                reference_words,
                reference_offset,
                reference_from as usize,
                len,
                record.strand,
            );
            match_len -= packed_mismatch(query, reference);
            if match_len < threshold {
                return 0;
            }
            start += 16;
        }
        match_len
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
                            let first = PackedQuery::new(&lib_collection.package, first_id);
                            let second = PackedQuery::new(&lib_collection.package, second_id);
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
                    let first = PackedQuery::new(&lib_collection.package, first_id);
                    let rec1 = self.try_map_encoded(&first, first_id as u64);
                    if library.is_paired {
                        let second_id = first_id + 1;
                        let second = PackedQuery::new(&lib_collection.package, second_id);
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

fn sequence(package: &SequencePackage, id: usize) -> Vec<u8> {
    (0..package.sequence_length(id))
        .map(|index| package.packed_base_at(id, index))
        .collect()
}

fn seed_key(seed: &[u8], k: usize) -> (u128, bool) {
    debug_assert_eq!(seed.len(), k);
    let (forward, reverse) = seed_pair(&SliceQuery(seed), k);
    canonical_seed(forward, reverse)
}

fn seed_pair<Q: EncodedQuery>(seed: &Q, k: usize) -> (u128, u128) {
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    for index in 0..k {
        forward = (forward << 2) | u128::from(seed.base(index) & 3);
        reverse = (reverse << 2) | u128::from(3 - (seed.base(k - 1 - index) & 3));
    }
    (forward, reverse)
}

fn canonical_seed(forward: u128, reverse: u128) -> (u128, bool) {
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
    let true_mean = sum / size as f64;
    let integer_sum: u64 = histogram
        .iter()
        .map(|(value, count)| (*value as u64) * (*count as u64))
        .sum();
    let mean = (integer_sum / size as u64) as f64;
    InsertSize {
        mean,
        sd: (square_sum / size as f64 - true_mean * true_mean).sqrt(),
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
                .map(|read_id| sequence(&package, read_id as usize))
                .collect::<Vec<_>>();
            let contig = sequence(refseq, contig_id);
            let range = max_local_range.max(0) as usize;
            let contig_end = if assembly_strand == 0 {
                &contig[..range.min(contig.len())]
            } else {
                &contig[contig.len().saturating_sub(range)..]
            };
            let assembled =
                launch_idba_encoded(&reads, contig_end, options.kmin, options.kmax, options.step);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_query_direct_words_match_package_oracle() {
        let mut package = SequencePackage::new();
        for sequence in [&b"AACCGGTT"[..], &b"ACGTACGTACGTACGTA"[..], &b"TTGCA"[..]] {
            package.append_string_sequence(sequence);
        }
        package.build_index();
        for id in 0..package.seq_count() {
            let query = PackedQuery::new(&package, id);
            assert_eq!(query.len(), package.sequence_length(id));
            for index in 0..query.len() {
                assert_eq!(query.base(index), package.packed_base_at(id, index));
            }
        }
    }

    #[test]
    fn seed_entry_encoding_matches_cpp_layout() {
        for (contig_id, contig_offset, strand) in
            [(0, 0, 0), (17, 123_456, 1), (0x7fff_ffff, 0x7fff_ffff, 1)]
        {
            let encoded = encode_seed_entry(contig_id, contig_offset, strand);
            assert_eq!(encoded & (1_u64 << 63), 0);
            assert_eq!(
                decode_seed_entry(encoded),
                (contig_id, contig_offset, strand)
            );
            assert_ne!((encoded | (1_u64 << 63)) & (1_u64 << 63), 0);
        }
    }

    #[test]
    fn packed_match_words_and_mismatches_match_base_oracle() {
        let mut package = SequencePackage::new();
        package.append_string_sequence(b"AACCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTT");
        package.append_string_sequence(b"TTGCA");
        package.build_index();
        let (words, start) = package.sequence_words(0);
        for from in 0..30 {
            for len in 1..=16.min(40 - from) {
                for strand in 0..=1 {
                    let actual = packed_match_word(words, start, from, len, strand);
                    let mut expected = 0_u32;
                    for index in 0..len {
                        let source = if strand == 0 {
                            from + index
                        } else {
                            from + len - 1 - index
                        };
                        let mut base = package.packed_base_at(0, source);
                        if strand != 0 {
                            base = 3 - base;
                        }
                        expected = (expected << 2) | u32::from(base);
                    }
                    expected <<= 2 * (16 - len);
                    assert_eq!(actual, expected, "from={from} len={len} strand={strand}");
                }
            }
        }
        for left in 0..64_u32 {
            let left = left.wrapping_mul(0x9e37_79b1);
            let right = left.rotate_left(7) ^ 0xa5a5_5a5a;
            let expected = (0..16)
                .filter(|index| ((left >> (index * 2)) ^ (right >> (index * 2))) & 3 != 0)
                .count() as i32;
            assert_eq!(packed_mismatch(left, right), expected);
        }
    }

    #[test]
    fn histogram_stats_uses_cpp_integer_mean_and_floating_sd() {
        let mut histogram = BTreeMap::new();
        histogram.insert(100_i32, 1_usize);
        histogram.insert(200_i32, 2_usize);
        let stats = histogram_stats(&histogram);
        assert_eq!(stats.mean, 166.0);
        let true_mean: f64 = 500.0 / 3.0;
        let expected_sd: f64 = ((10_000.0 + 2.0 * 40_000.0) / 3.0 - true_mean * true_mean).sqrt();
        assert!((stats.sd - expected_sd).abs() < 1e-12, "{stats:?}");

        let mut insert_like = BTreeMap::new();
        insert_like.insert(173_i32, 2_usize);
        insert_like.insert(174_i32, 1_usize);
        let insert_stats = histogram_stats(&insert_like);
        assert_eq!(insert_stats.mean, 173.0);
        assert_eq!(
            insert_stats.sd,
            ((2.0 * 173.0_f64.powi(2) + 174.0_f64.powi(2)) / 3.0 - (520.0_f64 / 3.0).powi(2))
                .sqrt()
        );
    }

    #[test]
    fn local_range_is_capped_at_650() {
        let paired = SequenceLib {
            begin: 0,
            end: 2,
            max_length: 1000,
            is_paired: true,
            description: String::new(),
        };
        assert_eq!(
            local_range(
                &paired,
                InsertSize {
                    mean: 2000.0,
                    sd: 100.0,
                }
            ),
            650
        );
        let unpaired = SequenceLib {
            is_paired: false,
            ..paired
        };
        assert_eq!(
            local_range(&unpaired, InsertSize { mean: 0.0, sd: 0.0 }),
            650
        );
    }
}
