use crate::Kmer;
use crate::flat_hash::{FlatXxhMap, Xxh3Key};
use crate::io::{Input, finish_input};
use crate::read_lib::SequencePackage;
use crate::sdbg::MAX_MULTIPLICITY;
use crate::seq_to_sdbg::{
    ParallelActivity, read_binary_package, reverse_complement, suffixed_path,
};
use crate::sequence::FastxReader;
use rayon::ThreadPool;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

const READS_PER_BATCH: usize = 1_048_576;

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

#[derive(Clone, Copy, Debug, Default)]
struct FlankInfo {
    extension: [u32; 2],
    mul: f32,
}

impl FlankInfo {
    fn new(ext_seq: u64, ext_len: u32, mul: f32) -> Self {
        let extension = (ext_seq & ((1_u64 << 58) - 1)) | (u64::from(ext_len) << 58);
        Self {
            extension: [extension as u32, (extension >> 32) as u32],
            mul,
        }
    }

    fn extension(&self) -> u64 {
        u64::from(self.extension[0]) | (u64::from(self.extension[1]) << 32)
    }

    fn ext_seq(&self) -> u64 {
        self.extension() & ((1_u64 << 58) - 1)
    }

    fn ext_len(&self) -> u32 {
        (self.extension() >> 58) as u32
    }
}

#[derive(Clone, Copy)]
struct ProbeSlot<const WORDS: usize> {
    forward: Kmer<WORDS>,
    reverse: Kmer<WORDS>,
    forward_hash: u64,
    reverse_hash: u64,
}

enum FlankMap {
    W1(FlatXxhMap<Kmer<1>, FlankInfo>),
    W2(FlatXxhMap<Kmer<2>, FlankInfo>),
    W3(FlatXxhMap<Kmer<3>, FlankInfo>),
    W4(FlatXxhMap<Kmer<4>, FlankInfo>),
    W5(FlatXxhMap<Kmer<5>, FlankInfo>),
    W6(FlatXxhMap<Kmer<6>, FlankInfo>),
    W7(FlatXxhMap<Kmer<7>, FlankInfo>),
    W8(FlatXxhMap<Kmer<8>, FlankInfo>),
}

impl FlankMap {
    fn new(len: usize) -> Self {
        match len.div_ceil(32) {
            1 => Self::W1(FlatXxhMap::new()),
            2 => Self::W2(FlatXxhMap::new()),
            3 => Self::W3(FlatXxhMap::new()),
            4 => Self::W4(FlatXxhMap::new()),
            5 => Self::W5(FlatXxhMap::new()),
            6 => Self::W6(FlatXxhMap::new()),
            7 => Self::W7(FlatXxhMap::new()),
            8 => Self::W8(FlatXxhMap::new()),
            _ => unreachable!(),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::W1(map) => map.len(),
            Self::W2(map) => map.len(),
            Self::W3(map) => map.len(),
            Self::W4(map) => map.len(),
            Self::W5(map) => map.len(),
            Self::W6(map) => map.len(),
            Self::W7(map) => map.len(),
            Self::W8(map) => map.len(),
        }
    }

    fn is_empty(&self) -> bool {
        match self {
            Self::W1(map) => map.is_empty(),
            Self::W2(map) => map.is_empty(),
            Self::W3(map) => map.is_empty(),
            Self::W4(map) => map.is_empty(),
            Self::W5(map) => map.is_empty(),
            Self::W6(map) => map.is_empty(),
            Self::W7(map) => map.is_empty(),
            Self::W8(map) => map.is_empty(),
        }
    }

    fn update(&mut self, flank: &[u8], new: FlankInfo) {
        match self {
            Self::W1(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W2(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W3(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W4(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W5(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W6(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W7(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
            Self::W8(map) => update_flank_entry(map, Kmer::from_ascii(flank), new),
        }
    }
}

trait FlankKeyLookup<const WORDS: usize> {
    fn lookup_with_hash(&self, key: &Kmer<WORDS>, hash: u64) -> Option<&FlankInfo>;
    fn prefetch(&self, hash: u64);
}

macro_rules! impl_flank_lookup {
    ($words:literal, $variant:ident) => {
        impl FlankKeyLookup<$words> for FlankMap {
            fn lookup_with_hash(&self, key: &Kmer<$words>, hash: u64) -> Option<&FlankInfo> {
                match self {
                    Self::$variant(map) => map.get_with_hash(key, hash),
                    _ => unreachable!("flank key width does not match index width"),
                }
            }

            fn prefetch(&self, hash: u64) {
                match self {
                    Self::$variant(map) => map.prefetch_hash(hash),
                    _ => unreachable!("flank key width does not match index width"),
                }
            }
        }
    };
}

impl_flank_lookup!(1, W1);
impl_flank_lookup!(2, W2);
impl_flank_lookup!(3, W3);
impl_flank_lookup!(4, W4);
impl_flank_lookup!(5, W5);
impl_flank_lookup!(6, W6);
impl_flank_lookup!(7, W7);
impl_flank_lookup!(8, W8);

fn update_flank_entry<const WORDS: usize>(
    map: &mut FlatXxhMap<Kmer<WORDS>, FlankInfo>,
    key: Kmer<WORDS>,
    new: FlankInfo,
) {
    match map.get_mut(&key) {
        Some(old)
            if old.ext_len() < new.ext_len()
                || (old.ext_len() == new.ext_len() && old.ext_seq() < new.ext_seq()) =>
        {
            *old = new;
        }
        Some(_) => {}
        None => {
            map.insert(key, new);
        }
    }
}

pub struct ContigFlankIndex {
    k: usize,
    step: usize,
    hash_index: FlankMap,
}

impl ContigFlankIndex {
    pub fn new(k: usize, step: usize) -> Self {
        Self {
            k,
            step,
            hash_index: FlankMap::new(k + 1),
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
                let new = FlankInfo::new(ext_seq, ext_len as u32, 0.0);
                self.hash_index.update(&flank, new);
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
        let worker_count = pool.current_num_threads();
        for chunk_start in (0..seq_pkg.seq_count()).step_by(READS_PER_BATCH) {
            let end = (chunk_start + READS_PER_BATCH).min(seq_pkg.seq_count());
            let partition_size = (end - chunk_start).div_ceil(worker_count);
            let partials = pool.install(|| {
                (0..worker_count)
                    .into_par_iter()
                    .map(|worker_id| {
                        let _active = activity.enter();
                        let from = chunk_start + worker_id * partition_size;
                        let to = (from + partition_size).min(end);
                        let mut local = KmerCollector::new(out.k, PathBuf::new());
                        let mut aligned = 0_usize;
                        for seq_id in from..to {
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
                            aligned += usize::from(self.process_read(&read, &mut local));
                        }
                        (aligned, local)
                    })
                    .collect::<Vec<_>>()
            });
            for (aligned, local) in partials {
                num_aligned_reads += aligned;
                out.merge(local);
            }
        }
        num_aligned_reads
    }

    fn process_read(&self, read: &[u8], out: &mut KmerCollector) -> bool {
        match (self.k + 1).div_ceil(32) {
            1 => self.process_read_typed::<1>(read, out),
            2 => self.process_read_typed::<2>(read, out),
            3 => self.process_read_typed::<3>(read, out),
            4 => self.process_read_typed::<4>(read, out),
            5 => self.process_read_typed::<5>(read, out),
            6 => self.process_read_typed::<6>(read, out),
            7 => self.process_read_typed::<7>(read, out),
            8 => self.process_read_typed::<8>(read, out),
            _ => unreachable!(),
        }
    }

    #[inline(always)]
    fn fill_probe_slot<const WORDS: usize>(
        &self,
        position: usize,
        read: &[u8],
        forward: &mut Kmer<WORDS>,
        reverse: &mut Kmer<WORDS>,
        slots: &mut [ProbeSlot<WORDS>; 8],
    ) where
        FlankMap: FlankKeyLookup<WORDS>,
    {
        let forward_hash = forward.xxh3_hash();
        let reverse_hash = reverse.xxh3_hash();
        FlankMap::prefetch(&self.hash_index, forward_hash);
        FlankMap::prefetch(&self.hash_index, reverse_hash);
        slots[position & 7] = ProbeSlot {
            forward: *forward,
            reverse: *reverse,
            forward_hash,
            reverse_hash,
        };
        if position + 1 < read.len() - self.k {
            let next = read[position + self.k + 1];
            forward.shift_append(next, self.k + 1);
            reverse.shift_preappend(3 - next, self.k + 1);
        }
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn consume_probe_slot<const WORDS: usize>(
        &self,
        position: usize,
        read: &[u8],
        slot: &ProbeSlot<WORDS>,
        kmer_exist: &mut [bool],
        kmer_mul: &mut [f32],
        any_match: &mut bool,
    ) where
        FlankMap: FlankKeyLookup<WORDS>,
    {
        if kmer_exist[position] {
            return;
        }
        if let Some(info) =
            FlankMap::lookup_with_hash(&self.hash_index, &slot.forward, slot.forward_hash)
        {
            *any_match = true;
            kmer_exist[position] = true;
            kmer_mul[position] = info.mul;
            let ext_len = info.ext_len() as usize;
            let ext_seq = info.ext_seq();
            for index in 0..ext_len {
                if position + self.k + 1 + index >= read.len() {
                    break;
                }
                if read[position + self.k + 1 + index] == ((ext_seq >> (index * 2)) & 3) as u8 {
                    kmer_exist[position + index + 1] = true;
                    kmer_mul[position + index + 1] = info.mul;
                } else {
                    break;
                }
            }
        }
        if let Some(info) =
            FlankMap::lookup_with_hash(&self.hash_index, &slot.reverse, slot.reverse_hash)
        {
            *any_match = true;
            kmer_mul[position] = if kmer_exist[position] {
                (kmer_mul[position] + info.mul) / 2.0
            } else {
                info.mul
            };
            kmer_exist[position] = true;
            let ext_len = info.ext_len() as usize;
            let ext_seq = info.ext_seq();
            for index in 0..ext_len {
                if position < index + 1 {
                    break;
                }
                if (3 ^ read[position - 1 - index]) == ((ext_seq >> (index * 2)) & 3) as u8 {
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

    fn collect_output<const NEXT_WORDS: usize>(
        &self,
        read: &[u8],
        kmer_exist: &[bool],
        kmer_mul: &[f32],
        out: &mut KmerCollector,
    ) -> bool
    where
        CollectorMap: CollectorInsert<NEXT_WORDS>,
    {
        let output_len = self.k + self.step + 1;
        let mut new_kmer = Kmer::<NEXT_WORDS>::from_words([0; NEXT_WORDS]);
        let mut reverse_new = new_kmer;
        let mut success = false;
        let mut accumulated_len = 0_usize;
        let mut end_pos = 0_usize;
        for position in 0..read.len() - self.k {
            accumulated_len = if kmer_exist[position] {
                accumulated_len + 1
            } else {
                0
            };
            if accumulated_len < self.step + 1 {
                continue;
            }
            let target_end = position + self.k + 1;
            if end_pos + 8 < target_end {
                while end_pos < target_end {
                    let base = read[end_pos];
                    new_kmer.shift_append(base, output_len);
                    reverse_new.shift_preappend(3 - base, output_len);
                    end_pos += 1;
                }
            } else {
                if end_pos + output_len < target_end {
                    end_pos = target_end - output_len;
                }
                while end_pos < target_end {
                    new_kmer.shift_append(read[end_pos], output_len);
                    end_pos += 1;
                }
                reverse_new = new_kmer;
                reverse_new.reverse_complement(output_len);
            }
            let subtract = if position >= self.step + 1 {
                kmer_mul[position - self.step - 1]
            } else {
                0.0
            };
            let mul = ((kmer_mul[position] - subtract) / (self.step + 1) as f32 + 0.5) as usize;
            out.insert_kmer(
                if new_kmer < reverse_new {
                    new_kmer
                } else {
                    reverse_new
                },
                mul.min(MAX_MULTIPLICITY as usize) as u16,
            );
            success = true;
        }
        success
    }

    fn process_read_typed<const WORDS: usize>(&self, read: &[u8], out: &mut KmerCollector) -> bool
    where
        FlankMap: FlankKeyLookup<WORDS>,
    {
        let length = read.len();
        let mut kmer_exist = vec![false; length];
        let mut kmer_mul = vec![0.0_f32; length];
        let mut forward = Kmer::<WORDS>::from_ascii(&read[..self.k + 1]);
        let mut reverse = forward;
        reverse.reverse_complement(self.k + 1);
        let mut any_match = false;
        let total_positions = length - self.k;
        let warmup = total_positions.min(8);
        let empty = Kmer::<WORDS>::from_words([0; WORDS]);
        let empty_slot = ProbeSlot {
            forward: empty,
            reverse: empty,
            forward_hash: 0,
            reverse_hash: 0,
        };
        let mut slots = [empty_slot; 8];
        for position in 0..warmup {
            self.fill_probe_slot(position, read, &mut forward, &mut reverse, &mut slots);
        }
        for position in warmup..total_positions {
            let current = position - warmup;
            self.consume_probe_slot(
                current,
                read,
                &slots[current & 7],
                &mut kmer_exist,
                &mut kmer_mul,
                &mut any_match,
            );
            self.fill_probe_slot(position, read, &mut forward, &mut reverse, &mut slots);
        }
        for position in total_positions - warmup..total_positions {
            self.consume_probe_slot(
                position,
                read,
                &slots[position & 7],
                &mut kmer_exist,
                &mut kmer_mul,
                &mut any_match,
            );
        }
        if !any_match {
            return false;
        }
        for position in 1..=length - self.k - 1 {
            kmer_mul[position] += kmer_mul[position - 1];
        }

        match (self.k + self.step + 1).div_ceil(32) {
            1 => self.collect_output::<1>(read, &kmer_exist, &kmer_mul, out),
            2 => self.collect_output::<2>(read, &kmer_exist, &kmer_mul, out),
            3 => self.collect_output::<3>(read, &kmer_exist, &kmer_mul, out),
            4 => self.collect_output::<4>(read, &kmer_exist, &kmer_mul, out),
            5 => self.collect_output::<5>(read, &kmer_exist, &kmer_mul, out),
            6 => self.collect_output::<6>(read, &kmer_exist, &kmer_mul, out),
            7 => self.collect_output::<7>(read, &kmer_exist, &kmer_mul, out),
            8 => self.collect_output::<8>(read, &kmer_exist, &kmer_mul, out),
            _ => unreachable!(),
        }
    }
}

enum CollectorMap {
    W1(FlatXxhMap<Kmer<1>, u16>),
    W2(FlatXxhMap<Kmer<2>, u16>),
    W3(FlatXxhMap<Kmer<3>, u16>),
    W4(FlatXxhMap<Kmer<4>, u16>),
    W5(FlatXxhMap<Kmer<5>, u16>),
    W6(FlatXxhMap<Kmer<6>, u16>),
    W7(FlatXxhMap<Kmer<7>, u16>),
    W8(FlatXxhMap<Kmer<8>, u16>),
}

trait CollectorInsert<const WORDS: usize> {
    fn insert_key(&mut self, key: Kmer<WORDS>, multiplicity: u16);
}

macro_rules! impl_collector_insert {
    ($words:literal, $variant:ident) => {
        impl CollectorInsert<$words> for CollectorMap {
            fn insert_key(&mut self, key: Kmer<$words>, multiplicity: u16) {
                match self {
                    Self::$variant(map) => {
                        map.get_or_insert(key, multiplicity);
                    }
                    _ => unreachable!("collector key width does not match k-mer width"),
                }
            }
        }
    };
}

impl_collector_insert!(1, W1);
impl_collector_insert!(2, W2);
impl_collector_insert!(3, W3);
impl_collector_insert!(4, W4);
impl_collector_insert!(5, W5);
impl_collector_insert!(6, W6);
impl_collector_insert!(7, W7);
impl_collector_insert!(8, W8);

impl CollectorMap {
    fn new(k: usize) -> Self {
        match k.div_ceil(32) {
            1 => Self::W1(FlatXxhMap::new()),
            2 => Self::W2(FlatXxhMap::new()),
            3 => Self::W3(FlatXxhMap::new()),
            4 => Self::W4(FlatXxhMap::new()),
            5 => Self::W5(FlatXxhMap::new()),
            6 => Self::W6(FlatXxhMap::new()),
            7 => Self::W7(FlatXxhMap::new()),
            8 => Self::W8(FlatXxhMap::new()),
            _ => unreachable!(),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::W1(map) => map.len(),
            Self::W2(map) => map.len(),
            Self::W3(map) => map.len(),
            Self::W4(map) => map.len(),
            Self::W5(map) => map.len(),
            Self::W6(map) => map.len(),
            Self::W7(map) => map.len(),
            Self::W8(map) => map.len(),
        }
    }
}

pub struct KmerCollector {
    k: usize,
    output_prefix: PathBuf,
    collection: CollectorMap,
}

impl KmerCollector {
    pub fn new(k: usize, output_prefix: PathBuf) -> Self {
        Self {
            k,
            output_prefix,
            collection: CollectorMap::new(k),
        }
    }

    pub fn len(&self) -> usize {
        self.collection.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn insert(&mut self, kmer: impl AsRef<[u8]>, mul: u16) {
        let kmer = kmer.as_ref();
        assert_eq!(kmer.len(), self.k, "wrong iterative k-mer length");
        match &mut self.collection {
            CollectorMap::W1(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W2(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W3(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W4(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W5(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W6(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W7(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
            CollectorMap::W8(map) => {
                map.get_or_insert(Kmer::from_ascii(kmer), mul);
            }
        }
    }

    fn insert_kmer<const WORDS: usize>(&mut self, key: Kmer<WORDS>, multiplicity: u16)
    where
        CollectorMap: CollectorInsert<WORDS>,
    {
        CollectorMap::insert_key(&mut self.collection, key, multiplicity);
    }

    fn merge(&mut self, other: Self) {
        match (&mut self.collection, other.collection) {
            (CollectorMap::W1(target), CollectorMap::W1(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W2(target), CollectorMap::W2(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W3(target), CollectorMap::W3(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W4(target), CollectorMap::W4(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W5(target), CollectorMap::W5(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W6(target), CollectorMap::W6(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W7(target), CollectorMap::W7(source)) => {
                merge_collectors(target, source)
            }
            (CollectorMap::W8(target), CollectorMap::W8(source)) => {
                merge_collectors(target, source)
            }
            _ => unreachable!("iterative collectors have different k-mer sizes"),
        }
    }

    pub fn flush_to_file(&self) -> Result<(), String> {
        let words_per_edge = (self.k * 2 + 16).div_ceil(32);
        let file = File::create(suffixed_path(&self.output_prefix, ".edges.0"))
            .map_err(|error| error.to_string())?;
        let mut output = BufWriter::new(file);
        match &self.collection {
            CollectorMap::W1(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W2(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W3(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W4(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W5(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W6(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W7(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
            CollectorMap::W8(map) => write_collector_map(map, self.k, words_per_edge, &mut output)?,
        }
        output.flush().map_err(|error| error.to_string())?;

        let info = File::create(suffixed_path(&self.output_prefix, ".edges.info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info);
        writeln!(info, "kmer_size {}", self.k - 1).map_err(|error| error.to_string())?;
        writeln!(info, "words_per_edge {words_per_edge}").map_err(|error| error.to_string())?;
        writeln!(info, "num_files 1").map_err(|error| error.to_string())?;
        writeln!(info, "num_buckets 0").map_err(|error| error.to_string())?;
        writeln!(info, "num_edges {}", self.len()).map_err(|error| error.to_string())?;
        writeln!(info, "is_sorted 0").map_err(|error| error.to_string())?;
        info.flush().map_err(|error| error.to_string())
    }
}

fn merge_collectors<const WORDS: usize>(
    target: &mut FlatXxhMap<Kmer<WORDS>, u16>,
    source: FlatXxhMap<Kmer<WORDS>, u16>,
) {
    for (key, multiplicity) in source {
        target.get_or_insert(key, multiplicity);
    }
}

fn write_collector_map<const WORDS: usize>(
    map: &FlatXxhMap<Kmer<WORDS>, u16>,
    k: usize,
    words_per_edge: usize,
    output: &mut dyn Write,
) -> Result<(), String> {
    let mut entries = map.iter().collect::<Vec<_>>();
    entries.sort_unstable_by(|a, b| a.0.cmp(b.0));
    for (kmer, multiplicity) in entries {
        let mut buffer = vec![0_u32; words_per_edge];
        let mut word = 0_u32;
        let mut output_word = 0;
        for index in 0..k {
            word = (word << 2) | u32::from(kmer.base_at(k - 1 - index));
            if index % 16 == 15 {
                buffer[output_word] = word;
                output_word += 1;
                word = 0;
            }
        }
        let last_shift = if k % 16 == 0 { 0 } else { (16 - k % 16) * 2 };
        buffer[output_word] = word << last_shift;
        *buffer.last_mut().unwrap() |= u32::from(*multiplicity);
        for word in buffer {
            output
                .write_all(&word.to_le_bytes())
                .map_err(|error| error.to_string())?;
        }
    }
    Ok(())
}

pub fn run(options: &IterateOptions) -> Result<IterateStats, String> {
    validate(options)?;
    let mut index = ContigFlankIndex::new(options.kmer_k, options.step);
    for path in [&options.contig_file, &options.bubble_file] {
        let package = read_contigs(path)?;
        let multiplicities = vec![0.0; package.seq_count()];
        index.feed_batch_contigs(&package, &multiplicities);
    }
    let reads = read_binary_package(&options.read_file)?;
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

#[cfg(test)]
mod tests {
    use super::*;

    fn collector_entries(collector: &KmerCollector) -> Vec<(Kmer<1>, u16)> {
        let CollectorMap::W1(map) = &collector.collection else {
            panic!("expected one-word collector");
        };
        let mut entries = map
            .iter()
            .map(|(key, value)| (*key, *value))
            .collect::<Vec<_>>();
        entries.sort_unstable();
        entries
    }

    #[test]
    fn flank_info_matches_cpp_bitfield_layout() {
        assert_eq!(size_of::<FlankInfo>(), 12);
        for ext_len in [0, 1, 7, 28, 63] {
            let info = FlankInfo::new(0xf123_4567_89ab_cdef, ext_len, 3.5);
            assert_eq!(info.ext_len(), ext_len);
            assert_eq!(info.ext_seq(), 0x0123_4567_89ab_cdef & ((1_u64 << 58) - 1));
            assert_eq!(info.mul, 3.5);
        }
    }

    #[test]
    fn rolling_output_keys_match_substring_oracle() {
        let k = 3;
        let step = 2;
        let read = (0..80)
            .map(|index| ((index * 5 + index / 7 + 1) % 4) as u8)
            .collect::<Vec<_>>();
        let kmer_exist = (0..read.len())
            .map(|index| index % 5 != 1 && index % 7 != 3)
            .collect::<Vec<_>>();
        let mut kmer_mul = (0..read.len())
            .map(|index| (index % 4) as f32)
            .collect::<Vec<_>>();
        for position in 1..=read.len() - k - 1 {
            kmer_mul[position] += kmer_mul[position - 1];
        }

        let index = ContigFlankIndex::new(k, step);
        let mut expected = KmerCollector::new(k + step + 1, PathBuf::new());
        let mut reverse_new = vec![0; k + step + 1];
        let mut accumulated_len = 0;
        for position in 0..read.len() - k {
            accumulated_len = if kmer_exist[position] {
                accumulated_len + 1
            } else {
                0
            };
            if accumulated_len >= step + 1 {
                let new_kmer = &read[position - step..position + k + 1];
                for (i, base) in new_kmer.iter().rev().enumerate() {
                    reverse_new[i] = 3 - *base;
                }
                let canonical = if new_kmer < reverse_new.as_slice() {
                    new_kmer
                } else {
                    reverse_new.as_slice()
                };
                let subtract = if position >= step + 1 {
                    kmer_mul[position - step - 1]
                } else {
                    0.0
                };
                let mul = ((kmer_mul[position] - subtract) / (step + 1) as f32 + 0.5) as usize;
                expected.insert(canonical, mul.min(MAX_MULTIPLICITY as usize) as u16);
            }
        }

        let mut actual = KmerCollector::new(k + step + 1, PathBuf::new());
        assert!(index.collect_output::<1>(&read, &kmer_exist, &kmer_mul, &mut actual,));
        assert_eq!(collector_entries(&actual), collector_entries(&expected));
    }
}
