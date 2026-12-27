use std::cmp::Ordering;
use std::collections::HashMap;

const NUM_WORDS: usize = 9;
const NUM_BUCKETS: usize = 1 << 12;
const LOCK_FLAG: u16 = 0x2000;
const LOCK_MASK: u16 = 0x1fff;
const DEAD_FLAG: u16 = 0x8000;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
struct IdbaKmer {
    data: [u64; NUM_WORDS],
}

impl IdbaKmer {
    fn new(k: usize) -> Self {
        let mut result = Self {
            data: [0; NUM_WORDS],
        };
        result.resize(k);
        result
    }

    fn from_sequence(sequence: &[u8], offset: usize, k: usize) -> Self {
        let mut result = Self::new(k);
        for index in 0..k {
            result.set_base(index, sequence[offset + index]);
        }
        result
    }

    fn size(&self) -> usize {
        (self.data[NUM_WORDS - 1] >> 48) as usize
    }

    fn resize(&mut self, k: usize) {
        self.data[NUM_WORDS - 1] =
            (self.data[NUM_WORDS - 1] & 0x0000_ffff_ffff_ffff) | ((k as u64) << 48);
    }

    fn base(&self, index: usize) -> u8 {
        ((self.data[index >> 5] >> ((index & 31) << 1)) & 3) as u8
    }

    fn set_base(&mut self, index: usize, base: u8) {
        let shift = (index & 31) << 1;
        let word = &mut self.data[index >> 5];
        *word = (*word & !(3_u64 << shift)) | (u64::from(base & 3) << shift);
    }

    fn shift_append(&mut self, base: u8) {
        let k = self.size();
        let used = (k + 31) >> 5;
        self.resize(0);
        for index in 0..used - 1 {
            self.data[index] = (self.data[index] >> 2) | (self.data[index + 1] << 62);
        }
        self.data[used - 1] =
            (self.data[used - 1] >> 2) | (u64::from(base & 3) << (((k - 1) & 31) << 1));
        self.resize(k);
    }

    fn reverse_complement(&mut self) {
        let k = self.size();
        let used = (k + 31) >> 5;
        self.resize(0);
        for word in &mut self.data[..used] {
            *word = reverse_complement_word(*word);
        }
        self.data[..used].reverse();
        if k & 31 != 0 {
            let offset = (32 - (k & 31)) << 1;
            for index in 0..used - 1 {
                self.data[index] =
                    (self.data[index] >> offset) | (self.data[index + 1] << (64 - offset));
            }
            self.data[used - 1] >>= offset;
        }
        self.resize(k);
    }

    fn reversed(mut self) -> Self {
        self.reverse_complement();
        self
    }

    fn unique_format(self) -> Self {
        let reverse = self.reversed();
        if self < reverse { self } else { reverse }
    }

    fn is_palindrome(&self) -> bool {
        self.reversed() == *self
    }

    fn sequence(&self) -> Vec<u8> {
        (0..self.size()).map(|index| self.base(index)).collect()
    }

    fn hash(&self) -> u64 {
        let mut bytes = [0_u8; NUM_WORDS * 8];
        for (index, word) in self.data.iter().enumerate() {
            bytes[index * 8..index * 8 + 8].copy_from_slice(&word.to_le_bytes());
        }
        xxh3_72(&bytes)
    }
}

impl Ord for IdbaKmer {
    fn cmp(&self, other: &Self) -> Ordering {
        for index in (0..NUM_WORDS).rev() {
            let ordering = self.data[index].cmp(&other.data[index]);
            if ordering != Ordering::Equal {
                return ordering;
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for IdbaKmer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn reverse_complement_word(word: u64) -> u64 {
    let swapped = ((word & 0x5555_5555_5555_5555) << 1) | ((word & 0xaaaa_aaaa_aaaa_aaaa) >> 1);
    !swapped.reverse_bits()
}

const PRIME64_1: u64 = 0x9e37_79b1_85eb_ca87;
const PRIME64_3: u64 = 0x1656_67b1_9e37_79f9;
const SECRET: [u32; 44] = [
    0xb8fe6c39, 0x23a44bbe, 0x7c01812c, 0xf721ad1c, 0xded46de9, 0x839097db, 0x7240a4a4, 0xb7b3671f,
    0xcb79e64e, 0xccc0e578, 0x825ad07d, 0xccff7221, 0xb8084674, 0xf743248e, 0xe03590e6, 0x813a264c,
    0x3c2852bb, 0x91c300cb, 0x88d0658b, 0x1b532ea3, 0x71644897, 0xa20df94e, 0x3819ef46, 0xa9deacd8,
    0xa8fa763f, 0xe39c343f, 0xf9dcbbc7, 0xc70b4f1d, 0x8a51e04b, 0xcdb45931, 0xc89f7ec9, 0xd9787364,
    0xeac5ac83, 0x34d3ebc3, 0xc581a0ff, 0xfa1363eb, 0x170ddd51, 0xb7f0da49, 0xd3165526, 0x29d4689e,
    0x2b16be58, 0x7d47a1fc, 0x8ff8b8d1, 0x7ad031ce,
];

fn secret_word(offset: usize) -> u64 {
    let index = offset / 4;
    u64::from(SECRET[index]) | (u64::from(SECRET[index + 1]) << 32)
}

fn read_u64(bytes: &[u8], offset: usize) -> u64 {
    u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap())
}

fn mul_fold(left: u64, right: u64) -> u64 {
    let product = u128::from(left) * u128::from(right);
    product as u64 ^ (product >> 64) as u64
}

fn mix16(bytes: &[u8], data_offset: usize, secret_offset: usize) -> u64 {
    mul_fold(
        read_u64(bytes, data_offset) ^ secret_word(secret_offset),
        read_u64(bytes, data_offset + 8) ^ secret_word(secret_offset + 8),
    )
}

fn xxh3_72(bytes: &[u8; NUM_WORDS * 8]) -> u64 {
    let mut acc = 72_u64.wrapping_mul(PRIME64_1);
    acc = acc.wrapping_add(mix16(bytes, 32, 64));
    acc = acc.wrapping_add(mix16(bytes, 24, 80));
    acc = acc.wrapping_add(mix16(bytes, 16, 32));
    acc = acc.wrapping_add(mix16(bytes, 40, 48));
    acc = acc.wrapping_add(mix16(bytes, 0, 0));
    acc = acc.wrapping_add(mix16(bytes, 56, 16));
    acc ^= acc >> 37;
    acc = acc.wrapping_mul(PRIME64_3);
    acc ^ (acc >> 32)
}

#[derive(Clone, Copy, Debug)]
struct HashVertex {
    key: IdbaKmer,
    count: i32,
    in_edges: u8,
    out_edges: u8,
    status: u16,
}

impl HashVertex {
    fn new(key: IdbaKmer) -> Self {
        Self {
            key,
            count: 0,
            in_edges: 0,
            out_edges: 0,
            status: 0,
        }
    }
}

struct HashTable {
    vertices: Vec<HashVertex>,
    buckets: Vec<Vec<usize>>,
}

impl HashTable {
    fn new() -> Self {
        Self {
            vertices: Vec::new(),
            buckets: vec![Vec::new(); NUM_BUCKETS],
        }
    }

    fn clear(&mut self) {
        self.vertices.clear();
        for bucket in &mut self.buckets {
            bucket.clear();
        }
    }

    fn bucket_index(&self, key: IdbaKmer) -> usize {
        key.hash() as usize & (self.buckets.len() - 1)
    }

    fn rehash_if_needed(&mut self, capacity: usize) {
        if capacity <= self.buckets.len() * 2 {
            return;
        }
        let mut new_count = self.buckets.len();
        while capacity > new_count * 2 {
            new_count *= 2;
        }
        let old = std::mem::replace(&mut self.buckets, vec![Vec::new(); new_count]);
        for bucket in old {
            for id in bucket {
                let index = self.bucket_index(self.vertices[id].key);
                self.buckets[index].insert(0, id);
            }
        }
    }

    fn find(&self, key: IdbaKmer) -> Option<usize> {
        let bucket = &self.buckets[self.bucket_index(key)];
        bucket
            .iter()
            .copied()
            .find(|id| self.vertices[*id].key == key)
    }

    fn find_or_insert(&mut self, key: IdbaKmer) -> usize {
        self.rehash_if_needed(self.vertices.len());
        if let Some(id) = self.find(key) {
            return id;
        }
        let id = self.vertices.len();
        self.vertices.push(HashVertex::new(key));
        let bucket = self.bucket_index(key);
        self.buckets[bucket].insert(0, id);
        id
    }

    fn order(&self) -> Vec<usize> {
        self.buckets
            .iter()
            .flat_map(|bucket| bucket.iter().copied())
            .collect()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct HashAdaptor {
    id: usize,
    reverse: bool,
}

struct HashGraph {
    table: HashTable,
    k: usize,
}

impl HashGraph {
    fn new() -> Self {
        Self {
            table: HashTable::new(),
            k: 0,
        }
    }

    fn clear(&mut self) {
        self.table.clear();
    }

    fn insert_kmers(&mut self, sequence: &[u8], count: bool) {
        if sequence.len() < self.k {
            return;
        }
        let mut kmer = IdbaKmer::new(self.k);
        let mut valid_len = 0_usize;
        for (index, base) in sequence.iter().copied().enumerate() {
            kmer.shift_append(base);
            valid_len = if base < 4 { valid_len + 1 } else { 0 };
            if valid_len < self.k {
                continue;
            }
            let key = kmer.unique_format();
            let id = self.table.find_or_insert(key);
            let reverse = kmer != key;
            let vertex = &mut self.table.vertices[id];
            if count {
                vertex.count = vertex.count.wrapping_add(1);
            }
            if valid_len > self.k && sequence[index - self.k] < 4 {
                let edge = 3 - sequence[index - self.k];
                if reverse {
                    vertex.out_edges |= 1 << edge;
                } else {
                    vertex.in_edges |= 1 << edge;
                }
            }
            if index + 1 < sequence.len() && sequence[index + 1] < 4 {
                let edge = sequence[index + 1];
                if reverse {
                    vertex.in_edges |= 1 << edge;
                } else {
                    vertex.out_edges |= 1 << edge;
                }
            }
        }
    }

    fn find_adaptor(&self, kmer: IdbaKmer) -> Option<HashAdaptor> {
        let key = kmer.unique_format();
        self.table.find(key).map(|id| HashAdaptor {
            id,
            reverse: kmer != key,
        })
    }

    fn kmer(&self, adaptor: HashAdaptor) -> IdbaKmer {
        let key = self.table.vertices[adaptor.id].key;
        if adaptor.reverse { key.reversed() } else { key }
    }

    fn edges(&self, adaptor: HashAdaptor, outgoing: bool) -> u8 {
        let vertex = &self.table.vertices[adaptor.id];
        match (adaptor.reverse, outgoing) {
            (false, false) => vertex.in_edges,
            (false, true) => vertex.out_edges,
            (true, false) => vertex.out_edges,
            (true, true) => vertex.in_edges,
        }
    }

    fn next(&self, current: HashAdaptor) -> Option<HashAdaptor> {
        let outgoing = self.edges(current, true);
        if outgoing.count_ones() != 1 {
            return None;
        }
        let mut kmer = self.kmer(current);
        kmer.shift_append(outgoing.trailing_zeros() as u8);
        let next = self.find_adaptor(kmer)?;
        if kmer.is_palindrome() || self.edges(next, false).count_ones() != 1 {
            None
        } else {
            Some(next)
        }
    }

    fn coverage_threshold(&self, local_range: usize) -> f64 {
        if self.table.vertices.is_empty() {
            return 0.0;
        }
        let mut histogram = std::collections::BTreeMap::<i32, usize>::new();
        for vertex in &self.table.vertices {
            *histogram.entry(vertex.count).or_default() += 1;
        }
        let size = self.table.vertices.len();
        let fraction = 1.0 - local_range as f64 / size as f64;
        let half = if fraction <= 0.0 {
            0
        } else {
            (size as f64 * fraction) as usize
        };
        let mut sum = 0;
        for (value, count) in histogram {
            sum += count;
            if sum > half {
                return f64::from(value);
            }
        }
        0.0
    }

    fn assemble(&mut self) -> Vec<Contig> {
        let mut result = Vec::new();
        for id in self.table.order() {
            let start = HashAdaptor { id, reverse: false };
            if !lock(&mut self.table.vertices[id].status, 0, false) {
                continue;
            }
            let mut builder = ContigBuilder::default();
            builder.append_hash(self, start);
            if !self.table.vertices[id].key.is_palindrome() {
                let mut discard = false;
                for strand in 0..2 {
                    let mut current = HashAdaptor {
                        id,
                        reverse: strand == 1,
                    };
                    loop {
                        let Some(next) = self.next(current) else {
                            break;
                        };
                        let next_sequence = self.kmer(next).sequence();
                        let builder_sequence = &builder.sequence;
                        if builder_sequence.len() >= self.k {
                            let reverse = self.kmer(next).reversed().sequence();
                            if builder_sequence[builder_sequence.len() - self.k..] == reverse {
                                break;
                            }
                            if builder_sequence[..self.k] == next_sequence {
                                discard = true;
                                break;
                            }
                        }
                        if !lock(&mut self.table.vertices[next.id].status, 0, true) {
                            discard = true;
                            break;
                        }
                        builder.append_hash(self, next);
                        current = next;
                    }
                    if discard {
                        break;
                    }
                    builder.reverse_complement();
                }
                if discard {
                    continue;
                }
            }
            result.push(Contig {
                sequence: builder.sequence,
                info: builder.info,
            });
        }
        for vertex in &mut self.table.vertices {
            vertex.status = 0;
        }
        result
    }
}

fn lock(status: &mut u16, id: u16, preempt: bool) -> bool {
    let old = *status;
    if preempt {
        let old_id = if old & LOCK_FLAG != 0 {
            (old & LOCK_MASK) as i32
        } else {
            -1
        };
        if old_id >= i32::from(id) {
            return false;
        }
    } else if old & LOCK_FLAG != 0 {
        return false;
    }
    *status = (old & !LOCK_MASK) | LOCK_FLAG | id;
    true
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct ContigInfo {
    in_edges: u8,
    out_edges: u8,
    kmer_size: u16,
    kmer_count: u32,
    counts: Vec<u32>,
}

impl ContigInfo {
    pub fn in_edges(&self) -> u8 {
        self.in_edges
    }

    pub fn out_edges(&self) -> u8 {
        self.out_edges
    }

    pub fn kmer_size(&self) -> u16 {
        self.kmer_size
    }

    pub fn kmer_count(&self) -> u32 {
        self.kmer_count
    }

    pub fn counts(&self) -> &[u32] {
        &self.counts
    }

    fn reverse_complement(&mut self) {
        std::mem::swap(&mut self.in_edges, &mut self.out_edges);
        self.counts.reverse();
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Contig {
    pub sequence: Vec<u8>,
    pub info: ContigInfo,
}

#[derive(Default)]
struct ContigBuilder {
    sequence: Vec<u8>,
    info: ContigInfo,
}

impl ContigBuilder {
    fn append_hash(&mut self, graph: &HashGraph, adaptor: HashAdaptor) {
        let vertex = &graph.table.vertices[adaptor.id];
        let in_edges = graph.edges(adaptor, false);
        let out_edges = graph.edges(adaptor, true);
        if self.sequence.is_empty() {
            self.sequence = graph.kmer(adaptor).sequence();
            self.info.in_edges = in_edges;
            self.info.out_edges = out_edges;
            self.info.kmer_size = self.sequence.len() as u16;
            self.info.kmer_count = vertex.count as u32;
            self.info.counts = vec![vertex.count as u32];
        } else {
            let kmer = graph.kmer(adaptor);
            self.sequence.push(kmer.base(kmer.size() - 1));
            self.info.out_edges = out_edges;
            self.info.kmer_count = self.info.kmer_count.wrapping_add(vertex.count as u32);
            self.info.counts.push(vertex.count as u32);
        }
    }

    fn append_contig(&mut self, graph: &ContigGraph, adaptor: ContigAdaptor, distance: i32) {
        let sequence = graph.sequence(adaptor);
        let in_edges = graph.edges(adaptor, false);
        let out_edges = graph.edges(adaptor, true);
        let kmer_count = graph.vertices[adaptor.id].info.kmer_count;
        let counts = graph.counts(adaptor);
        if self.sequence.is_empty() {
            self.sequence = sequence;
            self.info.in_edges = in_edges;
            self.info.out_edges = out_edges;
            self.info.kmer_size = graph.vertices[adaptor.id].info.kmer_size;
            self.info.kmer_count = kmer_count;
            self.info.counts = counts;
        } else if distance <= 0 {
            let overlap = (-distance) as usize;
            self.sequence
                .extend_from_slice(&sequence[overlap.min(sequence.len())..]);
            self.info.out_edges = out_edges;
            self.info.kmer_count = self.info.kmer_count.wrapping_add(kmer_count);
            let start = ((-distance - i32::from(self.info.kmer_size) + 1).max(0) as usize)
                .min(counts.len());
            self.info.counts.extend_from_slice(&counts[start..]);
        } else {
            self.sequence
                .extend(std::iter::repeat_n(4, distance as usize));
            self.sequence.extend_from_slice(&sequence);
            self.info.out_edges = out_edges;
            self.info.kmer_count = self.info.kmer_count.wrapping_add(kmer_count);
            self.info
                .counts
                .extend(std::iter::repeat_n(0, distance as usize));
            self.info.counts.extend_from_slice(&counts);
        }
    }

    fn reverse_complement(&mut self) {
        reverse_complement_encoded(&mut self.sequence);
        self.info.reverse_complement();
    }
}

fn reverse_complement_encoded(sequence: &mut [u8]) {
    sequence.reverse();
    for base in sequence {
        if *base < 4 {
            *base = 3 - *base;
        }
    }
}

#[derive(Clone)]
struct ContigVertex {
    sequence: Vec<u8>,
    info: ContigInfo,
    status: u16,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ContigAdaptor {
    id: usize,
    reverse: bool,
}

impl ContigAdaptor {
    fn reversed(mut self) -> Self {
        self.reverse = !self.reverse;
        self
    }
}

#[derive(Clone, Default)]
struct ContigPath {
    nodes: Vec<ContigAdaptor>,
    distances: Vec<i32>,
}

impl ContigPath {
    fn append(&mut self, node: ContigAdaptor, distance: i32) {
        self.nodes.push(node);
        if self.nodes.len() > 1 {
            self.distances.push(distance);
        }
    }

    fn pop(&mut self) {
        self.nodes.pop();
        self.distances.pop();
    }

    fn reverse_complement(&mut self) {
        self.nodes.reverse();
        for node in &mut self.nodes {
            *node = node.reversed();
        }
        self.distances.reverse();
    }

    fn kmer_count(&self, graph: &ContigGraph) -> u64 {
        self.nodes
            .iter()
            .map(|node| u64::from(graph.vertices[node.id].info.kmer_count))
            .sum()
    }

    fn internal_size(&self, graph: &ContigGraph) -> i32 {
        if self.nodes.len() <= 1 {
            return self.nodes.len() as i32;
        }
        let mut size = graph.k as i32 + 1;
        for node in &self.nodes[1..self.nodes.len() - 1] {
            size += graph.vertices[node.id].sequence.len() as i32;
        }
        size + self.distances.iter().sum::<i32>()
    }
}

struct ContigGraph {
    vertices: Vec<ContigVertex>,
    k: usize,
    begin_map: HashMap<IdbaKmer, usize>,
}

impl ContigGraph {
    fn new() -> Self {
        Self {
            vertices: Vec::new(),
            k: 0,
            begin_map: HashMap::new(),
        }
    }

    fn clear(&mut self) {
        self.vertices.clear();
        self.begin_map.clear();
    }

    fn initialize(&mut self, contigs: Vec<Contig>) {
        self.vertices = contigs
            .into_iter()
            .map(|contig| ContigVertex {
                sequence: contig.sequence,
                info: contig.info,
                status: 0,
            })
            .collect();
        self.refresh_edges();
    }

    fn sequence(&self, adaptor: ContigAdaptor) -> Vec<u8> {
        let mut sequence = self.vertices[adaptor.id].sequence.clone();
        if adaptor.reverse {
            reverse_complement_encoded(&mut sequence);
        }
        sequence
    }

    fn counts(&self, adaptor: ContigAdaptor) -> Vec<u32> {
        let mut counts = self.vertices[adaptor.id].info.counts.clone();
        if adaptor.reverse {
            counts.reverse();
        }
        counts
    }

    fn edges(&self, adaptor: ContigAdaptor, outgoing: bool) -> u8 {
        let info = &self.vertices[adaptor.id].info;
        match (adaptor.reverse, outgoing) {
            (false, false) => info.in_edges,
            (false, true) => info.out_edges,
            (true, false) => info.out_edges,
            (true, true) => info.in_edges,
        }
    }

    fn set_edges(&mut self, adaptor: ContigAdaptor, outgoing: bool, value: u8) {
        let info = &mut self.vertices[adaptor.id].info;
        match (adaptor.reverse, outgoing) {
            (false, false) => info.in_edges = value,
            (false, true) => info.out_edges = value,
            (true, false) => info.out_edges = value,
            (true, true) => info.in_edges = value,
        }
    }

    fn begin_kmer(&self, adaptor: ContigAdaptor) -> IdbaKmer {
        let vertex = &self.vertices[adaptor.id];
        if adaptor.reverse {
            IdbaKmer::from_sequence(&vertex.sequence, vertex.sequence.len() - self.k, self.k)
                .reversed()
        } else {
            IdbaKmer::from_sequence(&vertex.sequence, 0, self.k)
        }
    }

    fn end_kmer(&self, adaptor: ContigAdaptor) -> IdbaKmer {
        let vertex = &self.vertices[adaptor.id];
        if adaptor.reverse {
            IdbaKmer::from_sequence(&vertex.sequence, 0, self.k).reversed()
        } else {
            IdbaKmer::from_sequence(&vertex.sequence, vertex.sequence.len() - self.k, self.k)
        }
    }

    fn find_begin(&self, kmer: IdbaKmer) -> Option<ContigAdaptor> {
        let key = kmer.unique_format();
        let id = *self.begin_map.get(&key)?;
        let forward = ContigAdaptor { id, reverse: false };
        if self.begin_kmer(forward) == kmer {
            return Some(forward);
        }
        let reverse = forward.reversed();
        if self.begin_kmer(reverse) == kmer {
            return Some(reverse);
        }
        None
    }

    fn neighbor(&self, current: ContigAdaptor, base: u8) -> Option<ContigAdaptor> {
        let mut kmer = self.end_kmer(current);
        kmer.shift_append(base);
        self.find_begin(kmer)
    }

    fn refresh_edges(&mut self) {
        self.begin_map.clear();
        self.begin_map.reserve(self.vertices.len() * 2);
        for id in 0..self.vertices.len() {
            for strand in 0..2 {
                let current = ContigAdaptor {
                    id,
                    reverse: strand == 1,
                };
                let key = self.begin_kmer(current).unique_format();
                self.begin_map.insert(key, id);
            }
        }
        for id in 0..self.vertices.len() {
            for strand in 0..2 {
                let current = ContigAdaptor {
                    id,
                    reverse: strand == 1,
                };
                for base in 0..4 {
                    if self.edges(current, true) & (1 << base) != 0
                        && self.neighbor(current, base).is_none()
                    {
                        self.set_edges(current, true, self.edges(current, true) & !(1 << base));
                    }
                }
            }
            if self.vertices[id].sequence.len() == self.k
                && is_palindrome(&self.vertices[id].sequence)
            {
                let outgoing = self.vertices[id].info.out_edges;
                self.vertices[id].info.in_edges = outgoing;
                self.vertices[id].info.out_edges = outgoing;
            }
        }
    }

    fn refresh(&mut self) {
        let mut index = 0;
        for id in 0..self.vertices.len() {
            if self.vertices[id].status & DEAD_FLAG == 0 {
                self.vertices.swap(index, id);
                index += 1;
            }
        }
        self.vertices.truncate(index);
        self.refresh_edges();
    }

    fn next(&self, current: ContigAdaptor) -> Option<ContigAdaptor> {
        let outgoing = self.edges(current, true);
        if outgoing.count_ones() != 1 {
            return None;
        }
        let next = self.neighbor(current, outgoing.trailing_zeros() as u8)?;
        if self.edges(next, false).count_ones() != 1 {
            return None;
        }
        let vertex = &self.vertices[next.id];
        if vertex.sequence.len() == self.k && is_palindrome(&vertex.sequence) {
            None
        } else {
            Some(next)
        }
    }

    fn assemble(&mut self) -> Vec<Contig> {
        let mut result = Vec::new();
        for id in 0..self.vertices.len() {
            if self.vertices[id].sequence.len() == self.k
                && is_palindrome(&self.vertices[id].sequence)
            {
                lock(&mut self.vertices[id].status, 1, false);
                let vertex = &self.vertices[id];
                result.push(Contig {
                    sequence: vertex.sequence.clone(),
                    info: ContigInfo {
                        in_edges: vertex.info.in_edges,
                        out_edges: vertex.info.out_edges,
                        kmer_size: 0,
                        kmer_count: vertex.info.kmer_count,
                        counts: Vec::new(),
                    },
                });
            }
        }
        'starts: for id in 0..self.vertices.len() {
            if !lock(&mut self.vertices[id].status, 0, false) {
                continue;
            }
            let mut path = ContigPath::default();
            path.append(ContigAdaptor { id, reverse: false }, 0);
            for _strand in 0..2 {
                loop {
                    let current = *path.nodes.last().unwrap();
                    let Some(next) = self.next(current) else {
                        break;
                    };
                    if path.nodes.last().unwrap().id == next.id {
                        break;
                    }
                    if path.nodes[0].id == next.id {
                        continue 'starts;
                    }
                    if !lock(&mut self.vertices[next.id].status, 0, true) {
                        continue 'starts;
                    }
                    path.append(next, -(self.k as i32) + 1);
                }
                path.reverse_complement();
            }
            let mut builder = ContigBuilder::default();
            for (index, node) in path.nodes.iter().copied().enumerate() {
                let distance = if index == 0 {
                    0
                } else {
                    path.distances[index - 1]
                };
                builder.append_contig(self, node, distance);
            }
            result.push(Contig {
                sequence: builder.sequence,
                info: builder.info,
            });
        }
        for vertex in &mut self.vertices {
            vertex.status = 0;
        }
        result
    }

    fn merge_simple_paths(&mut self) {
        let contigs = self.assemble();
        self.initialize(contigs);
    }

    fn trim(&mut self, min_length: usize) {
        for id in 0..self.vertices.len() {
            let vertex = &self.vertices[id];
            if vertex.sequence.len() == self.k && is_palindrome(&vertex.sequence) {
                continue;
            }
            let incoming = vertex.info.in_edges.count_ones() as usize;
            let outgoing = vertex.info.out_edges.count_ones() as usize;
            if (incoming == 0 || outgoing == 0)
                && vertex.sequence.len() < min_length + self.k - 1
                && incoming + outgoing <= 1
            {
                self.vertices[id].status |= DEAD_FLAG;
            }
        }
        self.refresh();
        self.merge_simple_paths();
    }

    fn remove_dead_end(&mut self, min_length: usize) {
        let mut length = 1;
        loop {
            length = (2 * length).min(min_length);
            self.trim(length);
            if length == min_length {
                break;
            }
        }
        self.trim(min_length);
    }

    fn add_edge(&mut self, from: ContigAdaptor, to: ContigAdaptor) {
        let base = self.sequence(to)[self.k - 1];
        self.set_edges(from, true, self.edges(from, true) | (1 << base));
        let reverse_from = to.reversed();
        let reverse_to = from.reversed();
        let base = self.sequence(reverse_to)[self.k - 1];
        self.set_edges(
            reverse_from,
            true,
            self.edges(reverse_from, true) | (1 << base),
        );
    }

    fn remove_bubbles(&mut self) {
        let mut candidates = Vec::new();
        for id in 0..self.vertices.len() {
            for strand in 0..2 {
                let current = ContigAdaptor {
                    id,
                    reverse: strand == 1,
                };
                if self.edges(current, true).count_ones() > 1
                    && self.vertices[id].sequence.len() > self.k
                {
                    let branch = BranchGroup::search(self, current, 4, self.k + 2);
                    if let Some(branch) = branch {
                        let begin = branch.end.reversed();
                        let end = branch.begin.reversed();
                        if BranchGroup::search(self, begin, 4, self.k + 2)
                            .is_some_and(|reverse| reverse.end == end)
                        {
                            candidates.push(current);
                        }
                    }
                }
            }
        }
        for current in candidates {
            if self.edges(current, true).count_ones() <= 1 {
                continue;
            }
            let Some(branch) = BranchGroup::search(self, current, 4, self.k + 2) else {
                continue;
            };
            let begin = branch.end.reversed();
            let end = branch.begin.reversed();
            if BranchGroup::search(self, begin, 4, self.k + 2)
                .is_some_and(|reverse| reverse.end == end)
            {
                branch.merge(self);
            }
        }
        self.refresh();
        self.merge_simple_paths();
    }

    fn remove_low_coverage(&mut self, min_cover: f64, min_length: usize) {
        for id in 0..self.vertices.len() {
            let vertex = &self.vertices[id];
            let incoming = vertex.info.in_edges.count_ones();
            let outgoing = vertex.info.out_edges.count_ones();
            if vertex.sequence.len() < min_length + self.k - 1
                && ((incoming <= 1 && outgoing <= 1) || incoming == 0 || outgoing == 0)
            {
                let denominator = vertex.sequence.len() - vertex.info.kmer_size as usize + 1;
                let coverage = f64::from(vertex.info.kmer_count) / denominator as f64;
                if coverage < min_cover {
                    self.vertices[id].status |= DEAD_FLAG;
                }
            }
        }
        self.refresh();
        self.merge_simple_paths();
    }

    fn iterate_coverage(&mut self, min_length: usize, min_cover: f64, max_cover: f64) {
        let mut threshold = min_cover.min(max_cover);
        loop {
            self.remove_low_coverage(threshold, min_length);
            threshold *= 1.1;
            if threshold >= max_cover {
                break;
            }
        }
    }
}

fn is_palindrome(sequence: &[u8]) -> bool {
    (0..sequence.len().div_ceil(2))
        .all(|index| sequence[index] + sequence[sequence.len() - 1 - index] == 3)
}

struct BranchGroup {
    begin: ContigAdaptor,
    end: ContigAdaptor,
    branches: Vec<ContigPath>,
}

impl BranchGroup {
    fn search(
        graph: &ContigGraph,
        begin: ContigAdaptor,
        max_branches: usize,
        max_length: usize,
    ) -> Option<Self> {
        let mut initial = ContigPath::default();
        initial.append(begin, 0);
        let mut branches = vec![initial];
        if graph.edges(begin, true).count_ones() <= 1
            || graph.edges(begin, true).count_ones() as usize > max_branches
            || graph.vertices[begin.id].sequence.len() == graph.k
        {
            return None;
        }
        let mut end = begin;
        let mut converged = false;
        for _ in 1..max_length {
            let num_branches = branches.len();
            let mut extended = false;
            for index in 0..num_branches {
                if branches[index].internal_size(graph) >= max_length as i32 {
                    continue;
                }
                let current = *branches[index].nodes.last().unwrap();
                if graph.edges(current, true) == 0 {
                    return None;
                }
                let mut path = branches[index].clone();
                let mut first = true;
                for base in 0..4 {
                    if graph.edges(current, true) & (1 << base) == 0 {
                        continue;
                    }
                    let next = graph.neighbor(current, base)?;
                    if graph.vertices[next.id].status & DEAD_FLAG != 0 {
                        return None;
                    }
                    if first {
                        branches[index].append(next, -(graph.k as i32) + 1);
                        first = false;
                    } else {
                        if branches.len() == max_branches {
                            return None;
                        }
                        path.append(next, -(graph.k as i32) + 1);
                        branches.push(path.clone());
                        path.pop();
                    }
                    extended = true;
                }
            }
            end = *branches[0].nodes.last().unwrap();
            if graph.vertices[end.id].sequence.len() > graph.k {
                converged = branches.iter().all(|branch| {
                    branch.nodes.last() == Some(&end)
                        && branch.internal_size(graph) == max_length as i32
                });
                if converged {
                    break;
                }
            }
            if !extended {
                break;
            }
        }
        if converged && begin != end {
            Some(Self {
                begin,
                end,
                branches,
            })
        } else {
            None
        }
    }

    fn merge(self, graph: &mut ContigGraph) {
        let mut best = 0;
        for index in 1..self.branches.len() {
            if self.branches[index].kmer_count(graph) > self.branches[best].kmer_count(graph) {
                best = index;
            }
        }
        for path in &self.branches {
            let front = path.nodes[0];
            let back = *path.nodes.last().unwrap();
            graph.set_edges(front, true, 0);
            graph.set_edges(back, false, 0);
            for node in &path.nodes[1..path.nodes.len() - 1] {
                graph.set_edges(*node, false, 0);
                graph.set_edges(*node, true, 0);
                graph.vertices[node.id].status |= DEAD_FLAG;
            }
        }
        let path = &self.branches[best];
        for node in &path.nodes[1..path.nodes.len() - 1] {
            graph.vertices[node.id].status &= !DEAD_FLAG;
        }
        for index in 0..path.nodes.len() - 1 {
            graph.add_edge(path.nodes[index], path.nodes[index + 1]);
        }
    }
}

pub fn launch_idba(
    reads: &[Vec<u8>],
    contig_end: &[u8],
    mink: u32,
    maxk: u32,
    step: u32,
) -> Vec<Contig> {
    let reads = reads
        .iter()
        .map(|read| encode_sequence(read))
        .collect::<Vec<_>>();
    let contig_end = encode_sequence(contig_end);
    let local_range = contig_end.len();
    let max_read_len = reads.iter().map(Vec::len).max().unwrap_or(0) as u32;
    let mut hash_graph = HashGraph::new();
    let mut contig_graph = ContigGraph::new();
    let mut out_contigs: Vec<Contig> = Vec::new();
    let mut k = mink;
    while k <= maxk.min(max_read_len) {
        hash_graph.clear();
        hash_graph.k = k as usize;
        for read in &reads {
            if read.len() >= k as usize {
                hash_graph.insert_kmers(read, true);
            }
        }
        let threshold = hash_graph.coverage_threshold(local_range);
        hash_graph.insert_kmers(&contig_end, true);
        for contig in &out_contigs {
            hash_graph.insert_kmers(&contig.sequence, false);
        }
        out_contigs = hash_graph.assemble();

        contig_graph.clear();
        contig_graph.k = k as usize;
        contig_graph.initialize(out_contigs);
        contig_graph.remove_dead_end(k as usize * 2);
        contig_graph.remove_bubbles();
        contig_graph.iterate_coverage(k as usize * 2, 1.0, threshold);
        out_contigs = contig_graph.assemble();
        if out_contigs.len() == 1 {
            break;
        }
        k = k.wrapping_add(step);
        if step == 0 {
            break;
        }
    }
    for contig in &mut out_contigs {
        contig.sequence = decode_sequence(&contig.sequence);
    }
    out_contigs
}

fn encode_sequence(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .map(|base| match base {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        })
        .collect()
}

fn decode_sequence(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .map(|base| {
            if *base < 4 {
                b"ACGT"[*base as usize]
            } else {
                b'N'
            }
        })
        .collect()
}
