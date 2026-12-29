use crate::MAX_K;
use crate::flat_hash::FlatXxhMap;
use crate::forward_lookup::ForwardLookup;
use crate::rank_select::PackedRankSelect;
use rayon::prelude::*;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

pub const NULL_ID: usize = usize::MAX;
pub const EDGE_NULL_ID: u64 = u64::MAX;
pub const MAX_MULTIPLICITY: u16 = u16::MAX;
pub const MAX_SMALL_MUL: u8 = u8::MAX - 1;
pub const SMALL_MUL_SENTINEL: u8 = u8::MAX;
const W_ALPHABET_SIZE: usize = 9;
const ALPHABET_SIZE: usize = 4;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct SdbgItem {
    pub w: u8,
    pub last: u8,
    pub tip: u8,
    pub mul: u8,
}

impl SdbgItem {
    pub const fn new(w: u8, last: u8, tip: u8, mul: u8) -> Self {
        Self { w, last, tip, mul }
    }

    pub const fn from_u16(value: u16) -> Self {
        Self {
            w: (value & 0x0f) as u8,
            last: ((value >> 4) & 1) as u8,
            tip: ((value >> 5) & 1) as u8,
            mul: (value >> 8) as u8,
        }
    }

    pub const fn from_le_bytes(bytes: [u8; 2]) -> Self {
        Self::from_u16(u16::from_le_bytes(bytes))
    }

    pub const fn to_u16(self) -> u16 {
        ((self.w & 0x0f) as u16)
            | (((self.last & 1) as u16) << 4)
            | (((self.tip & 1) as u16) << 5)
            | ((self.mul as u16) << 8)
    }

    pub const fn to_le_bytes(self) -> [u8; 2] {
        self.to_u16().to_le_bytes()
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SdbgBucketRecord {
    pub file_id: usize,
    pub bucket_id: usize,
    pub accumulate_item_count: usize,
    pub accumulate_tip_count: usize,
    pub starting_offset: usize,
    pub num_items: usize,
    pub num_tips: usize,
    pub num_large_mul: usize,
    pub ones_in_last: usize,
    pub num_w: [usize; W_ALPHABET_SIZE],
}

impl Default for SdbgBucketRecord {
    fn default() -> Self {
        Self {
            file_id: NULL_ID,
            bucket_id: NULL_ID,
            accumulate_item_count: 0,
            accumulate_tip_count: 0,
            starting_offset: 0,
            num_items: 0,
            num_tips: 0,
            num_large_mul: 0,
            ones_in_last: 0,
            num_w: [0; W_ALPHABET_SIZE],
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SdbgMeta {
    k: u32,
    words_per_tip_label: u32,
    item_count: usize,
    num_files: usize,
    tip_count: usize,
    large_mul_count: usize,
    ones_in_last: usize,
    w_count: [usize; W_ALPHABET_SIZE],
    bucket_records: Vec<SdbgBucketRecord>,
}

impl SdbgMeta {
    pub fn from_bucket_records(
        mut records: Vec<SdbgBucketRecord>,
        k: u32,
        words_per_tip_label: u32,
    ) -> Self {
        let mut meta = Self {
            k,
            words_per_tip_label,
            item_count: 0,
            num_files: 0,
            tip_count: 0,
            large_mul_count: 0,
            ones_in_last: 0,
            w_count: [0; W_ALPHABET_SIZE],
            bucket_records: Vec::new(),
        };
        records.sort_unstable_by_key(|record| record.bucket_id);
        for record in &mut records {
            if record.file_id == NULL_ID || record.bucket_id == NULL_ID {
                continue;
            }
            record.accumulate_item_count = meta.item_count;
            record.accumulate_tip_count = meta.tip_count;
            meta.item_count += record.num_items;
            meta.tip_count += record.num_tips;
            meta.large_mul_count += record.num_large_mul;
            meta.ones_in_last += record.ones_in_last;
            meta.num_files = meta.num_files.max(record.file_id + 1);
            for w in 0..W_ALPHABET_SIZE {
                meta.w_count[w] += record.num_w[w];
            }
        }
        records.sort_unstable_by(|a, b| {
            (a.file_id, a.starting_offset).cmp(&(b.file_id, b.starting_offset))
        });
        meta.bucket_records = records;
        meta
    }

    pub fn serialize(&self, output: &mut dyn Write) -> Result<(), String> {
        writeln!(output, "k {}", self.k).map_err(|error| error.to_string())?;
        writeln!(output, "words_per_tip_label {}", self.words_per_tip_label)
            .map_err(|error| error.to_string())?;
        writeln!(output, "num_buckets {}", self.bucket_records.len())
            .map_err(|error| error.to_string())?;
        writeln!(output, "num_files {}", self.num_files).map_err(|error| error.to_string())?;
        for record in &self.bucket_records {
            writeln!(
                output,
                "{} {} {} {} {} {}",
                record.bucket_id,
                record.file_id,
                record.starting_offset,
                record.num_items,
                record.num_tips,
                record.num_large_mul
            )
            .map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    pub fn deserialize(input: &mut dyn Read) -> Result<Self, String> {
        let mut text = String::new();
        input
            .read_to_string(&mut text)
            .map_err(|error| error.to_string())?;
        let mut tokens = text.split_whitespace();
        expect_token(&mut tokens, "k")?;
        let k = parse_next(&mut tokens, "k")?;
        expect_token(&mut tokens, "words_per_tip_label")?;
        let words_per_tip_label = parse_next(&mut tokens, "words_per_tip_label")?;
        expect_token(&mut tokens, "num_buckets")?;
        let num_buckets = parse_next(&mut tokens, "num_buckets")?;
        expect_token(&mut tokens, "num_files")?;
        let _: usize = parse_next(&mut tokens, "num_files")?;
        let mut records = Vec::with_capacity(num_buckets);
        for _ in 0..num_buckets {
            records.push(SdbgBucketRecord {
                bucket_id: parse_next(&mut tokens, "bucket id")?,
                file_id: parse_next(&mut tokens, "file id")?,
                starting_offset: parse_next(&mut tokens, "starting offset")?,
                num_items: parse_next(&mut tokens, "item count")?,
                num_tips: parse_next(&mut tokens, "tip count")?,
                num_large_mul: parse_next(&mut tokens, "large multiplicity count")?,
                ..Default::default()
            });
        }
        Ok(Self::from_bucket_records(records, k, words_per_tip_label))
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn bucket_count(&self) -> usize {
        self.bucket_records.len()
    }

    pub fn item_count(&self) -> usize {
        self.item_count
    }

    pub fn tip_count(&self) -> usize {
        self.tip_count
    }

    pub fn w_count(&self, w: usize) -> usize {
        self.w_count[w]
    }

    pub fn ones_in_last(&self) -> usize {
        self.ones_in_last
    }

    pub fn large_mul_count(&self) -> usize {
        self.large_mul_count
    }

    pub fn words_per_tip_label(&self) -> u32 {
        self.words_per_tip_label
    }

    pub fn num_files(&self) -> usize {
        self.num_files
    }

    pub fn bucket_records(&self) -> &[SdbgBucketRecord] {
        &self.bucket_records
    }
}

fn expect_token<'a>(
    tokens: &mut impl Iterator<Item = &'a str>,
    expected: &str,
) -> Result<(), String> {
    match tokens.next() {
        Some(token) if token == expected => Ok(()),
        _ => Err(format!("invalid SdBG metadata: expected {expected}")),
    }
}

fn parse_next<'a, T: std::str::FromStr>(
    tokens: &mut impl Iterator<Item = &'a str>,
    name: &str,
) -> Result<T, String> {
    tokens
        .next()
        .ok_or_else(|| format!("truncated SdBG metadata: missing {name}"))?
        .parse()
        .map_err(|_| format!("invalid SdBG metadata {name}"))
}

#[derive(Clone, Debug)]
enum Multiplicities {
    Full(Vec<u16>),
    Sparse {
        small: Vec<u8>,
        large: FlatXxhMap<u64, u16>,
    },
}

#[derive(Clone, Debug)]
pub struct Sdbg {
    meta: SdbgMeta,
    items: Vec<SdbgItem>,
    multiplicities: Multiplicities,
    tip_labels: Vec<u32>,
    valid: Vec<bool>,
    last_rank: PackedRankSelect<1, 2>,
    tip_rank: PackedRankSelect<1, 2, false>,
    w_rank: PackedRankSelect<4, 9>,
    forward_lookup: Option<ForwardLookup>,
    backward_cache: Vec<u32>,
    prefix_lookup: Vec<(i64, i64)>,
    f: [i64; ALPHABET_SIZE + 2],
    rank_f: [i64; ALPHABET_SIZE + 2],
}

#[derive(Clone, Copy, Debug)]
struct TraversalEntry {
    next: u64,
    previous: u64,
}

pub(crate) struct TraversalCache {
    entries: Vec<TraversalEntry>,
}

impl TraversalCache {
    pub fn next(&self, edge: u64) -> Option<u64> {
        optional_edge(self.entries[edge as usize].next)
    }

    pub fn previous(&self, edge: u64) -> Option<u64> {
        optional_edge(self.entries[edge as usize].previous)
    }
}

fn optional_edge(edge: u64) -> Option<u64> {
    (edge != EDGE_NULL_ID).then_some(edge)
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct EdgeList {
    values: [u64; 4],
    len: usize,
}

impl EdgeList {
    fn push(&mut self, edge: u64) {
        assert!(self.len < 4);
        self.values[self.len] = edge;
        self.len += 1;
    }

    pub fn len(&self) -> usize {
        self.len
    }
}

impl std::ops::Deref for EdgeList {
    type Target = [u64];

    fn deref(&self) -> &Self::Target {
        &self.values[..self.len]
    }
}

pub(crate) struct EdgeListIter {
    list: EdgeList,
    index: usize,
}

impl Iterator for EdgeListIter {
    type Item = u64;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index == self.list.len {
            return None;
        }
        let edge = self.list.values[self.index];
        self.index += 1;
        Some(edge)
    }
}

impl IntoIterator for EdgeList {
    type Item = u64;
    type IntoIter = EdgeListIter;

    fn into_iter(self) -> Self::IntoIter {
        EdgeListIter {
            list: self,
            index: 0,
        }
    }
}

impl Sdbg {
    pub fn load_from_file(prefix: impl AsRef<Path>) -> Result<Self, String> {
        let prefix = prefix.as_ref();
        let metadata_file = File::open(suffixed_path(prefix, ".sdbg_info"))
            .map_err(|error| format!("failed to open SdBG metadata: {error}"))?;
        let meta = SdbgMeta::deserialize(&mut BufReader::new(metadata_file))?;
        let item_count = meta.item_count();
        let use_full_mul = meta.large_mul_count() * 100 >= item_count * 8;
        let mut items = vec![SdbgItem::default(); item_count];
        let mut full_mul = if use_full_mul {
            vec![0; item_count]
        } else {
            Vec::new()
        };
        let mut small_mul = if use_full_mul {
            Vec::new()
        } else {
            vec![0; item_count]
        };
        let mut large_mul = FlatXxhMap::new();
        let mut tip_labels = vec![0; meta.words_per_tip_label() as usize * meta.tip_count()];
        let mut loaded_items = 0;
        let mut loaded_tips = 0;
        let mut current_file_id = NULL_ID;
        let mut reader: Option<BufReader<File>> = None;
        let mut file_offset = 0_usize;

        for record in meta
            .bucket_records()
            .iter()
            .take_while(|record| record.bucket_id != NULL_ID)
        {
            if record.file_id == NULL_ID {
                return Err("SdBG bucket has a null file ID".to_string());
            }
            if record.file_id != current_file_id {
                let file = File::open(suffixed_path(prefix, &format!(".sdbg.{}", record.file_id)))
                    .map_err(|error| format!("failed to open SdBG data: {error}"))?;
                reader = Some(BufReader::new(file));
                current_file_id = record.file_id;
                file_offset = 0;
            }
            if file_offset != record.starting_offset {
                return Err(format!(
                    "SdBG bucket offset mismatch: expected {file_offset}, found {}",
                    record.starting_offset
                ));
            }
            let input = reader.as_mut().unwrap();
            let mut tip_label_index =
                record.accumulate_tip_count * meta.words_per_tip_label() as usize;
            for item_in_bucket in 0..record.num_items {
                let mut item_bytes = [0_u8; 2];
                read_exact(input, &mut item_bytes, "SdBG item")?;
                file_offset += 2;
                let item = SdbgItem::from_le_bytes(item_bytes);
                let index = record.accumulate_item_count + item_in_bucket;
                if index >= item_count {
                    return Err("SdBG bucket item index exceeds metadata".to_string());
                }
                items[index] = item;
                loaded_items += 1;
                let mut multiplicity = item.mul as u16;
                if item.mul == SMALL_MUL_SENTINEL {
                    let mut bytes = [0_u8; 2];
                    read_exact(input, &mut bytes, "extended SdBG multiplicity")?;
                    file_offset += 2;
                    multiplicity = u16::from_le_bytes(bytes);
                }
                if use_full_mul {
                    full_mul[index] = multiplicity;
                } else if multiplicity < MAX_SMALL_MUL as u16 {
                    small_mul[index] = multiplicity as u8;
                } else {
                    small_mul[index] = SMALL_MUL_SENTINEL;
                    large_mul.insert(index as u64, multiplicity);
                }
                if item.tip != 0 {
                    loaded_tips += 1;
                    for _ in 0..meta.words_per_tip_label() {
                        let mut bytes = [0_u8; 4];
                        read_exact(input, &mut bytes, "SdBG tip label")?;
                        file_offset += 4;
                        if tip_label_index >= tip_labels.len() {
                            return Err("SdBG tip index exceeds metadata".to_string());
                        }
                        tip_labels[tip_label_index] = reverse_pairs(u32::from_le_bytes(bytes));
                        tip_label_index += 1;
                    }
                }
            }
        }
        if loaded_items != item_count || loaded_tips != meta.tip_count() {
            return Err("SdBG item or tip count does not match metadata".to_string());
        }
        let multiplicities = if use_full_mul {
            Multiplicities::Full(full_mul)
        } else {
            Multiplicities::Sparse {
                small: small_mul,
                large: large_mul,
            }
        };
        Ok(Self::new(meta, items, multiplicities, tip_labels))
    }

    fn new(
        meta: SdbgMeta,
        items: Vec<SdbgItem>,
        multiplicities: Multiplicities,
        tip_labels: Vec<u32>,
    ) -> Self {
        let mut valid = Vec::with_capacity(items.len());
        let mut last_words = vec![0_u64; items.len().div_ceil(64)];
        let mut tip_words = vec![0_u64; items.len().div_ceil(64)];
        let mut w_words = vec![0_u64; items.len().div_ceil(16)];
        let use_u32_cache = Self::supports_u32_edge_index(items.len() as u64);
        let mut last_positions = Vec::new();
        let mut w_positions: [Vec<u32>; W_ALPHABET_SIZE] = std::array::from_fn(|_| Vec::new());
        for (index, item) in items.iter().enumerate() {
            valid.push(item.tip == 0 && item.w != 0);
            if item.last != 0 {
                last_words[index / 64] |= 1_u64 << (index % 64);
                if use_u32_cache {
                    last_positions.push(index as u32);
                }
            }
            if item.tip != 0 {
                tip_words[index / 64] |= 1_u64 << (index % 64);
            }
            w_words[index / 16] |= u64::from(item.w) << (index % 16 * 4);
            if use_u32_cache {
                w_positions[item.w as usize].push(index as u32);
            }
        }
        let last_rank = PackedRankSelect::new(last_words, items.len());
        let tip_rank = PackedRankSelect::new(tip_words, items.len());
        let w_rank = PackedRankSelect::new(w_words, items.len());
        let mut prefix_lookup = vec![(0, 0); meta.bucket_count()];
        let mut f = [0_i64; ALPHABET_SIZE + 2];
        f[0] = -1;
        let bucket_divisor = (meta.bucket_count() / ALPHABET_SIZE).max(1);
        for record in meta
            .bucket_records()
            .iter()
            .take_while(|record| record.bucket_id != NULL_ID)
        {
            let f_index = record.bucket_id / bucket_divisor + 2;
            if f_index < f.len() {
                f[f_index] += record.num_items as i64;
            }
            if record.bucket_id < prefix_lookup.len() {
                prefix_lookup[record.bucket_id] = (
                    record.accumulate_item_count as i64,
                    record.accumulate_item_count as i64 + record.num_items as i64 - 1,
                );
            }
        }
        for index in 2..f.len() {
            f[index] += f[index - 1];
        }
        let forward_lookup = ForwardLookup::new(&items);
        let mut graph = Self {
            meta,
            items,
            multiplicities,
            tip_labels,
            valid,
            last_rank,
            tip_rank,
            w_rank,
            forward_lookup,
            backward_cache: Vec::new(),
            prefix_lookup,
            f,
            rank_f: [0; ALPHABET_SIZE + 2],
        };
        for index in 1..graph.rank_f.len() {
            graph.rank_f[index] = graph.rank_last(graph.f[index] - 1);
        }
        if use_u32_cache {
            graph.backward_cache = graph.build_backward_cache(&last_positions, &w_positions);
        }
        graph
    }

    pub fn supports_u32_edge_index(size: u64) -> bool {
        size < (u32::MAX - 1) as u64
    }

    fn build_backward_cache(
        &self,
        last_positions: &[u32],
        w_positions: &[Vec<u32>; W_ALPHABET_SIZE],
    ) -> Vec<u32> {
        (0..self.size())
            .into_par_iter()
            .map(|edge| {
                let a = self.last_char_of(edge);
                if a == 0 || a > ALPHABET_SIZE as u8 {
                    return u32::MAX;
                }
                let position = edge as i64 - 1;
                let rank = if position < 0 {
                    0
                } else {
                    last_positions.partition_point(|&value| value <= position as u32) as i64
                };
                let count = rank - self.rank_f[a as usize];
                if count < 0 || count >= w_positions[a as usize].len() as i64 {
                    u32::MAX
                } else {
                    w_positions[a as usize][count as usize]
                }
            })
            .collect()
    }

    pub fn backward_cache_bytes(&self) -> usize {
        self.backward_cache.capacity() * size_of::<u32>()
    }

    pub fn size(&self) -> u64 {
        self.items.len() as u64
    }

    pub fn k(&self) -> u32 {
        self.meta.k()
    }

    pub fn get_w(&self, edge_id: u64) -> u8 {
        self.items[edge_id as usize].w
    }

    pub fn is_last(&self, edge_id: u64) -> bool {
        self.items[edge_id as usize].last != 0
    }

    pub fn is_tip(&self, edge_id: u64) -> bool {
        self.items[edge_id as usize].tip != 0
    }

    fn is_last_or_tip(&self, edge_id: u64) -> bool {
        self.is_last(edge_id) || self.is_tip(edge_id)
    }

    pub fn is_valid_edge(&self, edge_id: u64) -> bool {
        self.valid.get(edge_id as usize).copied().unwrap_or(false)
    }

    pub fn set_valid_edge(&mut self, edge_id: u64) {
        self.valid[edge_id as usize] = true;
    }

    pub fn set_invalid_edge(&mut self, edge_id: u64) {
        self.valid[edge_id as usize] = false;
    }

    pub fn edge_multiplicity(&self, edge_id: u64) -> u16 {
        match &self.multiplicities {
            Multiplicities::Full(values) => values[edge_id as usize],
            Multiplicities::Sparse { small, large } => {
                let value = small[edge_id as usize];
                if value == SMALL_MUL_SENTINEL {
                    *large.get(&edge_id).expect("missing large multiplicity")
                } else {
                    value as u16
                }
            }
        }
    }

    pub(crate) fn free_multiplicity(&mut self) {
        self.multiplicities = Multiplicities::Sparse {
            small: Vec::new(),
            large: FlatXxhMap::new(),
        };
    }

    pub(crate) fn build_traversal_cache(&self, n_threads: usize) -> Result<TraversalCache, String> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads.max(1))
            .build()
            .map_err(|error| error.to_string())?;
        self.build_traversal_cache_with_pool(&pool)
    }

    pub(crate) fn build_traversal_cache_with_pool(
        &self,
        pool: &rayon::ThreadPool,
    ) -> Result<TraversalCache, String> {
        let (unique_next, unique_previous): (Vec<u64>, Vec<u64>) = pool.install(|| {
            rayon::join(
                || {
                    (0..self.size())
                        .into_par_iter()
                        .map(|edge| self.unique_next_edge(edge).unwrap_or(EDGE_NULL_ID))
                        .collect()
                },
                || {
                    (0..self.size())
                        .into_par_iter()
                        .map(|edge| self.unique_prev_edge(edge).unwrap_or(EDGE_NULL_ID))
                        .collect()
                },
            )
        });
        let entries: Vec<TraversalEntry> = pool.install(|| {
            (0..self.size())
                .into_par_iter()
                .map(|edge| {
                    let next = unique_next[edge as usize];
                    let previous = unique_previous[edge as usize];
                    TraversalEntry {
                        next: if next != EDGE_NULL_ID && unique_previous[next as usize] == edge {
                            next
                        } else {
                            EDGE_NULL_ID
                        },
                        previous: if previous != EDGE_NULL_ID
                            && unique_next[previous as usize] == edge
                        {
                            previous
                        } else {
                            EDGE_NULL_ID
                        },
                    }
                })
                .collect()
        });
        Ok(TraversalCache { entries })
    }

    pub fn get_label(&self, edge_id: u64) -> Vec<u8> {
        let mut sequence = vec![0_u8; self.k() as usize];
        self.get_label_into(edge_id, &mut sequence);
        sequence
    }

    fn get_label_into(&self, edge_id: u64, sequence: &mut [u8]) {
        if self.k() == 1 {
            sequence[0] = self.k1_label(edge_id);
            return;
        }
        let mut x = edge_id;
        for i in (0..self.k() as usize).rev() {
            if self.is_tip(x) {
                for j in 0..=i {
                    sequence[i - j] = self.tip_char(x, j);
                }
                break;
            }
            x = self.backward(x);
            let mut base = self.get_w(x);
            if base > ALPHABET_SIZE as u8 {
                base -= ALPHABET_SIZE as u8;
            }
            sequence[i] = base;
        }
    }

    pub fn next_simple_path_edge(&self, edge_id: u64) -> Option<u64> {
        let next = self.unique_next_edge(edge_id)?;
        (self.unique_prev_edge(next) == Some(edge_id)).then_some(next)
    }

    pub fn prev_simple_path_edge(&self, edge_id: u64) -> Option<u64> {
        let previous = self.unique_prev_edge(edge_id)?;
        (self.unique_next_edge(previous) == Some(edge_id)).then_some(previous)
    }

    pub fn reverse_complement(&self, edge_id: u64) -> Option<u64> {
        if !self.is_valid_edge(edge_id) {
            return None;
        }
        let k = self.k() as usize;
        let mut sequence = [0_u8; MAX_K + 1];
        self.get_label_into(edge_id, &mut sequence[..k]);
        let mut last = self.get_w(edge_id);
        if last > ALPHABET_SIZE as u8 {
            last -= ALPHABET_SIZE as u8;
        }
        sequence[k] = last;
        sequence[..=k].reverse();
        for base in &mut sequence[..=k] {
            *base = ALPHABET_SIZE as u8 + 1 - *base;
        }
        let mut reverse = self.index_binary_search(&sequence[..=k])?;
        loop {
            let label = self.get_w(reverse);
            if label == sequence[self.k() as usize]
                || label.wrapping_sub(ALPHABET_SIZE as u8) == sequence[self.k() as usize]
            {
                return Some(reverse);
            }
            if reverse == 0 {
                return None;
            }
            reverse -= 1;
            if self.is_last_or_tip(reverse) {
                return None;
            }
        }
    }

    pub(crate) fn unique_next_edge(&self, edge_id: u64) -> Option<u64> {
        let (status, edge) = self.unique_next_edge_status(edge_id);
        if status == 1 { edge } else { None }
    }

    pub(crate) fn unique_next_edge_status(&self, edge_id: u64) -> (i32, Option<u64>) {
        if !self.is_valid_edge(edge_id) {
            return (-1, None);
        }
        if self.k() == 1 {
            let edges = self.k1_outgoing_edges(edge_id);
            let status = if edges.len() > 1 {
                2
            } else {
                edges.len() as i32
            };
            return (status, (edges.len() == 1).then(|| edges[0]));
        }
        let mut next = self.forward(edge_id);
        let mut unique = None;
        loop {
            if next == EDGE_NULL_ID {
                break;
            }
            if self.is_valid_edge(next) {
                if unique.is_some() {
                    return (2, None);
                }
                unique = Some(next);
            }
            if next == 0 {
                break;
            }
            next -= 1;
            if self.is_last_or_tip(next) {
                break;
            }
        }
        if unique.is_some() {
            (1, unique)
        } else {
            (0, None)
        }
    }

    pub(crate) fn outgoing_is_empty(&self, edge_id: u64) -> bool {
        self.unique_next_edge_status(edge_id).0 == 0
    }

    pub(crate) fn unique_prev_edge(&self, edge_id: u64) -> Option<u64> {
        let (status, edge) = self.unique_prev_edge_status(edge_id);
        if status == 1 { edge } else { None }
    }

    pub(crate) fn unique_prev_edge_status(&self, edge_id: u64) -> (i32, Option<u64>) {
        if !self.is_valid_edge(edge_id) {
            return (-1, None);
        }
        if self.k() == 1 {
            let edges = self.k1_incoming_edges(edge_id);
            let status = if edges.len() > 1 {
                2
            } else {
                edges.len() as i32
            };
            return (status, (edges.len() == 1).then(|| edges[0]));
        }
        let first = self.backward(edge_id);
        if first == EDGE_NULL_ID {
            return (0, None);
        }
        let c = self.get_w(first);
        let mut count_ones = usize::from(self.is_last_or_tip(first));
        let mut unique = if self.is_valid_edge(first) {
            Some(first)
        } else {
            None
        };
        let mut y = first + 1;
        while count_ones < ALPHABET_SIZE + 1 && y < self.size() {
            count_ones += usize::from(self.is_last_or_tip(y));
            let current = self.get_w(y);
            if current == c {
                break;
            }
            if current == c + ALPHABET_SIZE as u8 && self.is_valid_edge(y) {
                if unique.is_some() {
                    return (2, None);
                }
                unique = Some(y);
            }
            y += 1;
        }
        if unique.is_some() {
            (1, unique)
        } else {
            (0, None)
        }
    }

    pub(crate) fn incoming_is_empty(&self, edge_id: u64) -> bool {
        self.unique_prev_edge_status(edge_id).0 == 0
    }

    pub(crate) fn outgoing_edges(&self, edge_id: u64) -> (i32, EdgeList) {
        if !self.is_valid_edge(edge_id) {
            return (-1, EdgeList::default());
        }
        if self.k() == 1 {
            let edges = self.k1_outgoing_edges(edge_id);
            return (edges.len() as i32, edges);
        }
        let mut edges = EdgeList::default();
        let mut next = self.forward(edge_id);
        loop {
            if next == EDGE_NULL_ID {
                break;
            }
            if self.is_valid_edge(next) {
                edges.push(next);
            }
            if next == 0 {
                break;
            }
            next -= 1;
            if self.is_last_or_tip(next) {
                break;
            }
        }
        (edges.len() as i32, edges)
    }

    pub(crate) fn incoming_edges(&self, edge_id: u64) -> (i32, EdgeList) {
        if !self.is_valid_edge(edge_id) {
            return (-1, EdgeList::default());
        }
        if self.k() == 1 {
            let edges = self.k1_incoming_edges(edge_id);
            return (edges.len() as i32, edges);
        }
        let first = self.backward(edge_id);
        if first == EDGE_NULL_ID {
            return (0, EdgeList::default());
        }
        let c = self.get_w(first);
        let mut count_ones = usize::from(self.is_last_or_tip(first));
        let mut edges = EdgeList::default();
        if self.is_valid_edge(first) {
            edges.push(first);
        }
        let mut y = first + 1;
        while count_ones < ALPHABET_SIZE + 1 && y < self.size() {
            count_ones += usize::from(self.is_last_or_tip(y));
            let current = self.get_w(y);
            if current == c {
                break;
            }
            if current == c + ALPHABET_SIZE as u8 && self.is_valid_edge(y) {
                edges.push(y);
            }
            y += 1;
        }
        (edges.len() as i32, edges)
    }

    #[inline(always)]
    fn forward(&self, edge_id: u64) -> u64 {
        let mut a = self.get_w(edge_id);
        if a > ALPHABET_SIZE as u8 {
            a -= ALPHABET_SIZE as u8;
        }
        if a == 0 {
            return EDGE_NULL_ID;
        }
        let count_a = self.rank_w(a, edge_id as i64);
        self.select_last(self.rank_f[a as usize] + count_a - 1)
    }

    #[inline(always)]
    fn backward(&self, edge_id: u64) -> u64 {
        if !self.backward_cache.is_empty() {
            let cached = self.backward_cache[edge_id as usize];
            return if cached == u32::MAX {
                EDGE_NULL_ID
            } else {
                cached as u64
            };
        }
        let a = self.last_char_of(edge_id);
        if a == 0 || a > ALPHABET_SIZE as u8 {
            return EDGE_NULL_ID;
        }
        let count_a = self.rank_last(edge_id as i64 - 1) - self.rank_f[a as usize];
        self.select_w(a, count_a)
    }

    fn k1_label(&self, edge_id: u64) -> u8 {
        if self.is_tip(edge_id) {
            self.tip_char(edge_id, 0)
        } else {
            self.last_char_of(edge_id)
        }
    }

    fn k1_w(&self, edge_id: u64) -> u8 {
        let w = self.get_w(edge_id);
        if w > ALPHABET_SIZE as u8 {
            w - ALPHABET_SIZE as u8
        } else {
            w
        }
    }

    fn k1_outgoing_edges(&self, edge_id: u64) -> EdgeList {
        let target = self.k1_w(edge_id);
        let mut edges = EdgeList::default();
        for candidate in 0..self.size() {
            if self.is_valid_edge(candidate) && self.k1_label(candidate) == target {
                edges.push(candidate);
            }
        }
        edges
    }

    fn k1_incoming_edges(&self, edge_id: u64) -> EdgeList {
        let target = self.k1_label(edge_id);
        let mut edges = EdgeList::default();
        for candidate in 0..self.size() {
            if self.is_valid_edge(candidate) && self.k1_w(candidate) == target {
                edges.push(candidate);
            }
        }
        edges
    }

    fn last_char_of(&self, edge_id: u64) -> u8 {
        for index in 1..self.f.len() {
            if self.f[index] > edge_id as i64 {
                return index as u8 - 1;
            }
        }
        (ALPHABET_SIZE + 2) as u8
    }

    #[inline(always)]
    fn rank_last(&self, position: i64) -> i64 {
        self.last_rank.rank(1, position)
    }

    #[inline(always)]
    fn rank_tip(&self, position: i64) -> i64 {
        self.tip_rank.rank(1, position)
    }

    #[inline(always)]
    fn rank_w(&self, w: u8, position: i64) -> i64 {
        if position >= 0 && (position as u64) < self.size() && self.get_w(position as u64) == w {
            if let Some(lookup) = &self.forward_lookup {
                return i64::from(lookup.rank_w(position as usize));
            }
        }
        self.w_rank.rank(w, position)
    }

    #[inline(always)]
    fn select_last(&self, ranking: i64) -> u64 {
        self.forward_lookup.as_ref().map_or_else(
            || self.last_rank.select(1, ranking),
            |lookup| lookup.select_last(ranking),
        )
    }

    #[inline(always)]
    fn select_w(&self, w: u8, ranking: i64) -> u64 {
        self.w_rank.select(w, ranking)
    }

    fn get_last_index(&self, edge_id: u64) -> u64 {
        if edge_id >= self.size() {
            return EDGE_NULL_ID;
        }
        self.select_last(self.rank_last(edge_id as i64 - 1))
    }

    pub fn rank_select_bytes(&self) -> usize {
        self.last_rank.allocated_bytes()
            + self.tip_rank.allocated_bytes()
            + self.w_rank.allocated_bytes()
            + self
                .forward_lookup
                .as_ref()
                .map_or(0, ForwardLookup::allocated_bytes)
            + self.backward_cache_bytes()
    }

    fn tip_char(&self, edge_id: u64, offset: usize) -> u8 {
        let tip_index = self.rank_tip(edge_id as i64) as usize - 1;
        let word_index = tip_index * self.meta.words_per_tip_label() as usize + offset / 16;
        let shift = 2 * (offset % 16);
        ((self.tip_labels[word_index] >> shift) & 3) as u8 + 1
    }

    fn index_binary_search(&self, sequence: &[u8]) -> Option<u64> {
        let k = self.k() as usize;
        if k == 1 {
            return (0..self.size()).find(|&edge| {
                self.is_valid_edge(edge)
                    && self.k1_label(edge) == sequence[0]
                    && self.k1_w(edge) == sequence[1]
            });
        }
        let mut prefix_width = 0_usize;
        while (1_usize << (prefix_width * 2)) < self.prefix_lookup.len() {
            prefix_width += 1;
        }
        let mut prefix = 0_usize;
        for index in 0..prefix_width.min(k) {
            prefix = prefix * ALPHABET_SIZE + sequence[k - 1 - index] as usize - 1;
        }
        prefix <<= (prefix_width - prefix_width.min(k)) * 2;
        let &(mut left, mut right) = self.prefix_lookup.get(prefix)?;
        while left <= right {
            let middle = (left + right) / 2;
            let mut y = middle as u64;
            let mut comparison = 0_i8;
            for i in (0..k).rev() {
                if self.is_tip(y) {
                    for j in 0..i {
                        let base = self.tip_char(y, j);
                        if base < sequence[i - j] {
                            comparison = -1;
                            break;
                        }
                        if base > sequence[i - j] {
                            comparison = 1;
                            break;
                        }
                    }
                    if comparison == 0 {
                        if self.is_tip(middle as u64) {
                            comparison = -1;
                        } else {
                            let base = self.tip_char(y, i);
                            if base < sequence[0] {
                                comparison = -1;
                            } else if base > sequence[0] {
                                comparison = 1;
                            }
                        }
                    }
                    break;
                }
                y = self.backward(y);
                if y == EDGE_NULL_ID {
                    return None;
                }
                let base = self.get_w(y);
                if base < sequence[i] {
                    comparison = -1;
                    break;
                }
                if base > sequence[i] {
                    comparison = 1;
                    break;
                }
            }
            match comparison {
                0 => return Some(self.get_last_index(middle as u64)),
                1 => right = middle - 1,
                _ => left = middle + 1,
            }
        }
        None
    }
}

fn reverse_pairs(word: u32) -> u32 {
    let swapped = ((word & 0x5555_5555) << 1) | ((word & 0xaaaa_aaaa) >> 1);
    swapped.reverse_bits()
}

fn read_exact(reader: &mut dyn Read, bytes: &mut [u8], name: &str) -> Result<(), String> {
    reader
        .read_exact(bytes)
        .map_err(|error| format!("truncated {name}: {error}"))
}

fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;
    use std::fs;

    #[test]
    fn forward_lookup_disabled_matches_packed_fallback() {
        const RECORDS: &str = "64080 0 0 2 1 0
59715 0 8 1 0 0
58618 0 10 1 0 0
42254 0 12 1 0 0
37945 0 14 1 0 0
37865 0 16 1 0 0
20708 0 18 1 0 0
20389 0 20 1 0 0
17299 0 22 1 0 0
16020 0 24 1 0 0
14654 0 26 1 0 0
3663 0 28 1 0 0";
        const DATA: &str = "2104000050fa100414041104140413041404130413041204120411041202";
        let temp =
            std::env::temp_dir().join(format!("megahit-forward-fallback-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let prefix = temp.join("graph");
        let mut metadata =
            String::from("k 9\nwords_per_tip_label 1\nnum_buckets 65536\nnum_files 1\n");
        for line in RECORDS.lines() {
            metadata.push_str(line);
            metadata.push('\n');
        }
        let null = usize::MAX.to_string();
        for _ in RECORDS.lines().count()..65_536 {
            writeln!(metadata, "{null} {null} 0 0 0 0").unwrap();
        }
        fs::write(suffixed_path(&prefix, ".sdbg_info"), metadata).unwrap();
        fs::write(
            suffixed_path(&prefix, ".sdbg.0"),
            DATA.as_bytes()
                .chunks_exact(2)
                .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
                .collect::<Vec<_>>(),
        )
        .unwrap();

        let mut graph = Sdbg::load_from_file(&prefix).unwrap();
        let backward_bytes = graph.backward_cache_bytes();
        let ranks = (0..graph.size())
            .flat_map(|position| {
                let graph = &graph;
                (0..=8).map(move |w| graph.rank_w(w, position as i64))
            })
            .collect::<Vec<_>>();
        let last = (-1..=16)
            .map(|ranking| graph.select_last(ranking))
            .collect::<Vec<_>>();
        let navigation = (0..graph.size())
            .map(|edge| {
                (
                    graph.next_simple_path_edge(edge),
                    graph.prev_simple_path_edge(edge),
                    graph.reverse_complement(edge),
                    graph.forward(edge),
                    graph.backward(edge),
                )
            })
            .collect::<Vec<_>>();

        graph.forward_lookup = None;
        let fallback_ranks = (0..graph.size())
            .flat_map(|position| {
                let graph = &graph;
                (0..=8).map(move |w| graph.rank_w(w, position as i64))
            })
            .collect::<Vec<_>>();
        let fallback_last = (-1..=16)
            .map(|ranking| graph.select_last(ranking))
            .collect::<Vec<_>>();
        let fallback_navigation = (0..graph.size())
            .map(|edge| {
                (
                    graph.next_simple_path_edge(edge),
                    graph.prev_simple_path_edge(edge),
                    graph.reverse_complement(edge),
                    graph.forward(edge),
                    graph.backward(edge),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(fallback_ranks, ranks);
        assert_eq!(fallback_last, last);
        assert_eq!(fallback_navigation, navigation);
        assert_eq!(graph.backward_cache_bytes(), backward_bytes);
        let _ = fs::remove_dir_all(&temp);
    }
}
