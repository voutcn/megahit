use std::array;
use std::collections::BTreeMap;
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
        large: BTreeMap<u64, u16>,
    },
}

#[derive(Clone, Debug)]
pub struct Sdbg {
    meta: SdbgMeta,
    items: Vec<SdbgItem>,
    multiplicities: Multiplicities,
    tip_labels: Vec<u32>,
    valid: Vec<bool>,
    last_positions: Vec<u64>,
    tip_positions: Vec<u64>,
    w_positions: [Vec<u64>; W_ALPHABET_SIZE],
    prefix_lookup: Vec<(i64, i64)>,
    f: [i64; ALPHABET_SIZE + 2],
    rank_f: [i64; ALPHABET_SIZE + 2],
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
        let mut large_mul = BTreeMap::new();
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
        let mut last_positions = Vec::new();
        let mut tip_positions = Vec::new();
        let mut w_positions: [Vec<u64>; W_ALPHABET_SIZE] = array::from_fn(|_| Vec::new());
        for (index, item) in items.iter().enumerate() {
            let index = index as u64;
            valid.push(item.tip == 0 && item.w != 0);
            if item.last != 0 {
                last_positions.push(index);
            }
            if item.tip != 0 {
                tip_positions.push(index);
            }
            if (item.w as usize) < W_ALPHABET_SIZE {
                w_positions[item.w as usize].push(index);
            }
        }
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
        let mut graph = Self {
            meta,
            items,
            multiplicities,
            tip_labels,
            valid,
            last_positions,
            tip_positions,
            w_positions,
            prefix_lookup,
            f,
            rank_f: [0; ALPHABET_SIZE + 2],
        };
        for index in 1..graph.rank_f.len() {
            graph.rank_f[index] = graph.rank_last(graph.f[index] - 1);
        }
        graph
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
                    large[&edge_id]
                } else {
                    value as u16
                }
            }
        }
    }

    pub(crate) fn free_multiplicity(&mut self) {
        self.multiplicities = Multiplicities::Sparse {
            small: Vec::new(),
            large: BTreeMap::new(),
        };
    }

    pub fn get_label(&self, edge_id: u64) -> Vec<u8> {
        let mut sequence = vec![0_u8; self.k() as usize];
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
        sequence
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
        let mut sequence = self.get_label(edge_id);
        let mut last = self.get_w(edge_id);
        if last > ALPHABET_SIZE as u8 {
            last -= ALPHABET_SIZE as u8;
        }
        sequence.push(last);
        sequence.reverse();
        for base in &mut sequence {
            *base = ALPHABET_SIZE as u8 + 1 - *base;
        }
        let mut reverse = self.index_binary_search(&sequence)?;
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
        let (degree, edges) = self.outgoing_edges(edge_id);
        if degree == 1 { Some(edges[0]) } else { None }
    }

    pub(crate) fn unique_prev_edge(&self, edge_id: u64) -> Option<u64> {
        let (degree, edges) = self.incoming_edges(edge_id);
        if degree == 1 { Some(edges[0]) } else { None }
    }

    pub(crate) fn outgoing_edges(&self, edge_id: u64) -> (i32, Vec<u64>) {
        if !self.is_valid_edge(edge_id) {
            return (-1, Vec::new());
        }
        let mut edges = Vec::new();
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

    pub(crate) fn incoming_edges(&self, edge_id: u64) -> (i32, Vec<u64>) {
        if !self.is_valid_edge(edge_id) {
            return (-1, Vec::new());
        }
        let first = self.backward(edge_id);
        if first == EDGE_NULL_ID {
            return (0, Vec::new());
        }
        let c = self.get_w(first);
        let mut count_ones = usize::from(self.is_last_or_tip(first));
        let mut edges = Vec::new();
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

    fn backward(&self, edge_id: u64) -> u64 {
        let a = self.last_char_of(edge_id);
        if a == 0 || a > ALPHABET_SIZE as u8 {
            return EDGE_NULL_ID;
        }
        let count_a = self.rank_last(edge_id as i64 - 1) - self.rank_f[a as usize];
        self.select_w(a, count_a)
    }

    fn last_char_of(&self, edge_id: u64) -> u8 {
        for index in 1..self.f.len() {
            if self.f[index] > edge_id as i64 {
                return index as u8 - 1;
            }
        }
        (ALPHABET_SIZE + 2) as u8
    }

    fn rank_last(&self, position: i64) -> i64 {
        rank(&self.last_positions, position)
    }

    fn rank_tip(&self, position: i64) -> i64 {
        rank(&self.tip_positions, position)
    }

    fn rank_w(&self, w: u8, position: i64) -> i64 {
        rank(&self.w_positions[w as usize], position)
    }

    fn select_last(&self, ranking: i64) -> u64 {
        select(&self.last_positions, ranking)
    }

    fn select_w(&self, w: u8, ranking: i64) -> u64 {
        select(&self.w_positions[w as usize], ranking)
    }

    fn get_last_index(&self, edge_id: u64) -> u64 {
        let index = self
            .last_positions
            .partition_point(|&position| position < edge_id);
        self.last_positions
            .get(index)
            .copied()
            .unwrap_or(EDGE_NULL_ID)
    }

    fn tip_char(&self, edge_id: u64, offset: usize) -> u8 {
        let tip_index = self.rank_tip(edge_id as i64) as usize - 1;
        let word_index = tip_index * self.meta.words_per_tip_label() as usize + offset / 16;
        let shift = 2 * (offset % 16);
        ((self.tip_labels[word_index] >> shift) & 3) as u8 + 1
    }

    fn index_binary_search(&self, sequence: &[u8]) -> Option<u64> {
        let k = self.k() as usize;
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

fn rank(positions: &[u64], position: i64) -> i64 {
    if position < 0 {
        return 0;
    }
    positions.partition_point(|&value| value <= position as u64) as i64
}

fn select(positions: &[u64], ranking: i64) -> u64 {
    if ranking < 0 {
        return EDGE_NULL_ID;
    }
    positions
        .get(ranking as usize)
        .copied()
        .unwrap_or(EDGE_NULL_ID)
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
