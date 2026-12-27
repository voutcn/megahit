use crate::MAX_K;
use crate::io::{Input, finish_input};
use crate::sdbg::{
    MAX_MULTIPLICITY, MAX_SMALL_MUL, SMALL_MUL_SENTINEL, SdbgBucketRecord, SdbgItem, SdbgMeta,
};
use crate::sequence::FastxReader;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub(crate) const NUM_BUCKETS: usize = 1 << 16;
const BASES_PER_WORD: usize = 16;
const SENTINEL: u8 = 4;

#[derive(Clone, Debug)]
pub struct Seq2SdbgOptions {
    pub host_mem: f64,
    pub n_threads: usize,
    pub k: usize,
    pub k_from: usize,
    pub contig: PathBuf,
    pub bubble_seq: PathBuf,
    pub addi_contig: PathBuf,
    pub local_contig: PathBuf,
    pub input_prefix: PathBuf,
    pub output_prefix: PathBuf,
    pub mem_flag: i32,
    pub need_mercy: bool,
}

impl Default for Seq2SdbgOptions {
    fn default() -> Self {
        Self {
            host_mem: 0.0,
            n_threads: 0,
            k: 0,
            k_from: 0,
            contig: PathBuf::new(),
            bubble_seq: PathBuf::new(),
            addi_contig: PathBuf::new(),
            local_contig: PathBuf::new(),
            input_prefix: PathBuf::new(),
            output_prefix: PathBuf::new(),
            mem_flag: 1,
            need_mercy: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct SdbgBuildStats {
    pub item_count: usize,
    pub tip_count: usize,
    pub ones_in_last: usize,
    pub mercy_edges: usize,
    pub memory_passes: usize,
}

#[derive(Clone, Debug)]
struct SequenceRecord {
    sequence: Vec<u8>,
    multiplicity: u16,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct BwtRow {
    pub a: u8,
    pub b: u8,
    pub multiplicity: u16,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum RowMultiplicity {
    GroupSize,
    Maximum,
}

#[derive(Clone, Debug)]
struct OutputItem {
    w: u8,
    last: u8,
    tip: bool,
    multiplicity: u16,
    tip_label: Vec<u32>,
}

pub fn run(options: &Seq2SdbgOptions) -> Result<SdbgBuildStats, String> {
    validate(options)?;
    let mut sequences = Vec::new();
    let mut solid_edges = BTreeSet::new();
    if !options.input_prefix.as_os_str().is_empty() {
        sequences = read_edges(&options.input_prefix)?;
        for record in &sequences {
            solid_edges.insert(record.sequence.clone());
        }
    }
    let mut mercy_edges = 0;
    if options.need_mercy {
        let candidates = read_binary_sequences(&suffixed_path(&options.input_prefix, ".cand"))?;
        let mut additions = Vec::new();
        for candidate in candidates {
            if candidate.len() < options.k + 2 {
                continue;
            }
            let mut has_in = vec![false; candidate.len()];
            let mut has_out = vec![false; candidate.len()];
            for offset in 0..=candidate.len() - options.k {
                let kmer = &candidate[offset..offset + options.k];
                for base in 0..4 {
                    let mut incoming = Vec::with_capacity(options.k + 1);
                    incoming.push(base);
                    incoming.extend_from_slice(kmer);
                    has_in[offset] |= contains_edge(&solid_edges, &incoming);
                    let mut outgoing = Vec::with_capacity(options.k + 1);
                    outgoing.extend_from_slice(kmer);
                    outgoing.push(base);
                    has_out[offset] |= contains_edge(&solid_edges, &outgoing);
                }
            }
            let mut last_no_out = None;
            for offset in 0..=candidate.len() - options.k {
                match (has_in[offset], has_out[offset]) {
                    (true, false) => last_no_out = Some(offset),
                    (false, true) => {
                        if let Some(start) = last_no_out.take() {
                            for position in start..offset {
                                additions.push(SequenceRecord {
                                    sequence: candidate[position..position + options.k + 1]
                                        .to_vec(),
                                    multiplicity: 1,
                                });
                                mercy_edges += 1;
                            }
                        }
                    }
                    (true, true) => last_no_out = None,
                    (false, false) => {}
                }
            }
        }
        sequences.extend(additions);
    }

    if !options.contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.contig,
            options.k + 1,
            options.k_from,
            options.k,
            true,
        )?);
        if !options.bubble_seq.as_os_str().is_empty() {
            sequences.extend(read_contigs(
                &options.bubble_seq,
                options.k + 1,
                0,
                0,
                true,
            )?);
        }
    }
    if !options.addi_contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.addi_contig,
            options.k + 1,
            0,
            0,
            true,
        )?);
    }
    if !options.local_contig.as_os_str().is_empty() {
        sequences.extend(read_contigs(
            &options.local_contig,
            options.k + 1,
            0,
            0,
            true,
        )?);
    }

    let mut bucket_sizes = [0_usize; NUM_BUCKETS];
    for_each_sequence_row(&sequences, options.k, |s, _| {
        bucket_sizes[bucket_for(&s)] += 1;
    });
    let memory_for_data = sequences
        .iter()
        .map(|record| record.sequence.len() + size_of::<SequenceRecord>())
        .sum::<usize>();
    let batches = bounded_bucket_batches(
        &bucket_sizes,
        options.host_mem,
        options.mem_flag,
        options.n_threads,
        size_of::<BwtRow>() + options.k + 64,
        memory_for_data,
    );
    let mut writer = SdbgWriter::new(&options.output_prefix, options.k, options.n_threads)?;
    for batch in batches {
        let selected = batch.into_iter().collect::<BTreeSet<_>>();
        let mut groups = BTreeMap::<Vec<u8>, Vec<BwtRow>>::new();
        for_each_sequence_row(&sequences, options.k, |s, row| {
            if selected.contains(&bucket_for(&s)) {
                groups.entry(s).or_default().push(row);
            }
        });
        writer.write_groups(groups, RowMultiplicity::Maximum)?;
    }
    let mut stats = writer.finish()?;
    stats.mercy_edges = mercy_edges;
    Ok(stats)
}

fn validate(options: &Seq2SdbgOptions) -> Result<(), String> {
    if options.input_prefix.as_os_str().is_empty()
        && options.contig.as_os_str().is_empty()
        && options.addi_contig.as_os_str().is_empty()
    {
        return Err("No input files!".to_string());
    }
    if options.k < 9 {
        return Err("kmer size must be >= 9!".to_string());
    }
    if options.k > MAX_K {
        return Err(format!("kmer size must be in 9..={MAX_K}"));
    }
    if options.host_mem == 0.0 {
        return Err("Please specify the host memory!".to_string());
    }
    if options.need_mercy && options.input_prefix.as_os_str().is_empty() {
        return Err("Mercy edge generation requires --input_prefix".to_string());
    }
    Ok(())
}

fn for_each_sequence_row(
    sequences: &[SequenceRecord],
    k: usize,
    mut callback: impl FnMut(Vec<u8>, BwtRow),
) {
    for record in sequences {
        if record.sequence.len() < k + 1 {
            continue;
        }
        let reverse = reverse_complement(&record.sequence);
        for orientation in [&record.sequence, &reverse] {
            for offset in 0..=orientation.len() - k + 1 {
                let full = offset + k <= orientation.len();
                let s = orientation[offset..offset + k - 1].to_vec();
                let a = if full {
                    orientation[offset + k - 1]
                } else {
                    SENTINEL
                };
                let b = if offset == 0 {
                    SENTINEL
                } else {
                    orientation[offset - 1]
                };
                let multiplicity = if offset > 0 && full {
                    record.multiplicity
                } else {
                    0
                };
                callback(s, BwtRow { a, b, multiplicity });
            }
        }
    }
}

fn read_edges(prefix: &Path) -> Result<Vec<SequenceRecord>, String> {
    let metadata = std::fs::read_to_string(suffixed_path(prefix, ".edges.info"))
        .map_err(|error| error.to_string())?;
    let mut tokens = metadata.split_whitespace();
    expect_token(&mut tokens, "kmer_size")?;
    let edge_k = parse_next(&mut tokens, "k-mer size")?;
    expect_token(&mut tokens, "words_per_edge")?;
    let words_per_edge: usize = parse_next(&mut tokens, "words per edge")?;
    expect_token(&mut tokens, "num_files")?;
    let num_files: usize = parse_next(&mut tokens, "number of files")?;
    expect_token(&mut tokens, "num_buckets")?;
    let num_buckets: usize = parse_next(&mut tokens, "number of buckets")?;
    expect_token(&mut tokens, "num_edges")?;
    let num_edges: usize = parse_next(&mut tokens, "number of edges")?;
    expect_token(&mut tokens, "is_sorted")?;
    let is_sorted: usize = parse_next(&mut tokens, "sorted flag")?;
    let mut buckets = Vec::with_capacity(num_buckets);
    for _ in 0..num_buckets {
        let bucket_id: usize = parse_next(&mut tokens, "bucket ID")?;
        let file_id: i64 = parse_next(&mut tokens, "file ID")?;
        let file_offset: u64 = parse_next(&mut tokens, "file offset")?;
        let total: usize = parse_next(&mut tokens, "bucket size")?;
        buckets.push((bucket_id, file_id, file_offset, total));
    }
    let mut records = Vec::with_capacity(num_edges);
    if is_sorted != 0 {
        for (_, file_id, file_offset, total) in buckets {
            if file_id < 0 {
                continue;
            }
            let file = File::open(suffixed_path(prefix, &format!(".edges.{file_id}")))
                .map_err(|error| error.to_string())?;
            let mut reader = BufReader::new(file);
            reader
                .seek(SeekFrom::Start(
                    file_offset * words_per_edge as u64 * size_of::<u32>() as u64,
                ))
                .map_err(|error| error.to_string())?;
            for _ in 0..total {
                records.push(read_edge(&mut reader, edge_k, words_per_edge)?);
            }
        }
    } else {
        if num_files == 0 && num_edges > 0 {
            return Err("unordered edge metadata has no input file".to_string());
        }
        if num_edges > 0 {
            let file =
                File::open(suffixed_path(prefix, ".edges.0")).map_err(|error| error.to_string())?;
            let mut reader = BufReader::new(file);
            for _ in 0..num_edges {
                records.push(read_edge(&mut reader, edge_k, words_per_edge)?);
            }
        }
    }
    Ok(records)
}

fn read_edge(
    reader: &mut dyn Read,
    edge_k: usize,
    words_per_edge: usize,
) -> Result<SequenceRecord, String> {
    let mut words = vec![0_u32; words_per_edge];
    for word in &mut words {
        let mut bytes = [0; 4];
        reader
            .read_exact(&mut bytes)
            .map_err(|error| format!("truncated edge record: {error}"))?;
        *word = u32::from_le_bytes(bytes);
    }
    let sequence = (0..edge_k + 1)
        .map(|index| compact_base(&words, index))
        .collect();
    let multiplicity = (words[words_per_edge - 1] & MAX_MULTIPLICITY as u32) as u16;
    Ok(SequenceRecord {
        sequence,
        multiplicity,
    })
}

pub(crate) fn read_binary_sequences(path: &Path) -> Result<Vec<Vec<u8>>, String> {
    let file = File::open(path).map_err(|error| error.to_string())?;
    let mut reader = BufReader::new(file);
    let mut sequences = Vec::new();
    loop {
        let mut length_bytes = [0; 4];
        match reader.read(&mut length_bytes[..1]) {
            Ok(0) => break,
            Ok(1) => {}
            Ok(_) => unreachable!(),
            Err(error) => return Err(error.to_string()),
        }
        reader
            .read_exact(&mut length_bytes[1..])
            .map_err(|error| format!("truncated binary sequence length: {error}"))?;
        let length = u32::from_le_bytes(length_bytes) as usize;
        let mut words = vec![0; length.div_ceil(BASES_PER_WORD)];
        for word in &mut words {
            let mut bytes = [0; 4];
            reader
                .read_exact(&mut bytes)
                .map_err(|error| format!("truncated binary sequence: {error}"))?;
            *word = u32::from_le_bytes(bytes);
        }
        sequences.push(
            (0..length)
                .map(|index| compact_base(&words, index))
                .collect(),
        );
    }
    Ok(sequences)
}

fn read_contigs(
    path: &Path,
    min_len: usize,
    k_from: usize,
    k_to: usize,
    reverse: bool,
) -> Result<Vec<SequenceRecord>, String> {
    let mut input = Input::file(path)?;
    let result = read_contig_records(input.reader(), min_len, k_from, k_to, reverse);
    finish_input(input, result)
}

fn read_contig_records(
    reader: &mut dyn std::io::BufRead,
    min_len: usize,
    k_from: usize,
    k_to: usize,
    reverse: bool,
) -> Result<Vec<SequenceRecord>, String> {
    let mut fastx = FastxReader::new(reader);
    let mut records = Vec::new();
    while let Some(record) = fastx.next_record()? {
        if record.sequence.len() < min_len {
            continue;
        }
        let flag = record
            .comment
            .get(5)
            .and_then(|value| (*value as char).to_digit(10))
            .ok_or_else(|| "invalid contig flag".to_string())? as usize;
        let multiplicity_text = record
            .comment
            .get(13..)
            .and_then(|tail| tail.split(|byte| byte.is_ascii_whitespace()).next())
            .ok_or_else(|| "invalid contig multiplicity".to_string())?;
        let multiplicity = std::str::from_utf8(multiplicity_text)
            .map_err(|error| error.to_string())?
            .parse::<f64>()
            .map_err(|error| error.to_string())?;
        let mut sequence = record.sequence;
        if k_from < k_to && flag & 0x2 != 0 {
            if sequence.len() < k_to + 1 {
                continue;
            }
            let extension = sequence[k_from..k_to].to_vec();
            sequence.extend_from_slice(&extension);
        }
        let mut sequence = sequence
            .iter()
            .map(|base| match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' | b'N' | b'n' => 2,
                b'T' | b't' => 3,
                _ => 0,
            })
            .collect::<Vec<u8>>();
        if reverse {
            sequence.reverse();
        }
        records.push(SequenceRecord {
            sequence,
            multiplicity: (multiplicity + 0.5) as u16,
        });
    }
    Ok(records)
}

fn contains_edge(edges: &BTreeSet<Vec<u8>>, edge: &[u8]) -> bool {
    if edges.contains(edge) {
        return true;
    }
    edges.contains(&reverse_complement(edge))
}

fn expect_token<'a>(
    tokens: &mut impl Iterator<Item = &'a str>,
    expected: &str,
) -> Result<(), String> {
    match tokens.next() {
        Some(token) if token == expected => Ok(()),
        _ => Err(format!("invalid edge metadata: expected {expected}")),
    }
}

fn parse_next<'a, T: std::str::FromStr>(
    tokens: &mut impl Iterator<Item = &'a str>,
    name: &str,
) -> Result<T, String> {
    tokens
        .next()
        .ok_or_else(|| format!("truncated edge metadata: missing {name}"))?
        .parse()
        .map_err(|_| format!("invalid edge metadata {name}"))
}

pub(crate) fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence.iter().rev().map(|base| 3 - *base).collect()
}

pub(crate) fn compact_base(words: &[u32], index: usize) -> u8 {
    let shift = 2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD);
    ((words[index / BASES_PER_WORD] >> shift) & 3) as u8
}

pub(crate) fn pack_bases(sequence: &[u8], words: usize) -> Vec<u32> {
    let mut packed = vec![0_u32; words];
    for (index, base) in sequence.iter().take(words * BASES_PER_WORD).enumerate() {
        packed[index / BASES_PER_WORD] |=
            (*base as u32) << (2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD));
    }
    packed
}

pub(crate) fn bucket_for(sequence: &[u8]) -> usize {
    let packed = pack_bases(sequence, 1);
    (packed[0] >> 16) as usize
}

pub(crate) struct SdbgWriter {
    files: Vec<BufWriter<File>>,
    offsets: Vec<usize>,
    records: Vec<SdbgBucketRecord>,
    prefix: PathBuf,
    k: usize,
    n_threads: usize,
    words_per_tip_label: usize,
    rank: usize,
    memory_passes: usize,
}

impl SdbgWriter {
    pub fn new(prefix: &Path, k: usize, n_threads: usize) -> Result<Self, String> {
        if n_threads == 0 {
            return Err("thread count must be positive".to_string());
        }
        let mut files = Vec::with_capacity(n_threads);
        for file_id in 0..n_threads {
            let file = File::create(suffixed_path(prefix, &format!(".sdbg.{file_id}")))
                .map_err(|error| error.to_string())?;
            files.push(BufWriter::new(file));
        }
        Ok(Self {
            files,
            offsets: vec![0; n_threads],
            records: vec![SdbgBucketRecord::default(); NUM_BUCKETS],
            prefix: prefix.to_path_buf(),
            k,
            n_threads,
            words_per_tip_label: k.div_ceil(BASES_PER_WORD),
            rank: 0,
            memory_passes: 0,
        })
    }

    pub fn write_groups(
        &mut self,
        groups: BTreeMap<Vec<u8>, Vec<BwtRow>>,
        multiplicity_mode: RowMultiplicity,
    ) -> Result<(), String> {
        self.memory_passes += 1;
        let mut buckets = BTreeMap::<usize, Vec<(Vec<u8>, Vec<BwtRow>)>>::new();
        for (s, rows) in groups {
            buckets.entry(bucket_for(&s)).or_default().push((s, rows));
        }
        let mut ranked = buckets.into_iter().collect::<Vec<_>>();
        ranked.sort_unstable_by(|a, b| {
            let size_a = a.1.iter().map(|(_, rows)| rows.len()).sum::<usize>();
            let size_b = b.1.iter().map(|(_, rows)| rows.len()).sum::<usize>();
            size_b.cmp(&size_a).then(b.0.cmp(&a.0))
        });

        for (bucket_id, mut bucket_groups) in ranked {
            let file_id = self.rank % self.n_threads;
            self.rank += 1;
            let mut record = SdbgBucketRecord {
                file_id,
                bucket_id,
                starting_offset: self.offsets[file_id],
                ..Default::default()
            };
            bucket_groups.sort_unstable_by(|a, b| a.0.cmp(&b.0));
            for (s, mut rows) in bucket_groups {
                rows.sort_unstable_by_key(|row| {
                    (
                        u8::from(row.a != SENTINEL),
                        row.a,
                        row.b,
                        Reverse(row.multiplicity),
                    )
                });
                let items =
                    postprocess_rows(&s, &rows, self.words_per_tip_label, multiplicity_mode);
                for item in items {
                    record.num_items += 1;
                    record.num_w[item.w as usize] += 1;
                    record.ones_in_last += item.last as usize;
                    let small_multiplicity = item.multiplicity.min(SMALL_MUL_SENTINEL as u16) as u8;
                    let packed =
                        SdbgItem::new(item.w, item.last, u8::from(item.tip), small_multiplicity);
                    self.files[file_id]
                        .write_all(&packed.to_le_bytes())
                        .map_err(|error| error.to_string())?;
                    self.offsets[file_id] += 2;
                    if item.multiplicity > MAX_SMALL_MUL as u16 {
                        self.files[file_id]
                            .write_all(&item.multiplicity.to_le_bytes())
                            .map_err(|error| error.to_string())?;
                        self.offsets[file_id] += 2;
                        record.num_large_mul += 1;
                    }
                    if item.tip {
                        record.num_tips += 1;
                        for word in item.tip_label {
                            self.files[file_id]
                                .write_all(&word.to_le_bytes())
                                .map_err(|error| error.to_string())?;
                            self.offsets[file_id] += 4;
                        }
                    }
                }
            }
            if record.num_items > 0 {
                self.records[bucket_id] = record;
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<SdbgBuildStats, String> {
        for file in &mut self.files {
            file.flush().map_err(|error| error.to_string())?;
        }
        let meta = SdbgMeta::from_bucket_records(
            self.records,
            self.k as u32,
            self.words_per_tip_label as u32,
        );
        let stats = SdbgBuildStats {
            item_count: meta.item_count(),
            tip_count: meta.tip_count(),
            ones_in_last: meta.ones_in_last(),
            mercy_edges: 0,
            memory_passes: self.memory_passes,
        };
        let info = File::create(suffixed_path(&self.prefix, ".sdbg_info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info);
        meta.serialize(&mut info)?;
        info.flush().map_err(|error| error.to_string())?;
        Ok(stats)
    }
}

pub(crate) fn bounded_bucket_batches(
    bucket_sizes: &[usize; NUM_BUCKETS],
    host_mem: f64,
    mem_flag: i32,
    n_threads: usize,
    bytes_per_row: usize,
    memory_for_data: usize,
) -> Vec<Vec<usize>> {
    let mut ranked = bucket_sizes
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, size)| *size > 0)
        .collect::<Vec<_>>();
    ranked.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(b.0.cmp(&a.0)));
    let total = ranked.iter().map(|(_, size)| *size).sum::<usize>();
    if total == 0 {
        return vec![Vec::new()];
    }
    let max_bucket = ranked[0].1;
    let desired = match mem_flag {
        0 => (total / 128).max(max_bucket),
        1 => (3 * total / ranked.len().max(1) * n_threads.max(1)).max(max_bucket),
        _ => total,
    };
    let available = (host_mem - memory_for_data as f64).max(0.0) as usize / bytes_per_row.max(1);
    let capacity = desired.min(available).max(max_bucket).min(total).max(1);
    let mut batches = Vec::new();
    let mut current = Vec::new();
    let mut current_size = 0;
    for (bucket, size) in ranked {
        if !current.is_empty() && current_size + size > capacity {
            batches.push(current);
            current = Vec::new();
            current_size = 0;
        }
        current.push(bucket);
        current_size += size;
    }
    if !current.is_empty() {
        batches.push(current);
    }
    batches
}

fn postprocess_rows(
    s: &[u8],
    rows: &[BwtRow],
    words_per_tip_label: usize,
    multiplicity_mode: RowMultiplicity,
) -> Vec<OutputItem> {
    let mut has_solid_a = 0_u8;
    let mut has_solid_b = 0_u8;
    let mut last_a = [0_usize; 4];
    for (index, row) in rows.iter().enumerate() {
        if row.a != SENTINEL && row.b != SENTINEL {
            has_solid_a |= 1 << row.a;
            has_solid_b |= 1 << row.b;
        }
        if row.a != SENTINEL && (row.b != SENTINEL || has_solid_a & (1 << row.a) == 0) {
            last_a[row.a as usize] = index;
        }
    }

    let mut output = Vec::new();
    let mut outputed_b = 0_u8;
    let mut start = 0;
    while start < rows.len() {
        let mut end = start + 1;
        while end < rows.len() && rows[end].a == rows[start].a && rows[end].b == rows[start].b {
            end += 1;
        }
        let row = rows[start];
        let mut skip = false;
        let mut tip = false;
        if row.a == SENTINEL {
            if has_solid_b & (1 << row.b) != 0 {
                skip = true;
            } else {
                tip = true;
            }
        }
        if row.b == SENTINEL && has_solid_a & (1 << row.a) != 0 {
            skip = true;
        }
        if !skip {
            let w = if row.b == SENTINEL {
                0
            } else if outputed_b & (1 << row.b) != 0 {
                row.b + 5
            } else {
                row.b + 1
            };
            let last = if row.a != SENTINEL && last_a[row.a as usize] == end - 1 {
                1
            } else {
                0
            };
            let multiplicity = match multiplicity_mode {
                RowMultiplicity::GroupSize => (end - start).min(MAX_MULTIPLICITY as usize) as u16,
                RowMultiplicity::Maximum => row.multiplicity,
            };
            outputed_b |= 1 << row.b;
            output.push(OutputItem {
                w,
                last,
                tip,
                multiplicity,
                tip_label: if tip {
                    let mut label = pack_bases(s, words_per_tip_label);
                    let k = s.len() + 1;
                    let words_per_substring = match multiplicity_mode {
                        RowMultiplicity::GroupSize => (2 * k + 4).div_ceil(32),
                        RowMultiplicity::Maximum => (2 * k + 20).div_ceil(32),
                    };
                    if words_per_substring == words_per_tip_label {
                        let last = label.last_mut().unwrap();
                        match multiplicity_mode {
                            RowMultiplicity::GroupSize => *last |= row.b as u32,
                            RowMultiplicity::Maximum => {
                                *last |= (row.b as u32) << 16;
                                *last |= (MAX_MULTIPLICITY - row.multiplicity) as u32;
                            }
                        }
                    }
                    label
                } else {
                    Vec::new()
                },
            });
        }
        start = end;
    }
    output
}

pub(crate) fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}
