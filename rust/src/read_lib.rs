use crate::io::{Input, finish_input};
use crate::sequence::{FastxReader, FastxRecord};
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const BASES_PER_WORD: usize = 16;
const LOOKUP_STEP: usize = 1024;
const SEQUENCES_PER_BATCH: usize = 1 << 22;
const BASES_PER_BATCH: usize = 1 << 28;

#[derive(Clone, Debug)]
pub struct SequencePackage {
    words: Vec<u32>,
    packed_len: usize,
    fixed_len: usize,
    num_fixed_len: usize,
    start_positions: Vec<usize>,
    max_len: usize,
    pos_to_id: Vec<usize>,
}

impl SequencePackage {
    pub fn new() -> Self {
        Self {
            words: Vec::new(),
            packed_len: 0,
            fixed_len: 0,
            num_fixed_len: 0,
            start_positions: vec![0],
            max_len: 0,
            pos_to_id: Vec::new(),
        }
    }

    pub fn clear(&mut self) {
        self.words.clear();
        self.packed_len = 0;
        self.start_positions.clear();
        self.start_positions.push(0);
        self.pos_to_id.clear();
        self.max_len = 0;
        self.fixed_len = 0;
        self.num_fixed_len = 0;
    }

    pub fn reserve_bases(&mut self, num_bases: usize) {
        let required = num_bases.div_ceil(BASES_PER_WORD);
        if self.words.capacity() < required {
            self.words.reserve(required - self.words.len());
        }
    }

    pub fn reserve_sequences(&mut self, num_sequences: usize) {
        let required = num_sequences.saturating_add(1);
        if self.start_positions.capacity() < required {
            self.start_positions
                .reserve(required - self.start_positions.len());
        }
    }

    pub fn seq_count(&self) -> usize {
        self.num_fixed_len + self.start_positions.len() - 1
    }

    pub fn base_count(&self) -> usize {
        self.packed_len
    }

    pub fn max_length(&self) -> usize {
        self.max_len
    }

    #[inline(always)]
    pub fn sequence_length(&self, sequence_id: usize) -> usize {
        debug_assert!(
            sequence_id < self.seq_count(),
            "sequence index out of bounds"
        );
        self.start_position(sequence_id + 1) - self.start_position(sequence_id)
    }

    #[inline(always)]
    pub fn sequence_start(&self, sequence_id: usize) -> usize {
        debug_assert!(
            sequence_id < self.seq_count(),
            "sequence index out of bounds"
        );
        self.start_position(sequence_id)
    }

    pub fn packed_base_at(&self, sequence_id: usize, index: usize) -> u8 {
        assert!(index < self.sequence_length(sequence_id));
        self.base_at(self.start_position(sequence_id) + index) as u8
    }

    #[inline(always)]
    pub fn sequence_words(&self, sequence_id: usize) -> (&[u32], usize) {
        debug_assert!(
            sequence_id < self.seq_count(),
            "sequence index out of bounds"
        );
        let start = self.start_position(sequence_id);
        let end = start + self.sequence_length(sequence_id);
        let first_word = start / BASES_PER_WORD;
        let last_word = end.div_ceil(BASES_PER_WORD);
        (&self.words[first_word..last_word], start % BASES_PER_WORD)
    }

    #[inline(always)]
    pub fn sequence_metadata(&self, sequence_id: usize) -> (usize, usize, &[u32], usize) {
        debug_assert!(
            sequence_id < self.seq_count(),
            "sequence index out of bounds"
        );
        let start = self.start_position(sequence_id);
        let end = self.start_position(sequence_id + 1);
        let length = end - start;
        let first_word = start / BASES_PER_WORD;
        let last_word = end.div_ceil(BASES_PER_WORD);
        (
            start,
            length,
            &self.words[first_word..last_word],
            start % BASES_PER_WORD,
        )
    }

    pub fn allocated_bytes(&self) -> usize {
        self.words.capacity() * size_of::<u32>()
            + self.start_positions.capacity() * size_of::<usize>()
            + self.pos_to_id.capacity() * size_of::<usize>()
    }

    pub fn append_string_sequence(&mut self, sequence: &[u8]) {
        if sequence.is_empty() {
            self.append_string_sequence(b"A");
            return;
        }
        self.update_length(sequence.len());
        let mut offset = self.packed_len % BASES_PER_WORD;
        for base in sequence {
            if offset == 0 {
                self.words.push(0);
            }
            let shift = 2 * (BASES_PER_WORD - 1 - offset);
            *self.words.last_mut().unwrap() |= encode_base(*base) << shift;
            offset = (offset + 1) % BASES_PER_WORD;
        }
        self.packed_len += sequence.len();
    }

    pub fn append_compact_sequence(&mut self, words: &[u32], len: usize) {
        self.append_compact(words, len, false);
    }

    pub fn append_reversed_compact_sequence(&mut self, words: &[u32], len: usize) {
        self.append_compact(words, len, true);
    }

    fn append_compact(&mut self, words: &[u32], len: usize, reversed: bool) {
        if len == 0 {
            self.append_compact_sequence(&[0], 1);
            return;
        }
        assert!(
            words.len() >= len.div_ceil(BASES_PER_WORD),
            "insufficient compact sequence words"
        );
        self.update_length(len);
        if reversed {
            for index in 0..len {
                self.push_base(compact_base(words, len - index - 1));
            }
            return;
        }
        let offset = self.packed_len % BASES_PER_WORD;
        let final_words = (self.packed_len + len).div_ceil(BASES_PER_WORD);
        if offset == 0 {
            self.words
                .extend_from_slice(&words[..len.div_ceil(BASES_PER_WORD)]);
        } else {
            let shift = 2 * offset;
            for word in words.iter().take(len.div_ceil(BASES_PER_WORD)) {
                *self.words.last_mut().unwrap() |= word >> shift;
                if self.words.len() < final_words {
                    self.words.push(word << (32 - shift));
                }
            }
        }
        self.packed_len += len;
        self.words
            .truncate(self.packed_len.div_ceil(BASES_PER_WORD));
        if self.packed_len % BASES_PER_WORD != 0 {
            let clean_shift = 32 - 2 * (self.packed_len % BASES_PER_WORD);
            let last = self.words.last_mut().unwrap();
            *last = (*last >> clean_shift) << clean_shift;
        }
    }

    pub fn fetch_sequence(&self, sequence_id: usize) -> Vec<u32> {
        let (_, len, words, start_offset) = self.sequence_metadata(sequence_id);
        let mut result = vec![0; len.div_ceil(BASES_PER_WORD)];
        if start_offset == 0 {
            result.copy_from_slice(words);
        } else {
            let shift = 2 * start_offset;
            for (index, word) in result.iter_mut().enumerate() {
                *word = words[index] << shift;
                if index + 1 < words.len() {
                    *word |= words[index + 1] >> (32 - shift);
                }
            }
        }
        if len % BASES_PER_WORD != 0 {
            let clean_shift = 32 - 2 * (len % BASES_PER_WORD);
            let last = result.last_mut().unwrap();
            *last = (*last >> clean_shift) << clean_shift;
        }
        result
    }

    pub fn build_index(&mut self) {
        self.pos_to_id.clear();
        let required = self.base_count() / LOOKUP_STEP + 4;
        if self.pos_to_id.capacity() < required {
            self.pos_to_id.reserve(required);
        }
        let mut absolute_offset = self.num_fixed_len * self.fixed_len;
        let mut current_id = self.num_fixed_len;
        while absolute_offset <= self.base_count() {
            while current_id < self.seq_count()
                && self.start_position(current_id + 1) <= absolute_offset
            {
                current_id += 1;
            }
            self.pos_to_id.push(current_id);
            absolute_offset += LOOKUP_STEP;
        }
        self.pos_to_id.push(self.seq_count());
        self.pos_to_id.push(self.seq_count());
    }

    #[inline(always)]
    pub fn get_seq_id(&self, full_offset: usize) -> usize {
        debug_assert!(
            full_offset < self.base_count(),
            "sequence offset out of bounds"
        );
        let fixed_bases = self.num_fixed_len * self.fixed_len;
        if full_offset < fixed_bases {
            return full_offset / self.fixed_len;
        }
        debug_assert!(!self.pos_to_id.is_empty(), "sequence index is not built");
        let lookup_entry = (full_offset - fixed_bases) / LOOKUP_STEP;
        let mut left = self.pos_to_id[lookup_entry];
        let mut right = self.pos_to_id[lookup_entry + 1];
        while left < right {
            let middle = (left + right) / 2;
            if self.start_positions[middle - self.num_fixed_len] > full_offset {
                right = middle - 1;
            } else if self.start_positions[middle - self.num_fixed_len + 1] <= full_offset {
                left = middle + 1;
            } else {
                return middle;
            }
        }
        left
    }

    pub fn write_sequences(&self, output: &mut dyn Write) -> Result<(), String> {
        for sequence_id in 0..self.seq_count() {
            let len = u32::try_from(self.sequence_length(sequence_id))
                .map_err(|_| "sequence is too long for a binary record".to_string())?;
            output
                .write_all(&len.to_le_bytes())
                .map_err(|error| error.to_string())?;
            let (words, offset) = self.sequence_words(sequence_id);
            if offset == 0 {
                let tail = self.sequence_length(sequence_id) % BASES_PER_WORD;
                for (index, word) in words.iter().enumerate() {
                    let mut word = *word;
                    if index + 1 == words.len() && tail != 0 {
                        word &= u32::MAX << (32 - 2 * tail);
                    }
                    output
                        .write_all(&word.to_le_bytes())
                        .map_err(|error| error.to_string())?;
                }
            } else {
                for word in self.fetch_sequence(sequence_id) {
                    output
                        .write_all(&word.to_le_bytes())
                        .map_err(|error| error.to_string())?;
                }
            }
        }
        Ok(())
    }

    fn update_length(&mut self, len: usize) {
        if self.num_fixed_len == 0 {
            self.num_fixed_len = 1;
            self.fixed_len = len;
            *self.start_positions.last_mut().unwrap() += len;
        } else if self.start_positions.len() == 1 && len == self.fixed_len {
            self.num_fixed_len += 1;
            *self.start_positions.last_mut().unwrap() += len;
        } else {
            let end = self.start_positions.last().unwrap() + len;
            self.start_positions.push(end);
        }
        self.max_len = self.max_len.max(len);
    }

    fn start_position(&self, sequence_id: usize) -> usize {
        if sequence_id < self.num_fixed_len {
            sequence_id * self.fixed_len
        } else {
            self.start_positions[sequence_id - self.num_fixed_len]
        }
    }

    #[inline(always)]
    fn push_base(&mut self, base: u32) {
        let offset = self.packed_len % BASES_PER_WORD;
        if offset == 0 {
            self.words.push(0);
        }
        let shift = 2 * (BASES_PER_WORD - 1 - offset);
        *self.words.last_mut().unwrap() |= (base & 3) << shift;
        self.packed_len += 1;
    }

    fn base_at(&self, index: usize) -> u32 {
        compact_base(&self.words, index)
    }
}

impl Default for SequencePackage {
    fn default() -> Self {
        Self::new()
    }
}

fn compact_base(words: &[u32], index: usize) -> u32 {
    let shift = 2 * (BASES_PER_WORD - 1 - index % BASES_PER_WORD);
    (words[index / BASES_PER_WORD] >> shift) & 3
}

const DNA_MAP: [u8; 256] = {
    let mut map = [0_u8; 256];
    map[b'C' as usize] = 1;
    map[b'c' as usize] = 1;
    map[b'G' as usize] = 2;
    map[b'g' as usize] = 2;
    map[b'N' as usize] = 2;
    map[b'n' as usize] = 2;
    map[b'T' as usize] = 3;
    map[b't' as usize] = 3;
    map
};

#[inline(always)]
fn encode_base(base: u8) -> u32 {
    DNA_MAP[base as usize] as u32
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SequenceLib {
    pub begin: i64,
    pub end: i64,
    pub max_length: usize,
    pub is_paired: bool,
    pub description: String,
}

#[derive(Debug)]
pub struct SequenceLibCollection {
    pub package: SequencePackage,
    pub libraries: Vec<SequenceLib>,
}

impl SequenceLibCollection {
    pub fn build(lib_file: impl AsRef<Path>, out_prefix: impl AsRef<Path>) -> Result<(), String> {
        let config = std::fs::read_to_string(lib_file.as_ref())
            .map_err(|error| format!("failed to open read library file: {error}"))?;
        let binary = File::create(suffixed_path(out_prefix.as_ref(), ".bin"))
            .map_err(|error| error.to_string())?;
        let mut binary = BufWriter::new(binary);
        let mut total_reads = 0_i64;
        let mut total_bases = 0_i64;
        let mut libraries = Vec::new();
        let mut lines = config.lines();

        while let Some(description) = lines.next() {
            let specification = lines
                .next()
                .ok_or_else(|| "missing read library specification".to_string())?;
            let mut fields = specification.split_whitespace();
            let kind = fields
                .next()
                .ok_or_else(|| "missing read library type".to_string())?;
            let first_path = fields
                .next()
                .ok_or_else(|| format!("missing input for read library {description}"))?;
            let begin = total_reads;
            let stats = match kind {
                "pe" => {
                    let second_path = fields
                        .next()
                        .ok_or_else(|| "paired library needs two input files".to_string())?;
                    let first = Input::file(first_path)?;
                    let second = Input::file(second_path)?;
                    read_paired(first, second, &mut binary)?
                }
                "se" | "interleaved" => {
                    let input = Input::file(first_path)?;
                    read_single(input, &mut binary)?
                }
                _ => {
                    return Err(format!(
                        "Cannot identify read library type {kind}\nValid types: pe, se, interleaved"
                    ));
                }
            };
            if kind != "se" && stats.reads % 2 != 0 {
                return Err(format!(
                    "PE library number of reads is odd: {}!\nFile(s): {description}",
                    stats.reads
                ));
            }
            total_reads += stats.reads;
            total_bases += stats.bases;
            libraries.push(SequenceLib {
                begin,
                end: total_reads,
                max_length: stats.max_length,
                is_paired: kind != "se",
                description: description.to_string(),
            });
        }
        binary.flush().map_err(|error| error.to_string())?;

        let info = File::create(suffixed_path(out_prefix.as_ref(), ".lib_info"))
            .map_err(|error| error.to_string())?;
        let mut info = BufWriter::new(info);
        writeln!(info, "{total_bases} {total_reads}").map_err(|error| error.to_string())?;
        for library in libraries {
            writeln!(info, "{}", library.description).map_err(|error| error.to_string())?;
            writeln!(
                info,
                "{} {} {} {}",
                library.begin,
                library.end,
                library.max_length,
                u8::from(library.is_paired)
            )
            .map_err(|error| error.to_string())?;
        }
        info.flush().map_err(|error| error.to_string())
    }

    pub fn read(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref();
        let metadata = std::fs::read_to_string(suffixed_path(path, ".lib_info"))
            .map_err(|error| error.to_string())?;
        let (total_bases, total_reads) = parse_size(&metadata)?;
        let mut lines = metadata.lines();
        lines.next();
        let mut libraries = Vec::new();
        while let Some(description) = lines.next() {
            let values = lines
                .next()
                .ok_or_else(|| "truncated read library metadata".to_string())?
                .split_whitespace()
                .collect::<Vec<_>>();
            if values.len() != 4 {
                return Err("invalid read library metadata".to_string());
            }
            libraries.push(SequenceLib {
                begin: parse_number(values[0], "library begin")?,
                end: parse_number(values[1], "library end")?,
                max_length: parse_number(values[2], "maximum read length")?,
                is_paired: match values[3] {
                    "0" => false,
                    "1" => true,
                    _ => return Err("invalid paired flag in read library metadata".to_string()),
                },
                description: description.to_string(),
            });
        }
        if total_bases < 0 || total_reads < 0 {
            return Err("negative read library size".to_string());
        }

        let mut package = SequencePackage::new();
        package.reserve_sequences(total_reads as usize);
        package.reserve_bases(total_bases as usize);
        let file = File::open(suffixed_path(path, ".bin")).map_err(|error| error.to_string())?;
        let mut reader = BufReader::new(file);
        let mut words = Vec::new();
        loop {
            let Some(len) = read_record_length(&mut reader)? else {
                break;
            };
            words.clear();
            words.resize((len as usize).div_ceil(BASES_PER_WORD), 0);
            for word in &mut words {
                let mut bytes = [0; 4];
                reader
                    .read_exact(&mut bytes)
                    .map_err(|error| format!("truncated binary read library record: {error}"))?;
                *word = u32::from_le_bytes(bytes);
            }
            package.append_compact_sequence(&words, len as usize);
        }
        package.build_index();
        Ok(Self { package, libraries })
    }

    pub fn get_size(path: impl AsRef<Path>) -> Result<(i64, i64), String> {
        let metadata = std::fs::read_to_string(suffixed_path(path.as_ref(), ".lib_info"))
            .map_err(|error| error.to_string())?;
        parse_size(&metadata)
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct LibraryStats {
    reads: i64,
    bases: i64,
    max_length: usize,
}

struct LibraryWriter<'a> {
    output: &'a mut dyn Write,
    package: SequencePackage,
    stats: LibraryStats,
}

impl<'a> LibraryWriter<'a> {
    fn new(output: &'a mut dyn Write) -> Self {
        Self {
            output,
            package: SequencePackage::new(),
            stats: LibraryStats::default(),
        }
    }

    fn append(&mut self, sequence: &[u8]) -> Result<(), String> {
        self.package.append_string_sequence(trim_n(sequence));
        if self.package.seq_count() >= SEQUENCES_PER_BATCH
            || (self.package.base_count() >= BASES_PER_BATCH && self.package.seq_count() % 2 == 0)
        {
            self.flush()?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<(), String> {
        self.package.write_sequences(self.output)?;
        self.stats.reads += self.package.seq_count() as i64;
        self.stats.bases += self.package.base_count() as i64;
        self.stats.max_length = self.stats.max_length.max(self.package.max_length());
        self.package.clear();
        Ok(())
    }

    fn finish(&mut self) -> Result<LibraryStats, String> {
        self.flush()?;
        Ok(self.stats)
    }
}

fn read_single(input: Input, output: &mut dyn Write) -> Result<LibraryStats, String> {
    let mut input = input;
    let mut writer = LibraryWriter::new(output);
    let result = read_single_records(input.reader(), &mut writer).and_then(|()| writer.finish());
    finish_input(input, result)
}

fn read_single_records(reader: &mut dyn BufRead, writer: &mut LibraryWriter) -> Result<(), String> {
    let mut reader = FastxReader::new(reader);
    let mut record = FastxRecord {
        name: Vec::new(),
        comment: Vec::new(),
        sequence: Vec::new(),
    };
    while reader.next_record_into(&mut record)? {
        writer.append(&record.sequence)?;
    }
    Ok(())
}

fn read_paired(
    first: Input,
    second: Input,
    output: &mut dyn Write,
) -> Result<LibraryStats, String> {
    let mut first = first;
    let mut second = second;
    let mut writer = LibraryWriter::new(output);
    let result = read_paired_records(first.reader(), second.reader(), &mut writer)
        .and_then(|()| writer.finish());
    let first_result = finish_input(first, result);
    let second_result = finish_input(second, Ok(()));
    match (first_result, second_result) {
        (Err(error), _) => Err(error),
        (Ok(_), Err(error)) => Err(error),
        (Ok(stats), Ok(())) => Ok(stats),
    }
}

fn read_paired_records(
    first: &mut dyn BufRead,
    second: &mut dyn BufRead,
    writer: &mut LibraryWriter,
) -> Result<(), String> {
    let mut first = FastxReader::new(first);
    let mut second = FastxReader::new(second);
    let mut first_record = FastxRecord {
        name: Vec::new(),
        comment: Vec::new(),
        sequence: Vec::new(),
    };
    let mut second_record = FastxRecord {
        name: Vec::new(),
        comment: Vec::new(),
        sequence: Vec::new(),
    };
    loop {
        let has_first = first.next_record_into(&mut first_record)?;
        let has_second = second.next_record_into(&mut second_record)?;
        if has_first && has_second {
            writer.append(&first_record.sequence)?;
            writer.append(&second_record.sequence)?;
        } else {
            return Ok(());
        }
    }
}

fn trim_n(sequence: &[u8]) -> &[u8] {
    let mut begin = sequence.len();
    let mut index = 0;
    while index < sequence.len() {
        if matches!(sequence[index], b'N' | b'n') {
            if begin < sequence.len() {
                break;
            }
        } else if begin == sequence.len() {
            begin = index;
        }
        index += 1;
    }
    &sequence[begin..index]
}

fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}

fn parse_size(metadata: &str) -> Result<(i64, i64), String> {
    let header = metadata
        .lines()
        .next()
        .ok_or_else(|| "empty read library metadata".to_string())?;
    let values = header.split_whitespace().collect::<Vec<_>>();
    if values.len() != 2 {
        return Err("invalid read library size".to_string());
    }
    Ok((
        parse_number(values[0], "total bases")?,
        parse_number(values[1], "total reads")?,
    ))
}

fn parse_number<T: std::str::FromStr>(value: &str, name: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("invalid {name} in read library metadata"))
}

fn read_record_length(reader: &mut dyn Read) -> Result<Option<u32>, String> {
    let mut bytes = [0; 4];
    match reader.read(&mut bytes[..1]) {
        Ok(0) => return Ok(None),
        Ok(1) => {}
        Ok(_) => unreachable!(),
        Err(error) => return Err(error.to_string()),
    }
    reader
        .read_exact(&mut bytes[1..])
        .map_err(|error| format!("truncated binary read length: {error}"))?;
    Ok(Some(u32::from_le_bytes(bytes)))
}
