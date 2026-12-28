use std::io::BufRead;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PackedSequence {
    words: Vec<u64>,
    len: usize,
}

impl PackedSequence {
    pub fn from_ascii(ascii: &[u8]) -> PackedSequence {
        let mut packed = PackedSequence {
            words: vec![0; ascii.len().div_ceil(32)],
            len: ascii.len(),
        };
        for (index, base) in ascii.iter().enumerate() {
            packed.set_base(index, encode_base(*base));
        }
        packed
    }

    pub fn base_at(&self, index: usize) -> u8 {
        assert!(index < self.len, "sequence index out of bounds");
        let shift = 2 * (31 - index % 32);
        ((self.words[index / 32] >> shift) & 3) as u8
    }

    pub fn reverse_complement(&self) -> PackedSequence {
        let mut reverse = PackedSequence {
            words: vec![0; self.words.len()],
            len: self.len,
        };
        for index in 0..self.len {
            let base = self.base_at(self.len - 1 - index) ^ 3;
            reverse.set_base(index, base);
        }
        reverse
    }

    pub fn to_ascii(&self) -> Vec<u8> {
        (0..self.len)
            .map(|index| b"ACGT"[self.base_at(index) as usize])
            .collect()
    }

    pub fn words(&self) -> &[u64] {
        &self.words
    }

    fn set_base(&mut self, index: usize, base: u8) {
        let shift = 2 * (31 - index % 32);
        self.words[index / 32] |= u64::from(base & 3) << shift;
    }
}

fn encode_base(base: u8) -> u8 {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' | b'N' | b'n' => 2,
        b'T' | b't' => 3,
        _ => 0,
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastxRecord {
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub sequence: Vec<u8>,
}

pub struct FastxReader<R> {
    reader: R,
    pending_line: Option<Vec<u8>>,
    scratch: Vec<u8>,
}

impl<R: BufRead> FastxReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            pending_line: None,
            scratch: Vec::new(),
        }
    }

    pub fn next_record(&mut self) -> Result<Option<FastxRecord>, String> {
        let mut record = FastxRecord {
            name: Vec::new(),
            comment: Vec::new(),
            sequence: Vec::new(),
        };
        if self.next_record_into(&mut record)? {
            Ok(Some(record))
        } else {
            Ok(None)
        }
    }

    pub fn next_record_into(&mut self, record: &mut FastxRecord) -> Result<bool, String> {
        record.name.clear();
        record.comment.clear();
        record.sequence.clear();
        loop {
            if let Some(line) = self.pending_line.take() {
                self.scratch = line;
            } else if !read_fastx_line_into(&mut self.reader, &mut self.scratch)? {
                return Ok(false);
            }
            if matches!(self.scratch.first(), Some(b'>') | Some(b'@')) {
                break;
            }
        }

        let header = &self.scratch[1..];
        let separator = header.iter().position(|byte| byte.is_ascii_whitespace());
        let (name, comment) = match separator {
            Some(position) => (&header[..position], &header[position + 1..]),
            None => (header, &header[header.len()..]),
        };
        record.name.extend_from_slice(name);
        record.comment.extend_from_slice(comment);

        let mut has_quality = false;
        while read_fastx_line_into(&mut self.reader, &mut self.scratch)? {
            if matches!(self.scratch.first(), Some(b'>') | Some(b'@')) {
                self.pending_line = Some(std::mem::take(&mut self.scratch));
                break;
            }
            if self.scratch.first() == Some(&b'+') {
                has_quality = true;
                break;
            }
            record.sequence.extend_from_slice(&self.scratch);
        }

        if has_quality {
            let mut quality_len = 0;
            let mut quality_lines = 0;
            while quality_lines == 0 || quality_len < record.sequence.len() {
                if !read_fastx_line_into(&mut self.reader, &mut self.scratch)? {
                    break;
                }
                quality_lines += 1;
                quality_len += self.scratch.len();
            }
            if quality_lines == 0 || quality_len != record.sequence.len() {
                return Err(format!(
                    "truncated quality for record {}",
                    String::from_utf8_lossy(&record.name)
                ));
            }
        }
        Ok(true)
    }
}

fn read_fastx_line_into<R: BufRead>(reader: &mut R, line: &mut Vec<u8>) -> Result<bool, String> {
    line.clear();
    if reader
        .read_until(b'\n', line)
        .map_err(|error| error.to_string())?
        == 0
    {
        return Ok(false);
    }
    if line.last() == Some(&b'\n') {
        line.pop();
    }
    if line.last() == Some(&b'\r') {
        line.pop();
    }
    Ok(true)
}

pub fn parse_fastx(input: &[u8]) -> Result<Vec<FastxRecord>, String> {
    let mut reader = FastxReader::new(input);
    let mut records = Vec::new();
    while let Some(record) = reader.next_record()? {
        records.push(record);
    }
    Ok(records)
}
