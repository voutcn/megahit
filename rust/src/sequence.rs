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

pub fn parse_fastx(input: &[u8]) -> Result<Vec<FastxRecord>, String> {
    let lines: Vec<&[u8]> = input
        .split(|byte| *byte == b'\n')
        .map(|line| line.strip_suffix(b"\r").unwrap_or(line))
        .collect();
    let mut records = Vec::new();
    let mut index = 0;

    while index < lines.len() {
        let line = lines[index];
        if !matches!(line.first(), Some(b'>') | Some(b'@')) {
            index += 1;
            continue;
        }

        let header = &line[1..];
        let separator = header.iter().position(|byte| byte.is_ascii_whitespace());
        let (name, comment) = match separator {
            Some(position) => (&header[..position], &header[position + 1..]),
            None => (header, &header[header.len()..]),
        };
        let mut record = FastxRecord {
            name: name.to_vec(),
            comment: comment.to_vec(),
            sequence: Vec::new(),
        };
        index += 1;

        let mut has_quality = false;
        while index < lines.len() {
            let line = lines[index];
            if matches!(line.first(), Some(b'>') | Some(b'@')) {
                break;
            }
            if line.first() == Some(&b'+') {
                has_quality = true;
                index += 1;
                break;
            }
            record.sequence.extend_from_slice(line);
            index += 1;
        }

        if has_quality {
            let mut quality_len = 0;
            while index < lines.len() && quality_len < record.sequence.len() {
                quality_len += lines[index].len();
                index += 1;
            }
            if quality_len != record.sequence.len() {
                return Err(format!(
                    "truncated quality for record {}",
                    String::from_utf8_lossy(&record.name)
                ));
            }
        }
        records.push(record);
    }

    Ok(records)
}
