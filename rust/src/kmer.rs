use crate::MAX_K;

const BASES_PER_WORD: usize = 32;
const BITS_PER_WORD: usize = 64;

#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Kmer<const WORDS: usize> {
    data: [u64; WORDS],
}

impl<const WORDS: usize> Default for Kmer<WORDS> {
    fn default() -> Self {
        Self { data: [0; WORDS] }
    }
}

impl<const WORDS: usize> Kmer<WORDS> {
    pub fn from_words(data: [u64; WORDS]) -> Kmer<WORDS> {
        assert!((1..=8).contains(&WORDS), "Kmer supports one to eight words");
        Kmer { data }
    }

    pub fn from_ascii(sequence: &[u8]) -> Kmer<WORDS> {
        assert!((1..=8).contains(&WORDS), "Kmer supports one to eight words");
        assert!(!sequence.is_empty() && sequence.len() <= WORDS * BASES_PER_WORD);
        let mut data = [0_u64; WORDS];
        for (index, base) in sequence.iter().enumerate() {
            let shift = (BASES_PER_WORD - 1 - index % BASES_PER_WORD) * 2;
            data[index / BASES_PER_WORD] |= u64::from(base & 3) << shift;
        }
        Kmer { data }
    }

    pub fn from_packed(sequence: &[u64], offset: usize, k: usize) -> Kmer<WORDS> {
        assert_valid_k::<WORDS>(k);
        assert!(
            offset + k <= sequence.len() * BASES_PER_WORD,
            "packed sequence is shorter than offset + k"
        );

        let source = &sequence[offset / BASES_PER_WORD..];
        let bit_offset = (offset % BASES_PER_WORD) * 2;
        let used_words = k.div_ceil(BASES_PER_WORD);
        let mut data = [0_u64; WORDS];

        if bit_offset == 0 {
            data[..used_words].copy_from_slice(&source[..used_words]);
        } else {
            for index in 0..used_words - 1 {
                data[index] = (source[index] << bit_offset)
                    | (source[index + 1] >> (BITS_PER_WORD - bit_offset));
            }
            data[used_words - 1] = source[used_words - 1] << bit_offset;
            if bit_offset + k * 2 > BITS_PER_WORD * used_words {
                data[used_words - 1] |=
                    source[used_words] >> ((BITS_PER_WORD - bit_offset) % BITS_PER_WORD);
            }
        }

        clean_tail(&mut data, k);
        Kmer { data }
    }

    pub fn from_packed_u32(sequence: &[u32], offset: usize, k: usize) -> Kmer<WORDS> {
        assert_valid_k::<WORDS>(k);
        assert!(
            offset + k <= sequence.len() * 16,
            "packed sequence is shorter than offset + k"
        );
        let mut data = [0_u64; WORDS];
        for (index, word) in data[..k.div_ceil(BASES_PER_WORD)].iter_mut().enumerate() {
            let len = (k - index * BASES_PER_WORD).min(BASES_PER_WORD);
            *word = load_packed_u32(sequence, offset + index * BASES_PER_WORD, len);
        }
        Kmer { data }
    }

    pub fn reverse_complement(&mut self, k: usize) -> &mut Self {
        assert_valid_k::<WORDS>(k);
        let used_words = k.div_ceil(BASES_PER_WORD);
        for word in &mut self.data[..used_words] {
            *word = reverse_complement_word(*word);
        }
        self.data[..used_words].reverse();

        if k % BASES_PER_WORD != 0 {
            let offset = (BASES_PER_WORD - k % BASES_PER_WORD) * 2;
            for index in 0..used_words - 1 {
                self.data[index] = (self.data[index] << offset)
                    | (self.data[index + 1] >> (BITS_PER_WORD - offset));
            }
            self.data[used_words - 1] <<= offset;
        }
        self
    }

    pub fn shift_append(&mut self, ch: u8, k: usize) {
        assert_valid_k::<WORDS>(k);
        let used_words = k.div_ceil(BASES_PER_WORD);
        for index in 0..used_words - 1 {
            self.data[index] =
                (self.data[index] << 2) | (self.data[index + 1] >> (BITS_PER_WORD - 2));
        }
        let shift = (BASES_PER_WORD - 1 - (k - 1) % BASES_PER_WORD) * 2;
        self.data[used_words - 1] = (self.data[used_words - 1] << 2) | (u64::from(ch & 3) << shift);
    }

    pub fn shift_preappend(&mut self, ch: u8, k: usize) {
        assert_valid_k::<WORDS>(k);
        let used_words = k.div_ceil(BASES_PER_WORD);
        for index in (1..used_words).rev() {
            self.data[index] =
                (self.data[index] >> 2) | (self.data[index - 1] << (BITS_PER_WORD - 2));
        }
        self.data[0] = (self.data[0] >> 2) | (u64::from(ch & 3) << (BITS_PER_WORD - 2));
        clean_tail(&mut self.data, k);
    }

    pub fn unique_format(&self, k: usize) -> Kmer<WORDS> {
        assert_valid_k::<WORDS>(k);
        let mut reverse = *self;
        reverse.reverse_complement(k);
        for index in 0..k.div_ceil(BASES_PER_WORD) {
            if self.data[index] < reverse.data[index] {
                return *self;
            }
            if self.data[index] > reverse.data[index] {
                return reverse;
            }
        }
        *self
    }

    pub fn base_at(&self, index: usize) -> u8 {
        assert!(index < WORDS * BASES_PER_WORD, "k-mer index out of bounds");
        let shift = (BASES_PER_WORD - 1 - index % BASES_PER_WORD) * 2;
        ((self.data[index / BASES_PER_WORD] >> shift) & 3) as u8
    }

    pub fn set_base(&mut self, index: usize, ch: u8) {
        assert!(index < WORDS * BASES_PER_WORD, "k-mer index out of bounds");
        let shift = (BASES_PER_WORD - 1 - index % BASES_PER_WORD) * 2;
        let word = &mut self.data[index / BASES_PER_WORD];
        *word = (*word & !(3_u64 << shift)) | (u64::from(ch & 3) << shift);
    }

    pub fn words(&self) -> &[u64; WORDS] {
        &self.data
    }
}

fn assert_valid_k<const WORDS: usize>(k: usize) {
    assert!((1..=8).contains(&WORDS), "Kmer supports one to eight words");
    assert!(k > 0 && k <= MAX_K + 1, "k must be in 1..=256");
    assert!(k <= WORDS * BASES_PER_WORD, "k exceeds Kmer capacity");
}

fn clean_tail<const WORDS: usize>(data: &mut [u64; WORDS], k: usize) {
    if k % BASES_PER_WORD != 0 {
        let clean_shift = (BASES_PER_WORD - k % BASES_PER_WORD) * 2;
        let last = k.div_ceil(BASES_PER_WORD) - 1;
        data[last] = (data[last] >> clean_shift) << clean_shift;
    }
}

#[inline(always)]
fn load_packed_u32(sequence: &[u32], offset: usize, len: usize) -> u64 {
    let source = &sequence[offset / 16..];
    let bit_offset = 2 * (offset % 16);
    let total_bits = bit_offset + 2 * len;
    let mut value = u64::from(source[0]) << 32;
    if total_bits > 32 {
        value |= u64::from(source[1]);
    }
    if bit_offset != 0 {
        value <<= bit_offset;
        if total_bits > 64 {
            value |= u64::from(source[2]) >> (32 - bit_offset);
        }
    }
    if len < BASES_PER_WORD {
        value &= u64::MAX << (BITS_PER_WORD - 2 * len);
    }
    value
}

fn reverse_complement_word(word: u64) -> u64 {
    let swapped_pairs =
        ((word & 0x5555_5555_5555_5555) << 1) | ((word & 0xaaaa_aaaa_aaaa_aaaa) >> 1);
    !swapped_pairs.reverse_bits()
}
