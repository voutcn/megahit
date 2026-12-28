const BASES_PER_L1: usize = 1024;
const BASES_PER_L2: usize = 65_536;
const SELECT_SAMPLE_SIZE: usize = 4096;

#[derive(Clone, Debug)]
pub struct PackedRankSelect<const BASE: usize, const ALPHABET: usize, const SELECT: bool = true> {
    words: Vec<u64>,
    size: usize,
    char_count: [i64; ALPHABET],
    l1_occ: [Vec<u16>; ALPHABET],
    l2_occ: [Vec<i64>; ALPHABET],
    rank2itv: [Vec<u32>; ALPHABET],
}

impl<const BASE: usize, const ALPHABET: usize, const SELECT: bool>
    PackedRankSelect<BASE, ALPHABET, SELECT>
{
    pub fn new(words: Vec<u64>, size: usize) -> Self {
        assert!(BASE == 1 || BASE == 4);
        assert_eq!(words.len(), size.div_ceil(64 / BASE));
        let num_l1 = size.div_ceil(BASES_PER_L1) + 1;
        let num_l2 = size.div_ceil(BASES_PER_L2) + 1;
        let mut result = Self {
            words,
            size,
            char_count: [0; ALPHABET],
            l1_occ: std::array::from_fn(|_| vec![0; num_l1]),
            l2_occ: std::array::from_fn(|_| vec![0; num_l2]),
            rank2itv: std::array::from_fn(|_| Vec::new()),
        };
        for c in 0..ALPHABET {
            let mut count = 0_i64;
            for start in (0..size).step_by(BASES_PER_L1) {
                if start % BASES_PER_L2 == 0 {
                    result.l2_occ[c][start / BASES_PER_L2] = count;
                }
                result.l1_occ[c][start / BASES_PER_L1] =
                    (count - result.l2_occ[c][start / BASES_PER_L2]) as u16;
                let end = (start + BASES_PER_L1).min(size);
                count += result.count_range(c as u8, start, end);
            }
            result.l2_occ[c][num_l2 - 1] = count;
            result.l1_occ[c][num_l1 - 1] =
                (count - result.l2_occ[c][(num_l1 - 1) / (BASES_PER_L2 / BASES_PER_L1)]) as u16;
            result.char_count[c] = count;
            if SELECT {
                let mut intervals = Vec::with_capacity(count as usize / SELECT_SAMPLE_SIZE + 2);
                for i in 0..num_l1 {
                    while (intervals.len() * SELECT_SAMPLE_SIZE) < result.occ(c as u8, i) as usize {
                        intervals.push(i as u32 - 1);
                    }
                }
                intervals.push(num_l1 as u32 - 1);
                result.rank2itv[c] = intervals;
            }
        }
        result
    }

    pub fn allocated_bytes(&self) -> usize {
        self.words.capacity() * size_of::<u64>()
            + self
                .l1_occ
                .iter()
                .map(|v| v.capacity() * size_of::<u16>())
                .sum::<usize>()
            + self
                .l2_occ
                .iter()
                .map(|v| v.capacity() * size_of::<i64>())
                .sum::<usize>()
            + self
                .rank2itv
                .iter()
                .map(|v| v.capacity() * size_of::<u32>())
                .sum::<usize>()
    }

    #[inline(always)]
    pub fn rank(&self, c: u8, position: i64) -> i64 {
        if position < 0 {
            return 0;
        }
        let position = position as usize;
        if position >= self.size {
            return self.char_count[c as usize];
        }
        let pos = position + 1;
        let mut interval = pos.div_ceil(BASES_PER_L1);
        let mut sampled = interval * BASES_PER_L1;
        if sampled >= self.size {
            sampled -= BASES_PER_L1;
            interval -= 1;
        }
        if sampled > pos {
            self.occ(c, interval) - self.count_range(c, pos, sampled)
        } else if sampled < pos {
            self.occ(c, interval) + self.count_range(c, sampled, pos)
        } else {
            self.occ(c, interval)
        }
    }

    #[inline(always)]
    pub fn select(&self, c: u8, ranking: i64) -> u64 {
        if !SELECT || ranking < 0 || ranking >= self.char_count[c as usize] {
            return u64::MAX;
        }
        let k = ranking as usize;
        let mut left = self.rank2itv[c as usize][k / SELECT_SAMPLE_SIZE] as usize;
        let mut right = self.rank2itv[c as usize][k.div_ceil(SELECT_SAMPLE_SIZE)] as usize;
        while right > left {
            let middle = (right + left + 1) / 2;
            if self.occ(c, middle) > k as i64 {
                right = middle - 1;
            } else {
                left = middle;
            }
        }
        let remain = k + 1 - self.occ(c, left) as usize;
        let exceed = if (left + 1) * BASES_PER_L1 >= self.size {
            BASES_PER_L1
        } else {
            (self.occ(c, left + 1) - k as i64 - 1) as usize
        };
        if remain <= exceed * 2 {
            self.select_forward(c, left, remain)
        } else {
            self.select_backward(c, left, exceed)
        }
    }

    #[inline(always)]
    fn occ(&self, c: u8, interval: usize) -> i64 {
        self.l2_occ[c as usize][interval / (BASES_PER_L2 / BASES_PER_L1)]
            + i64::from(self.l1_occ[c as usize][interval])
    }

    #[inline(always)]
    fn base_at(&self, index: usize) -> u8 {
        let bases_per_word = 64 / BASE;
        ((self.words[index / bases_per_word] >> ((index % bases_per_word) * BASE)) as u8)
            & ((1 << BASE) - 1)
    }

    #[inline(always)]
    fn xor_mask(c: u8) -> u64 {
        if BASE == 1 {
            return 0;
        }
        let mut mask = 0_u64;
        for index in 0..64 / BASE {
            mask |= u64::from(c) << (index * BASE);
        }
        !mask
    }

    #[inline(always)]
    fn count_char_in_word(c: u8, mut value: u64) -> usize {
        if BASE == 1 {
            if c == 0 {
                (!value).count_ones() as usize
            } else {
                value.count_ones() as usize
            }
        } else {
            value ^= Self::xor_mask(c);
            value &= value >> 2;
            value &= value >> 1;
            (value & 0x1111_1111_1111_1111_u64).count_ones() as usize
        }
    }

    #[inline(always)]
    fn count_range(&self, c: u8, start: usize, end: usize) -> i64 {
        if start >= end {
            return 0;
        }
        let bases_per_word = 64 / BASE;
        let first_word = start.div_ceil(bases_per_word);
        let last_word = end / bases_per_word;
        let mut count = 0_usize;
        for index in start..end.min(first_word * bases_per_word) {
            count += usize::from(self.base_at(index) == c);
        }
        for word in first_word..last_word {
            count += Self::count_char_in_word(c, self.words[word]);
        }
        for index in last_word * bases_per_word..end {
            count += usize::from(self.base_at(index) == c);
        }
        count as i64
    }

    #[inline(always)]
    fn select_in_word(c: u8, mut remain: usize, mut value: u64) -> usize {
        if BASE == 1 && c == 0 {
            value = !value;
        }
        if BASE != 1 {
            value ^= Self::xor_mask(c);
            value &= value >> 2;
            value &= value >> 1;
            value &= 0x1111_1111_1111_1111_u64;
        }
        while remain > 1 {
            value &= value - 1;
            remain -= 1;
        }
        value.trailing_zeros() as usize / BASE
    }

    fn select_forward(&self, c: u8, interval: usize, mut remain: usize) -> u64 {
        let bases_per_word = 64 / BASE;
        let start = interval * BASES_PER_L1;
        let mut word = start / bases_per_word;
        loop {
            let count = Self::count_char_in_word(c, self.words[word]);
            if count >= remain {
                return (start
                    + (word - start / bases_per_word) * bases_per_word
                    + Self::select_in_word(c, remain, self.words[word]))
                    as u64;
            }
            remain -= count;
            word += 1;
        }
    }

    fn select_backward(&self, c: u8, interval: usize, mut exceed: usize) -> u64 {
        let bases_per_word = 64 / BASE;
        let end = (interval + 1) * BASES_PER_L1 / bases_per_word - 1;
        let mut word = end;
        let mut count = Self::count_char_in_word(c, self.words[word]);
        while count <= exceed {
            exceed -= count;
            word -= 1;
            count = Self::count_char_in_word(c, self.words[word]);
        }
        ((interval + 1) * BASES_PER_L1
            - bases_per_word * (end - word)
            - (bases_per_word - Self::select_in_word(c, count - exceed, self.words[word])))
            as u64
    }
}
