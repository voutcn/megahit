use crate::Kmer;
use std::cmp::Ordering;

const INSERT_SORT_THRESHOLD: usize = 64;
const NUM_BINS: usize = 256;

pub trait KmsortItem: Copy {
    const N_BYTES: usize;

    fn kth_byte(&self, index: usize) -> u8;
    fn same_key(&self, other: &Self) -> bool;
    fn compare(&self, other: &Self) -> Ordering;
}

impl KmsortItem for u64 {
    const N_BYTES: usize = 8;

    fn kth_byte(&self, index: usize) -> u8 {
        (self >> (index * 8)) as u8
    }

    fn same_key(&self, other: &Self) -> bool {
        self == other
    }

    fn compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

impl KmsortItem for i64 {
    const N_BYTES: usize = 8;

    fn kth_byte(&self, index: usize) -> u8 {
        ((*self as u64 ^ (1_u64 << 63)) >> (index * 8)) as u8
    }

    fn same_key(&self, other: &Self) -> bool {
        self == other
    }

    fn compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

impl<const WORDS: usize> KmsortItem for Kmer<WORDS> {
    const N_BYTES: usize = WORDS * 8;

    fn kth_byte(&self, index: usize) -> u8 {
        (self.words()[WORDS - 1 - index / 8] >> ((index % 8) * 8)) as u8
    }

    fn same_key(&self, other: &Self) -> bool {
        self == other
    }

    fn compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

impl<K: KmsortItem + Ord, T: Copy + Ord> KmsortItem for (K, T) {
    const N_BYTES: usize = K::N_BYTES;

    fn kth_byte(&self, index: usize) -> u8 {
        self.0.kth_byte(index)
    }

    fn same_key(&self, other: &Self) -> bool {
        self.0.same_key(&other.0)
    }

    fn compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

pub fn kmsort<T: KmsortItem>(items: &mut [T]) {
    if items.len() <= 1 {
        return;
    }
    if items.len() <= INSERT_SORT_THRESHOLD {
        insert_sort(items);
        return;
    }
    radix_sort_core(items, T::N_BYTES - 1);
    let mut start = 0;
    while start < items.len() {
        let mut end = start + 1;
        while end < items.len() && items[start].same_key(&items[end]) {
            end += 1;
        }
        if end - start > 1 {
            items[start..end].sort_unstable_by(|a, b| a.compare(b));
        }
        start = end;
    }
}

fn insert_sort<T: KmsortItem>(items: &mut [T]) {
    for i in 1..items.len() {
        if items[i].compare(&items[i - 1]) == Ordering::Less {
            let tmp = items[i];
            items[i] = items[i - 1];
            let mut j = i - 1;
            while j > 0 && tmp.compare(&items[j - 1]) == Ordering::Less {
                items[j] = items[j - 1];
                j -= 1;
            }
            items[j] = tmp;
        }
    }
}

fn radix_sort_core<T: KmsortItem>(items: &mut [T], byte_index: usize) {
    let mut count = [0_usize; NUM_BINS];
    for item in items.iter() {
        count[item.kth_byte(byte_index) as usize] += 1;
    }

    let mut last = [0_usize; NUM_BINS + 1];
    for i in 1..NUM_BINS {
        last[i + 1] = last[i] + count[i - 1];
    }

    for i in 0..NUM_BINS {
        let end = last[i] + count[i];
        if end == items.len() {
            last[i + 1] = end;
            break;
        }
        while last[i + 1] != end {
            let mut swapper = items[last[i + 1]];
            let mut tag = swapper.kth_byte(byte_index) as usize;
            if tag != i {
                while tag != i {
                    std::mem::swap(&mut swapper, &mut items[last[tag + 1]]);
                    last[tag + 1] += 1;
                    tag = swapper.kth_byte(byte_index) as usize;
                }
                items[last[i + 1]] = swapper;
            }
            last[i + 1] += 1;
        }
    }

    if byte_index > 0 {
        for i in 0..NUM_BINS {
            let start = last[i];
            let end = last[i + 1];
            if count[i] > INSERT_SORT_THRESHOLD {
                radix_sort_core(&mut items[start..end], byte_index - 1);
            } else if count[i] > 1 {
                insert_sort(&mut items[start..end]);
            }
        }
    }
}
