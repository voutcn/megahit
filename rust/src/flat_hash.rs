use crate::Kmer;

const PRIME64_1: u64 = 0x9e37_79b1_85eb_ca87;
const PRIME64_3: u64 = 0x1656_67b1_9e37_79f9;
const SECRET: [u32; 48] = [
    0xb8fe6c39, 0x23a44bbe, 0x7c01812c, 0xf721ad1c, 0xded46de9, 0x839097db, 0x7240a4a4, 0xb7b3671f,
    0xcb79e64e, 0xccc0e578, 0x825ad07d, 0xccff7221, 0xb8084674, 0xf743248e, 0xe03590e6, 0x813a264c,
    0x3c2852bb, 0x91c300cb, 0x88d0658b, 0x1b532ea3, 0x71644897, 0xa20df94e, 0x3819ef46, 0xa9deacd8,
    0xa8fa763f, 0xe39c343f, 0xf9dcbbc7, 0xc70b4f1d, 0x8a51e04b, 0xcdb45931, 0xc89f7ec9, 0xd9787364,
    0xeac5ac83, 0x34d3ebc3, 0xc581a0ff, 0xfa1363eb, 0x170ddd51, 0xb7f0da49, 0xd3165526, 0x29d4689e,
    0x2b16be58, 0x7d47a1fc, 0x8ff8b8d1, 0x7ad031ce, 0x45cb3a8f, 0x95160428, 0xafd7fbca, 0xbb4b407e,
];

fn secret_word(offset: usize) -> u64 {
    let index = offset / 4;
    u64::from(SECRET[index]) | (u64::from(SECRET[index + 1]) << 32)
}

fn mul_fold(left: u64, right: u64) -> u64 {
    let product = u128::from(left) * u128::from(right);
    product as u64 ^ (product >> 64) as u64
}

fn avalanche(mut value: u64) -> u64 {
    value ^= value >> 37;
    value = value.wrapping_mul(PRIME64_3);
    value ^ (value >> 32)
}

fn mix16_words(words: &[u64], data_index: usize, secret_offset: usize) -> u64 {
    mul_fold(
        words[data_index] ^ secret_word(secret_offset),
        words[data_index + 1] ^ secret_word(secret_offset + 8),
    )
}

pub(crate) fn xxh3_words(words: &[u64]) -> u64 {
    assert!(!words.is_empty() && words.len() <= 16);
    if words.len() == 1 {
        return avalanche(8_u64.wrapping_add(mul_fold(words[0] ^ secret_word(0), PRIME64_1)));
    }
    if words.len() == 2 {
        let first = words[0] ^ secret_word(0);
        let second = words[1] ^ secret_word(8);
        return avalanche(
            16_u64
                .wrapping_add(first.wrapping_add(second))
                .wrapping_add(mul_fold(first, second)),
        );
    }
    let length = words.len() * 8;
    let mut acc = (length as u64).wrapping_mul(PRIME64_1);
    if words.len() > 4 {
        if words.len() > 8 {
            if words.len() > 12 {
                acc = acc.wrapping_add(mix16_words(words, 6, 96));
                acc = acc.wrapping_add(mix16_words(words, (length - 64) / 8, 112));
            }
            acc = acc.wrapping_add(mix16_words(words, 4, 64));
            acc = acc.wrapping_add(mix16_words(words, (length - 48) / 8, 80));
        }
        acc = acc.wrapping_add(mix16_words(words, 2, 32));
        acc = acc.wrapping_add(mix16_words(words, (length - 32) / 8, 48));
    }
    acc = acc.wrapping_add(mix16_words(words, 0, 0));
    acc = acc.wrapping_add(mix16_words(words, (length - 16) / 8, 16));
    avalanche(acc)
}

pub(crate) trait Xxh3Key: Copy + Eq {
    fn xxh3_hash(&self) -> u64;
}

impl Xxh3Key for u64 {
    fn xxh3_hash(&self) -> u64 {
        xxh3_words(&[*self])
    }
}

impl Xxh3Key for u128 {
    fn xxh3_hash(&self) -> u64 {
        xxh3_words(&[*self as u64, (self >> 64) as u64])
    }
}

impl<const WORDS: usize> Xxh3Key for Kmer<WORDS> {
    fn xxh3_hash(&self) -> u64 {
        xxh3_words(self.words())
    }
}

const EMPTY: u8 = 0;
const TOMBSTONE: u8 = 1;
const FULL_BASE: u8 = 2;
const GROUP_WIDTH: usize = 16;

#[inline(always)]
fn fingerprint(hash: u64) -> u8 {
    FULL_BASE + (hash >> 57) as u8
}

#[inline(always)]
fn is_full(control: u8) -> bool {
    control >= FULL_BASE
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Slot<K, V> {
    key: K,
    value: V,
}

impl<K: Default, V: Default> Default for Slot<K, V> {
    fn default() -> Self {
        Self {
            key: K::default(),
            value: V::default(),
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct FlatXxhMap<K, V> {
    slots: Vec<Slot<K, V>>,
    control: Vec<u8>,
    len: usize,
    tombstones: usize,
}

impl<K: Xxh3Key + Default, V: Copy + Default> FlatXxhMap<K, V> {
    pub fn new() -> Self {
        Self {
            slots: Vec::new(),
            control: Vec::new(),
            len: 0,
            tombstones: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn clear(&mut self) {
        for slot in &mut self.slots {
            *slot = Slot::default();
        }
        self.control.fill(EMPTY);
        self.len = 0;
        self.tombstones = 0;
    }

    pub fn reserve(&mut self, additional: usize) {
        let required = (self.len + additional + 1).max(8);
        if required * 2 > self.slots.len() {
            self.rehash(required.next_power_of_two());
        }
    }

    fn rehash(&mut self, capacity: usize) {
        let capacity = capacity.max(16).next_power_of_two();
        let old_slots = std::mem::replace(&mut self.slots, vec![Slot::default(); capacity]);
        let old_control = std::mem::replace(&mut self.control, vec![EMPTY; capacity]);
        self.len = 0;
        self.tombstones = 0;
        for (slot, control) in old_slots.into_iter().zip(old_control) {
            if is_full(control) {
                self.insert_rehashed(slot.key, slot.value);
            }
        }
    }

    fn insert_rehashed(&mut self, key: K, value: V) {
        let hash = key.xxh3_hash();
        let fingerprint = fingerprint(hash);
        let mask = self.slots.len() - 1;
        let mut group = (hash as usize & mask) & !(GROUP_WIDTH - 1);
        loop {
            for lane in 0..GROUP_WIDTH {
                let index = group + lane;
                if !is_full(self.control[index]) {
                    self.slots[index] = Slot { key, value };
                    self.control[index] = fingerprint;
                    self.len += 1;
                    return;
                }
            }
            group = (group + GROUP_WIDTH) & mask;
        }
    }

    fn prepare_insert(&mut self) {
        if self.slots.is_empty() {
            self.rehash(16);
            return;
        }
        if (self.len + self.tombstones + 1) * 8 > self.slots.len() * 7 {
            let capacity = if self.tombstones > self.len {
                self.slots.len()
            } else {
                self.slots.len() * 2
            };
            self.rehash(capacity);
        }
    }

    fn find(&self, key: &K) -> Option<usize> {
        self.find_with_hash(key, key.xxh3_hash())
    }

    fn find_with_hash(&self, key: &K, hash: u64) -> Option<usize> {
        if self.slots.is_empty() {
            return None;
        }
        let mask = self.slots.len() - 1;
        let fingerprint = fingerprint(hash);
        let mut group = (hash as usize & mask) & !(GROUP_WIDTH - 1);
        for _ in 0..self.slots.len() / GROUP_WIDTH {
            let mut matches = 0_u16;
            let mut empty = 0_u16;
            for lane in 0..GROUP_WIDTH {
                let control = self.control[group + lane];
                if control == fingerprint {
                    matches |= 1 << lane;
                }
                if control == EMPTY {
                    empty |= 1 << lane;
                }
            }
            while matches != 0 {
                let lane = matches.trailing_zeros() as usize;
                let index = group + lane;
                if self.slots[index].key == *key {
                    return Some(index);
                }
                matches &= matches - 1;
            }
            if empty != 0 {
                return None;
            }
            group = (group + GROUP_WIDTH) & mask;
        }
        None
    }

    fn find_for_insert(&mut self, key: &K) -> (usize, bool, u8) {
        self.prepare_insert();
        let hash = key.xxh3_hash();
        let fingerprint = fingerprint(hash);
        let mask = self.slots.len() - 1;
        let mut group = (hash as usize & mask) & !(GROUP_WIDTH - 1);
        let mut first_tombstone = None;
        for _ in 0..self.slots.len() / GROUP_WIDTH {
            let mut matches = 0_u16;
            let mut first_empty = None;
            for lane in 0..GROUP_WIDTH {
                let index = group + lane;
                let control = self.control[index];
                if control == fingerprint {
                    matches |= 1 << lane;
                } else if control == TOMBSTONE && first_tombstone.is_none() {
                    first_tombstone = Some(index);
                } else if control == EMPTY && first_empty.is_none() {
                    first_empty = Some(index);
                }
            }
            while matches != 0 {
                let lane = matches.trailing_zeros() as usize;
                let index = group + lane;
                if self.slots[index].key == *key {
                    return (index, true, fingerprint);
                }
                matches &= matches - 1;
            }
            if let Some(empty) = first_empty {
                return (first_tombstone.unwrap_or(empty), false, fingerprint);
            }
            group = (group + GROUP_WIDTH) & mask;
        }
        (
            first_tombstone.expect("flat hash probe exhausted"),
            false,
            fingerprint,
        )
    }

    pub fn get(&self, key: &K) -> Option<&V> {
        let index = self.find(key)?;
        Some(&self.slots[index].value)
    }

    pub fn get_with_hash(&self, key: &K, hash: u64) -> Option<&V> {
        let index = self.find_with_hash(key, hash)?;
        Some(&self.slots[index].value)
    }

    pub fn prefetch_hash(&self, hash: u64) {
        if self.slots.is_empty() {
            return;
        }
        let index = (hash as usize & (self.slots.len() - 1)) & !(GROUP_WIDTH - 1);
        let control = &self.control[index] as *const u8;
        let slot = &self.slots[index] as *const Slot<K, V>;
        #[cfg(target_arch = "aarch64")]
        unsafe {
            std::arch::asm!(
                "prfm pldl1keep, [{control}]",
                "prfm pldl1keep, [{slot}]",
                control = in(reg) control,
                slot = in(reg) slot,
                options(readonly, nostack, preserves_flags)
            );
        }
        #[cfg(target_arch = "x86_64")]
        unsafe {
            std::arch::x86_64::_mm_prefetch(control.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0);
            std::arch::x86_64::_mm_prefetch(slot.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0);
        }
        #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
        let _ = (control, slot);
    }

    pub fn get_mut(&mut self, key: &K) -> Option<&mut V> {
        let index = self.find(key)?;
        Some(&mut self.slots[index].value)
    }

    pub fn get_or_insert(&mut self, key: K, value: V) -> &mut V {
        let (index, occupied, fingerprint) = self.find_for_insert(&key);
        let slot = &mut self.slots[index];
        if !occupied {
            if self.control[index] == TOMBSTONE {
                self.tombstones -= 1;
            }
            *slot = Slot { key, value };
            self.control[index] = fingerprint;
            self.len += 1;
        }
        &mut slot.value
    }

    pub fn insert(&mut self, key: K, value: V) -> Option<V> {
        let (index, occupied, fingerprint) = self.find_for_insert(&key);
        let slot = &mut self.slots[index];
        if occupied {
            return Some(std::mem::replace(&mut slot.value, value));
        }
        if self.control[index] == TOMBSTONE {
            self.tombstones -= 1;
        }
        *slot = Slot { key, value };
        self.control[index] = fingerprint;
        self.len += 1;
        None
    }

    #[allow(dead_code)]
    pub fn remove(&mut self, key: &K) -> Option<V> {
        let index = self.find(key)?;
        let slot = &mut self.slots[index];
        let value = slot.value;
        slot.key = K::default();
        slot.value = V::default();
        self.control[index] = TOMBSTONE;
        self.len -= 1;
        self.tombstones += 1;
        Some(value)
    }

    pub fn iter(&self) -> impl Iterator<Item = (&K, &V)> {
        self.slots
            .iter()
            .zip(&self.control)
            .filter_map(|(slot, control)| {
                if is_full(*control) {
                    Some((&slot.key, &slot.value))
                } else {
                    None
                }
            })
    }
}

impl<K, V> IntoIterator for FlatXxhMap<K, V>
where
    K: Xxh3Key + Default,
    V: Copy + Default,
{
    type Item = (K, V);
    type IntoIter = std::iter::FilterMap<
        std::iter::Zip<std::vec::IntoIter<Slot<K, V>>, std::vec::IntoIter<u8>>,
        fn((Slot<K, V>, u8)) -> Option<(K, V)>,
    >;

    fn into_iter(self) -> Self::IntoIter {
        fn occupied<K, V>((slot, control): (Slot<K, V>, u8)) -> Option<(K, V)> {
            if is_full(control) {
                Some((slot.key, slot.value))
            } else {
                None
            }
        }
        self.slots
            .into_iter()
            .zip(self.control)
            .filter_map(occupied::<K, V>)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Kmer;

    #[test]
    fn xxh3_words_match_cpp_literals() {
        let words = std::array::from_fn::<_, 9, _>(|index| {
            0x0102_0304_0506_0708_u64.wrapping_mul(index as u64 + 1)
        });
        let expected = [
            0x163d_7fc7_8f09_eb71,
            0xfb03_3222_c6f0_07f4,
            0x17cf_07ae_eee6_2e13,
            0x4dcd_8b78_9658_fbbf,
            0x5534_4377_bcfe_8b8d,
            0x14ab_40b5_35c1_8eb2,
            0xf78e_de39_86df_ec42,
            0xcce3_4d56_ae9a_8627,
            0xe409_24b5_e062_7190,
        ];
        for (index, expected) in expected.into_iter().enumerate() {
            assert_eq!(
                xxh3_words(&words[..=index]),
                expected,
                "length {}",
                (index + 1) * 8
            );
        }
    }

    #[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
    struct CollisionKey(u64);

    impl Xxh3Key for CollisionKey {
        fn xxh3_hash(&self) -> u64 {
            0x5eed
        }
    }

    #[test]
    fn collision_heavy_rehash_delete_and_reinsert_preserve_entries() {
        let mut map = FlatXxhMap::new();
        for key in 0..256_u64 {
            assert_eq!(
                *map.get_or_insert(CollisionKey(key), key as u16),
                key as u16
            );
        }
        assert_eq!(map.len(), 256);
        for key in 0..256_u64 {
            assert_eq!(map.get(&CollisionKey(key)), Some(&(key as u16)));
        }
        for key in (0..256_u64).step_by(3) {
            assert_eq!(map.remove(&CollisionKey(key)), Some(key as u16));
            assert_eq!(map.get(&CollisionKey(key)), None);
        }
        for key in (0..256_u64).step_by(3) {
            assert_eq!(*map.get_or_insert(CollisionKey(key), 999), 999);
        }
        for key in 0..256_u64 {
            let expected = if key % 3 == 0 { 999 } else { key as u16 };
            assert_eq!(map.get(&CollisionKey(key)), Some(&expected), "key {key}");
        }
    }

    #[test]
    fn first_insert_and_replace_have_distinct_semantics() {
        let mut map = FlatXxhMap::new();
        assert_eq!(*map.get_or_insert(7_u64, 11), 11);
        assert_eq!(*map.get_or_insert(7_u64, 99), 11);
        assert_eq!(map.insert(7_u64, 99), Some(11));
        assert_eq!(map.get(&7_u64), Some(&99));
        assert_eq!(map.insert(7_u64, 100), Some(99));
        assert_eq!(map.len(), 1);
    }

    #[test]
    fn palindrome_keys_are_not_duplicated() {
        let key = Kmer::<1>::from_ascii(b"AT");
        let mut map = FlatXxhMap::new();
        assert_eq!(*map.get_or_insert(key, 3_u16), 3);
        assert_eq!(*map.get_or_insert(key, 9_u16), 3);
        assert_eq!(map.len(), 1);
    }

    fn shuffled<T>(mut values: Vec<T>, mut state: u64) -> Vec<T> {
        for index in (1..values.len()).rev() {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            values.swap(index, state as usize % (index + 1));
        }
        values
    }

    fn sorted_entries(map: FlatXxhMap<u64, u16>) -> Vec<(u64, u16)> {
        let mut entries = map.into_iter().collect::<Vec<_>>();
        entries.sort_unstable();
        entries
    }

    static KEY_COMPARISONS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

    #[derive(Clone, Copy, Default)]
    struct FingerprintKey(u64);

    impl PartialEq for FingerprintKey {
        fn eq(&self, other: &Self) -> bool {
            KEY_COMPARISONS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            self.0 == other.0
        }
    }

    impl Eq for FingerprintKey {}

    impl Xxh3Key for FingerprintKey {
        fn xxh3_hash(&self) -> u64 {
            self.0
        }
    }

    #[test]
    fn fingerprint_miss_skips_nonmatching_key_comparisons() {
        let mut map = FlatXxhMap::new();
        for value in 0..64 {
            map.get_or_insert(FingerprintKey(value), 0_u16);
        }
        KEY_COMPARISONS.store(0, std::sync::atomic::Ordering::Relaxed);
        assert_eq!(map.get(&FingerprintKey(1_u64 << 57)), None);
        assert_eq!(
            KEY_COMPARISONS.load(std::sync::atomic::Ordering::Relaxed),
            0
        );
    }

    #[test]
    fn prehashed_lookup_and_prefetch_match_regular_lookup() {
        let mut map = FlatXxhMap::new();
        map.prefetch_hash(123);
        for value in 0..32_u64 {
            map.get_or_insert(Kmer::<1>::from_words([value]), value as u16);
        }
        for value in 0..40_u64 {
            let key = Kmer::<1>::from_words([value]);
            let hash = key.xxh3_hash();
            map.prefetch_hash(hash);
            assert_eq!(map.get_with_hash(&key, hash), map.get(&key));
        }
    }

    #[test]
    fn slot_storage_avoids_option_word_overhead() {
        assert_eq!(size_of::<Slot<u64, u16>>(), 16);
    }

    #[test]
    fn randomized_insertion_orders_merge_and_flush_deterministically() {
        let entries = (0..512_u64)
            .map(|key| {
                let key = key % 97;
                (key, (key % 11) as u16)
            })
            .collect::<Vec<_>>();
        let mut expected = FlatXxhMap::new();
        for &(key, multiplicity) in &entries {
            expected.get_or_insert(key, multiplicity);
        }
        let expected = sorted_entries(expected);
        for seed in 1..=8_u64 {
            let mut map = FlatXxhMap::new();
            for &(key, multiplicity) in &shuffled(entries.clone(), seed) {
                map.get_or_insert(key, multiplicity);
            }
            let mut merged = FlatXxhMap::new();
            for &(key, multiplicity) in &shuffled(entries.clone(), seed ^ 0x55) {
                merged.get_or_insert(key, multiplicity);
            }
            for (key, multiplicity) in merged {
                map.get_or_insert(key, multiplicity);
            }
            assert_eq!(sorted_entries(map), expected, "seed {seed}");
        }
    }
}
