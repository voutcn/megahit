use crate::sdbg::{Sdbg, SdbgItem};

#[derive(Clone, Debug)]
pub struct ForwardLookup {
    ranks: Vec<u32>,
    last_positions: Vec<u32>,
}

impl ForwardLookup {
    pub fn new(items: &[SdbgItem]) -> Option<Self> {
        Self::new_with_size(items, items.len() as u64)
    }

    fn new_with_size(items: &[SdbgItem], size: u64) -> Option<Self> {
        if !Sdbg::supports_u32_edge_index(size) {
            return None;
        }
        let mut ranks = Vec::with_capacity(items.len());
        let mut counts = [0_u32; 9];
        let mut last_positions = Vec::new();
        for (index, item) in items.iter().enumerate() {
            let w = item.w as usize;
            counts[w] += 1;
            ranks.push(counts[w]);
            if item.last != 0 {
                last_positions.push(index as u32);
            }
        }
        ranks.shrink_to_fit();
        last_positions.shrink_to_fit();
        Some(Self {
            ranks,
            last_positions,
        })
    }

    #[cfg(test)]
    fn new_for_test(items: &[SdbgItem], size: u64) -> Option<Self> {
        Self::new_with_size(items, size)
    }

    #[inline(always)]
    pub fn rank_w(&self, position: usize) -> u32 {
        self.ranks[position]
    }

    #[inline(always)]
    pub fn select_last(&self, ranking: i64) -> u64 {
        if ranking < 0 {
            return u64::MAX;
        }
        self.last_positions
            .get(ranking as usize)
            .map_or(u64::MAX, |&position| position as u64)
    }

    pub fn allocated_bytes(&self) -> usize {
        self.ranks.capacity() * size_of::<u32>() + self.last_positions.capacity() * size_of::<u32>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsupported_size_returns_none_without_large_allocation() {
        let items = [SdbgItem::new(1, 1, 0, 1)];
        assert!(
            ForwardLookup::new_for_test(&items, u32::MAX as u64 - 1).is_none(),
            "unsupported representation length was accepted"
        );
        assert!(ForwardLookup::new_for_test(&items, u32::MAX as u64).is_none());
        assert!(ForwardLookup::new_for_test(&items, items.len() as u64).is_some());
    }

    #[test]
    fn allocated_bytes_uses_actual_vector_capacities() {
        let items = [
            SdbgItem::new(1, 1, 0, 1),
            SdbgItem::new(2, 0, 0, 1),
            SdbgItem::new(1, 1, 0, 1),
        ];
        let lookup = ForwardLookup::new(&items).unwrap();
        assert_eq!(
            lookup.allocated_bytes(),
            lookup.ranks.capacity() * size_of::<u32>()
                + lookup.last_positions.capacity() * size_of::<u32>()
        );
    }
}
