use crate::sdbg::{Sdbg, SdbgItem};

#[derive(Clone, Debug)]
pub struct ForwardLookup {
    ranks: Vec<u32>,
    last_positions: Vec<u32>,
}

impl ForwardLookup {
    pub fn new(items: &[SdbgItem]) -> Option<Self> {
        if !Sdbg::supports_u32_edge_index(items.len() as u64) {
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
