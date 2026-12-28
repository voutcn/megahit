use crate::kmsort::{KmsortItem, kmsort};
use rayon::ThreadPool;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::mpsc::sync_channel;

pub(crate) const NUM_BUCKETS: usize = 1 << 16;
pub(crate) const DIFFERENTIAL_LIMIT: i64 = (1_i64 << 31) - 1;
const DEFAULT_LV1_SCAN_TIME: f64 = 8.0;
const MAX_LV1_SCAN_TIME: f64 = 128.0;
const LV1_BYTES_PER_ITEM: u64 = 4;

pub(crate) fn metadata_bytes(n_threads: usize) -> usize {
    4 * n_threads.max(1) * NUM_BUCKETS * size_of::<u64>()
        + 2 * NUM_BUCKETS * size_of::<u64>()
        + n_threads.max(1) * 64
}

pub(crate) struct DifferentialOffsets {
    values: Vec<AtomicU32>,
    special: Mutex<Vec<i64>>,
    sealed_special: Vec<i64>,
    sealed: bool,
}

impl DifferentialOffsets {
    fn new(len: usize) -> Self {
        Self {
            values: (0..len).map(|_| AtomicU32::new(0)).collect(),
            special: Mutex::new(Vec::new()),
            sealed_special: Vec::new(),
            sealed: false,
        }
    }

    fn seal_special(&mut self) {
        self.sealed_special = std::mem::take(self.special.get_mut().unwrap());
        self.sealed = true;
    }

    fn write(&self, index: usize, diff: i64, full_offset: i64) -> Result<(), String> {
        if diff < 0 {
            return Err(format!("negative differential offset: {diff}"));
        }
        let encoded = if diff > DIFFERENTIAL_LIMIT {
            let mut special = self.special.lock().unwrap();
            let token = DIFFERENTIAL_LIMIT + 1 + special.len() as i64;
            if token >= u32::MAX as i64 {
                return Err("Too many large difference items!".to_string());
            }
            special.push(full_offset);
            token as u32
        } else {
            diff as u32
        };
        let slot = self
            .values
            .get(index)
            .ok_or_else(|| format!("differential offset index {index} is out of bounds"))?;
        slot.store(encoded, Ordering::Relaxed);
        Ok(())
    }

    #[inline(always)]
    fn decode(&self, index: usize, current: i64) -> i64 {
        let encoded = self.values[index].load(Ordering::Relaxed);
        if i64::from(encoded) <= DIFFERENTIAL_LIMIT {
            current + i64::from(encoded)
        } else if self.sealed {
            self.sealed_special[encoded as usize - (DIFFERENTIAL_LIMIT as usize + 1)]
        } else {
            self.special.lock().unwrap()[encoded as usize - (DIFFERENTIAL_LIMIT as usize + 1)]
        }
    }

    fn special_len(&self) -> usize {
        if self.sealed {
            self.sealed_special.len()
        } else {
            self.special.lock().unwrap().len()
        }
    }

    #[cfg(test)]
    fn encoded_values(&self) -> Vec<u32> {
        self.values
            .iter()
            .map(|value| value.load(Ordering::Relaxed))
            .collect()
    }

    #[cfg(test)]
    fn special_values(&self) -> Vec<i64> {
        if self.sealed {
            self.sealed_special.clone()
        } else {
            self.special.lock().unwrap().clone()
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct ThreadMeta {
    pub seq_from: usize,
    pub seq_to: usize,
    pub bucket_sizes: Vec<u64>,
    pub bucket_begin: Vec<u64>,
    pub offset_base: i64,
}

pub(crate) struct BucketLayout {
    bucket_sizes: Vec<u64>,
    bucket_real_id: Vec<u32>,
    bucket_rank: Vec<u32>,
    bucket_begin: Vec<u64>,
    begin_start: usize,
    pub thread_meta: Vec<ThreadMeta>,
}

impl BucketLayout {
    fn new(thread_counts: Vec<Vec<u64>>, diff_bases: Vec<i64>) -> Self {
        let n_threads = thread_counts.len();
        let mut bucket_sizes = vec![0_u64; NUM_BUCKETS];
        for counts in &thread_counts {
            for (total, count) in bucket_sizes.iter_mut().zip(counts) {
                *total += count;
            }
        }
        let mut bucket_real_id = (0..NUM_BUCKETS as u32).collect::<Vec<_>>();
        bucket_real_id.sort_unstable_by(|a, b| {
            bucket_sizes[*b as usize]
                .cmp(&bucket_sizes[*a as usize])
                .then(b.cmp(a))
        });
        let mut bucket_rank = vec![0_u32; NUM_BUCKETS];
        for (rank, &bucket) in bucket_real_id.iter().enumerate() {
            bucket_rank[bucket as usize] = rank as u32;
        }
        let mut ranked_sizes = vec![0_u64; NUM_BUCKETS];
        for rank in 0..NUM_BUCKETS {
            ranked_sizes[rank] = bucket_sizes[bucket_real_id[rank] as usize];
        }
        let thread_meta = thread_counts
            .into_iter()
            .enumerate()
            .map(|(thread_id, counts)| {
                let mut ranked = vec![0_u64; NUM_BUCKETS];
                for rank in 0..NUM_BUCKETS {
                    ranked[rank] = counts[bucket_real_id[rank] as usize];
                }
                ThreadMeta {
                    seq_from: 0,
                    seq_to: 0,
                    bucket_sizes: ranked,
                    bucket_begin: Vec::new(),
                    offset_base: diff_bases[thread_id],
                }
            })
            .collect::<Vec<_>>();
        debug_assert_eq!(n_threads, thread_meta.len());
        Self {
            bucket_sizes: ranked_sizes,
            bucket_real_id,
            bucket_rank,
            bucket_begin: vec![0_u64; NUM_BUCKETS],
            begin_start: 0,
            thread_meta,
        }
    }

    fn real_id(&self, rank: usize) -> usize {
        self.bucket_real_id[rank] as usize
    }

    #[cfg(test)]
    fn rank(&self, bucket: usize) -> usize {
        self.bucket_rank[bucket] as usize
    }

    fn total_items(&self) -> u64 {
        self.bucket_sizes.iter().sum()
    }

    fn max_bucket_size(&self) -> u64 {
        self.bucket_sizes[0]
    }

    fn non_empty_buckets(&self) -> usize {
        self.bucket_sizes.iter().filter(|&&size| size != 0).count()
    }

    fn prepare_partitions(&mut self, num_sequences: usize) {
        let n_threads = self.thread_meta.len();
        let average = num_sequences / n_threads;
        for (thread_id, meta) in self.thread_meta.iter_mut().enumerate() {
            meta.seq_from = thread_id * average;
            meta.seq_to = if thread_id + 1 == n_threads {
                num_sequences
            } else {
                (thread_id + 1) * average
            };
        }
    }

    fn selection(&self, start: usize, end: usize) -> [bool; NUM_BUCKETS] {
        let mut selected = [false; NUM_BUCKETS];
        for rank in start..end {
            selected[self.real_id(rank)] = true;
        }
        selected
    }

    fn compute_thread_begin(&mut self, start: usize, end: usize) {
        self.begin_start = start;
        self.bucket_begin[start] = 0;
        for rank in start + 1..end {
            self.bucket_begin[rank] = self.bucket_begin[rank - 1] + self.bucket_sizes[rank - 1];
        }
        for meta in &mut self.thread_meta {
            meta.bucket_begin.clear();
            meta.bucket_begin.resize(end - start, 0);
        }
        for rank in start..end {
            self.thread_meta[0].bucket_begin[rank - start] = self.bucket_begin[rank];
        }
        for thread_id in 1..self.thread_meta.len() {
            for rank in start..end {
                let previous = &self.thread_meta[thread_id - 1];
                let begin = previous.bucket_begin[rank - start] + previous.bucket_sizes[rank];
                self.thread_meta[thread_id].bucket_begin[rank - start] = begin;
            }
        }
    }
}

struct OffsetFiller<'a> {
    offsets: &'a DifferentialOffsets,
    bucket_rank: &'a [u32],
    selected: &'a [bool; NUM_BUCKETS],
    start: usize,
    previous: Vec<i64>,
    indices: Vec<usize>,
}

impl<'a> OffsetFiller<'a> {
    fn new(
        offsets: &'a DifferentialOffsets,
        layout: &'a BucketLayout,
        thread_id: usize,
        start: usize,
        end: usize,
        selected: &'a [bool; NUM_BUCKETS],
    ) -> Self {
        let mut previous = vec![0_i64; end - start];
        let mut indices = vec![0_usize; end - start];
        let meta = &layout.thread_meta[thread_id];
        for rank in start..end {
            previous[rank - start] = meta.offset_base;
            indices[rank - start] = meta.bucket_begin[rank - start] as usize;
        }
        Self {
            offsets,
            bucket_rank: &layout.bucket_rank,
            selected,
            start,
            previous,
            indices,
        }
    }

    fn write(&mut self, bucket: usize, full_offset: i64) -> Result<(), String> {
        if !self.selected[bucket] {
            return Ok(());
        }
        let rank = self.bucket_rank[bucket] as usize;
        let relative = rank - self.start;
        let diff = full_offset - self.previous[relative];
        let index = self.indices[relative];
        self.offsets.write(index, diff, full_offset)?;
        self.indices[relative] += 1;
        self.previous[relative] = full_offset;
        Ok(())
    }
}

pub(crate) struct OffsetFetcher<'a> {
    offsets: &'a DifferentialOffsets,
    layout: &'a BucketLayout,
    bucket: usize,
    thread_id: usize,
    item_index: u64,
    item_count: u64,
    fetch_index: usize,
    full_offset: i64,
    finished: bool,
}

impl<'a> OffsetFetcher<'a> {
    fn new(offsets: &'a DifferentialOffsets, layout: &'a BucketLayout, bucket: usize) -> Self {
        Self {
            offsets,
            layout,
            bucket,
            thread_id: 0,
            item_index: 0,
            item_count: layout.thread_meta[0].bucket_sizes[bucket],
            fetch_index: layout.thread_meta[0].bucket_begin[bucket - layout.begin_start] as usize,
            full_offset: layout.thread_meta[0].offset_base,
            finished: false,
        }
    }

    fn remaining(&self) -> u64 {
        if self.thread_id >= self.layout.thread_meta.len() {
            return 0;
        }
        let current = self.item_count.saturating_sub(self.item_index);
        current
            + self.layout.thread_meta[self.thread_id + 1..]
                .iter()
                .map(|meta| meta.bucket_sizes[self.bucket])
                .sum::<u64>()
    }

    pub fn next(&mut self) -> Option<i64> {
        loop {
            if self.finished {
                return None;
            }
            if self.item_index < self.item_count {
                let full = self.offsets.decode(self.fetch_index, self.full_offset);
                self.full_offset = full;
                self.fetch_index += 1;
                self.item_index += 1;
                return Some(full);
            }
            self.thread_id += 1;
            if self.thread_id == self.layout.thread_meta.len() {
                self.finished = true;
                return None;
            }
            self.item_index = 0;
            self.item_count = self.layout.thread_meta[self.thread_id].bucket_sizes[self.bucket];
            self.full_offset = self.layout.thread_meta[self.thread_id].offset_base;
        }
    }
}

pub(crate) fn extract_offset_items<T, F>(
    fetcher: &mut OffsetFetcher<'_>,
    parallel_threshold: u64,
    operation: F,
) -> Vec<T>
where
    T: Send,
    F: Fn(i64) -> T + Sync + Send,
{
    let remaining = fetcher.remaining();
    if remaining < parallel_threshold {
        let mut items = Vec::with_capacity(remaining as usize);
        while let Some(full_offset) = fetcher.next() {
            items.push(operation(full_offset));
        }
        return items;
    }
    let chunk_size = usize::try_from(parallel_threshold)
        .unwrap_or(usize::MAX)
        .max(1);
    let mut items = Vec::with_capacity(remaining as usize);
    loop {
        let mut offsets = Vec::with_capacity(chunk_size.min(fetcher.remaining() as usize));
        while offsets.len() < chunk_size {
            let Some(full_offset) = fetcher.next() else {
                break;
            };
            offsets.push(full_offset);
        }
        if offsets.is_empty() {
            break;
        }
        items.extend(offsets.into_par_iter().map(&operation).collect::<Vec<_>>());
    }
    items
}

pub(crate) fn sort_offset_items<T>(items: &mut [T], parallel_threshold: usize)
where
    T: KmsortItem + Ord + Send,
{
    if items.len() >= parallel_threshold {
        items.par_sort_unstable();
    } else {
        kmsort(items);
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct MemoryPlan {
    pub lv1_items: u64,
    pub lv2_items: u64,
    pub bytes: u64,
}

fn adjust_item_numbers(
    mem_avail: u64,
    bytes_per_lv2_item: u64,
    min_lv1_items: u64,
    min_lv2_items: u64,
    max_lv2_items: u64,
) -> Result<(u64, u64), String> {
    let min_lv1_items = min_lv1_items.max(min_lv2_items);
    if (mem_avail as u128)
        < (min_lv1_items as u128 * LV1_BYTES_PER_ITEM as u128)
            + (min_lv2_items as u128 * bytes_per_lv2_item as u128)
    {
        return Err(format!(
            "Failed to adjust items number to fit in {mem_avail} bytes"
        ));
    }
    let mut num_lv1_items = 0_u64;
    let mut num_lv2_items = max_lv2_items;
    while num_lv1_items < num_lv2_items
        || num_lv1_items < min_lv1_items
        || num_lv2_items < min_lv2_items
    {
        let rounded = ((num_lv2_items as f64 * 0.95).round() as u64).max(min_lv2_items);
        num_lv2_items = if rounded == num_lv2_items && num_lv2_items > min_lv2_items {
            num_lv2_items - 1
        } else {
            rounded
        };
        num_lv1_items =
            mem_avail.saturating_sub(bytes_per_lv2_item * num_lv2_items) / LV1_BYTES_PER_ITEM;
        if num_lv2_items == min_lv2_items && num_lv1_items < min_lv1_items {
            return Err("No enough memory during item adjustment.".to_string());
        }
    }
    while num_lv2_items.saturating_mul(4) > num_lv1_items {
        if num_lv2_items as f64 * 0.95 >= min_lv2_items as f64 {
            num_lv2_items = (num_lv2_items as f64 * 0.95) as u64;
            num_lv1_items =
                mem_avail.saturating_sub(bytes_per_lv2_item * num_lv2_items) / LV1_BYTES_PER_ITEM;
        } else {
            break;
        }
    }
    Ok((num_lv1_items, num_lv2_items))
}

fn adjust_memory(
    layout: &BucketLayout,
    memory_for_data: u64,
    host_mem: u64,
    mem_flag: i32,
    n_threads: usize,
    bytes_per_lv2_item: usize,
    working_reserve: u64,
) -> Result<MemoryPlan, String> {
    let memory_for_data = memory_for_data.saturating_add(working_reserve);
    let total = layout.total_items();
    if total == 0 {
        return Ok(MemoryPlan::default());
    }
    let max_bucket = layout.max_bucket_size();
    let non_empty = layout.non_empty_buckets().max(1) as u64;
    let est_lv2 = (3 * total / non_empty * n_threads.max(1) as u64).max(max_bucket);
    let bytes_per_lv2_item = bytes_per_lv2_item.max(1) as u64;
    let min_lv1 = ((total as f64 / (MAX_LV1_SCAN_TIME - 0.5)) as u64).max(max_bucket);
    let min_memory = memory_for_data
        .saturating_add(min_lv1.saturating_mul(LV1_BYTES_PER_ITEM))
        .saturating_add(max_bucket.saturating_mul(bytes_per_lv2_item));
    let mem_remained = if min_memory > host_mem {
        min_memory - memory_for_data
    } else {
        host_mem - memory_for_data
    };
    let (mut lv1_items, lv2_items) = match mem_flag {
        1 => {
            let est_lv1 = ((total as f64 / (DEFAULT_LV1_SCAN_TIME - 0.5)) as u64).max(max_bucket);
            let needed = est_lv1 * LV1_BYTES_PER_ITEM + est_lv2 * bytes_per_lv2_item;
            if needed > mem_remained {
                adjust_item_numbers(
                    mem_remained,
                    bytes_per_lv2_item,
                    min_lv1,
                    max_bucket,
                    est_lv2,
                )?
            } else {
                (est_lv1, est_lv2)
            }
        }
        0 => {
            let est_lv1 = ((total as f64 / (MAX_LV1_SCAN_TIME - 0.5)) as u64).max(max_bucket);
            let needed = est_lv1 * LV1_BYTES_PER_ITEM + est_lv2 * bytes_per_lv2_item;
            if needed > mem_remained {
                adjust_item_numbers(
                    mem_remained,
                    bytes_per_lv2_item,
                    min_lv1,
                    max_bucket,
                    est_lv2,
                )?
            } else {
                adjust_item_numbers(needed, bytes_per_lv2_item, min_lv1, max_bucket, est_lv2)?
            }
        }
        _ => adjust_item_numbers(
            mem_remained,
            bytes_per_lv2_item,
            min_lv1,
            max_bucket,
            est_lv2,
        )?,
    };
    if lv1_items < min_lv1 {
        return Err("No enough memory".to_string());
    }
    lv1_items = lv1_items.min(total);
    Ok(MemoryPlan {
        lv1_items,
        lv2_items,
        bytes: lv1_items * LV1_BYTES_PER_ITEM + lv2_items * bytes_per_lv2_item,
    })
}

fn find_end_buckets(
    layout: &BucketLayout,
    start: usize,
    plan: MemoryPlan,
    bytes_per_lv2_item: usize,
    n_threads: usize,
) -> (usize, u64, u64) {
    let mut end = start;
    let mut used_threads = 0_usize;
    let mut num_lv2 = 0_u64;
    let mut num_lv1 = 0_u64;
    let capacity =
        plan.lv1_items * LV1_BYTES_PER_ITEM + plan.lv2_items * bytes_per_lv2_item.max(1) as u64;
    while end < NUM_BUCKETS {
        let size = layout.bucket_sizes[end];
        if used_threads < n_threads {
            num_lv2 += size;
            used_threads += 1;
        }
        if num_lv2 * bytes_per_lv2_item.max(1) as u64 + (num_lv1 + size) * 4 > capacity {
            return (end, num_lv1, num_lv2);
        }
        num_lv1 += size;
        end += 1;
    }
    (end, num_lv1, num_lv2)
}

pub(crate) trait DifferentialEngine: Sync {
    type Item: Send;
    type Output: Send;

    fn num_sequences(&self) -> usize;
    fn memory_for_data(&self) -> u64;
    fn output_memory(&self, output: &Self::Output) -> u64;
    fn output_memory_bound(&self, item_count: u64) -> u64;
    fn extraction_scratch_bytes(&self) -> u64 {
        0
    }
    fn encode_diff_base(&self, sequence_id: usize) -> i64;
    fn scan_sequence<F>(&self, sequence_id: usize, emit: &mut F) -> Result<(), String>
    where
        F: FnMut(usize, i64) -> Result<(), String>;
    fn extract_bucket(
        &self,
        bucket: usize,
        fetcher: &mut OffsetFetcher<'_>,
    ) -> Result<Vec<Self::Item>, String>;
    fn postprocess_bucket(
        &self,
        bucket: usize,
        items: Vec<Self::Item>,
    ) -> Result<Self::Output, String>;
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct EngineStats {
    pub lv1_iterations: usize,
    pub differential_offsets: u64,
    pub large_differences: u64,
    pub sort_working_bytes: u64,
    pub temp_files_remaining: usize,
    pub pending_outputs: usize,
}

#[cfg(test)]
pub(crate) struct EngineRun<O> {
    pub outputs: Vec<O>,
    pub stats: EngineStats,
}

fn pending_entry_bytes<E: DifferentialEngine>() -> u64 {
    (size_of::<(usize, E::Output, u64)>() + 3 * size_of::<usize>()) as u64
}

fn stream_rank_outputs<'a, E: DifferentialEngine>(
    engine: &'a E,
    layout: &'a BucketLayout,
    offsets: &'a DifferentialOffsets,
    ranks: &'a [usize],
    n_threads: usize,
    pool: &'a ThreadPool,
    consume: &'a mut (dyn FnMut(E::Output) -> Result<(), String> + Send + 'a),
) -> Result<(u64, usize), String> {
    pool.scope(|scope: &rayon::Scope<'a>| {
        let total = ranks.len();
        let pending_entry_bytes = pending_entry_bytes::<E>();
        let (sender, receiver) = sync_channel::<(usize, Result<E::Output, String>)>(n_threads);
        let spawn = |scope: &rayon::Scope<'a>, index: usize| {
            let rank = ranks[index];
            let bucket = layout.real_id(rank);
            let sender = sender.clone();
            scope.spawn(move |_| {
                let mut fetcher = OffsetFetcher::new(offsets, layout, rank);
                let result = engine
                    .extract_bucket(bucket, &mut fetcher)
                    .and_then(|items| engine.postprocess_bucket(bucket, items));
                let _ = sender.send((index, result));
            });
        };
        for index in 0..n_threads.min(total) {
            spawn(scope, index);
        }
        let mut next_spawn = n_threads.min(total);
        let mut next_consume = 0_usize;
        let mut received = 0_usize;
        let mut pending = BTreeMap::new();
        let mut pending_peak = 0_usize;
        let mut live_bytes = 0_u64;
        let mut peak = 0_u64;
        let mut error = None;
        while received < next_spawn {
            let Ok((index, result)) = receiver.recv() else {
                error.get_or_insert_with(|| "rank output channel closed".to_string());
                break;
            };
            received += 1;
            match result {
                Ok(output) => {
                    let bytes = engine
                        .output_memory(&output)
                        .saturating_add(pending_entry_bytes);
                    live_bytes = live_bytes.saturating_add(bytes);
                    peak = peak.max(live_bytes);
                    pending.insert(index, (output, bytes));
                    pending_peak = pending_peak.max(pending.len());
                }
                Err(result_error) => {
                    error.get_or_insert(result_error);
                }
            }
            while let Some((output, bytes)) = pending.remove(&next_consume) {
                if error.is_none() {
                    if let Err(consume_error) = consume(output) {
                        error = Some(consume_error);
                    }
                }
                live_bytes = live_bytes.saturating_sub(bytes);
                next_consume += 1;
            }
            while error.is_none() && next_spawn < total && next_spawn - next_consume < n_threads {
                spawn(scope, next_spawn);
                next_spawn += 1;
            }
        }
        if let Some(error) = error {
            Err(error)
        } else {
            Ok((peak, pending_peak))
        }
    })
}

pub(crate) fn run_engine_with_consumer<E: DifferentialEngine>(
    engine: &E,
    pool: &ThreadPool,
    host_mem: u64,
    mem_flag: i32,
    n_threads: usize,
    consume: &mut (dyn FnMut(E::Output) -> Result<(), String> + Send),
) -> Result<EngineStats, String> {
    if n_threads == 0 {
        return Err("thread count must be positive".to_string());
    }
    let num_sequences = engine.num_sequences();
    let average = num_sequences / n_threads;
    let ranges = (0..n_threads)
        .map(|thread_id| {
            let from = thread_id * average;
            let to = if thread_id + 1 == n_threads {
                num_sequences
            } else {
                (thread_id + 1) * average
            };
            (from, to)
        })
        .collect::<Vec<_>>();
    let counts = pool.install(|| {
        ranges
            .par_iter()
            .map(|&(from, to)| {
                let mut counts = vec![0_u64; NUM_BUCKETS];
                for sequence_id in from..to {
                    engine.scan_sequence(sequence_id, &mut |bucket, _| {
                        counts[bucket] += 1;
                        Ok(())
                    })?;
                }
                Ok::<Vec<u64>, String>(counts)
            })
            .collect::<Result<Vec<_>, String>>()
    })?;
    let diff_bases = ranges
        .iter()
        .map(|&(from, _)| {
            if from < num_sequences {
                engine.encode_diff_base(from)
            } else {
                i64::MAX
            }
        })
        .collect::<Vec<_>>();
    let mut layout = BucketLayout::new(counts, diff_bases);
    layout.prepare_partitions(num_sequences);
    let bytes_per_item = size_of::<E::Item>();
    let output_reserve = engine
        .output_memory_bound(layout.max_bucket_size())
        .saturating_mul(n_threads as u64);
    let extraction_reserve = engine
        .extraction_scratch_bytes()
        .saturating_mul(n_threads as u64);
    let pending_reserve = pending_entry_bytes::<E>().saturating_mul(n_threads as u64);
    let working_reserve = output_reserve
        .saturating_add(extraction_reserve)
        .saturating_add(pending_reserve);
    let plan = adjust_memory(
        &layout,
        engine
            .memory_for_data()
            .saturating_add(metadata_bytes(n_threads) as u64),
        host_mem,
        mem_flag,
        n_threads,
        bytes_per_item,
        working_reserve,
    )?;
    let mut stats = EngineStats::default();
    let mut start = 0_usize;
    while start < NUM_BUCKETS && layout.total_items() != 0 {
        let (end, num_lv1, num_lv2) =
            find_end_buckets(&layout, start, plan, bytes_per_item, n_threads);
        if end == start {
            return Err(format!(
                "unable to fit bucket rank {start} into Lv1/Lv2 memory"
            ));
        }
        let selected = layout.selection(start, end);
        layout.compute_thread_begin(start, end);
        let mut offsets = DifferentialOffsets::new(num_lv1 as usize);
        pool.install(|| {
            layout
                .thread_meta
                .par_iter()
                .enumerate()
                .map(|(thread_id, meta)| {
                    let mut filler =
                        OffsetFiller::new(&offsets, &layout, thread_id, start, end, &selected);
                    for sequence_id in meta.seq_from..meta.seq_to {
                        engine.scan_sequence(sequence_id, &mut |bucket, full_offset| {
                            filler.write(bucket, full_offset)
                        })?;
                    }
                    Ok::<(), String>(())
                })
                .collect::<Result<Vec<_>, String>>()
        })?;
        offsets.seal_special();
        let nonempty_ranks = (start..end)
            .filter(|&rank| layout.bucket_sizes[rank] != 0)
            .collect::<Vec<_>>();
        let base_working_bytes =
            num_lv1 * LV1_BYTES_PER_ITEM + num_lv2 * bytes_per_item.max(1) as u64;
        if n_threads == 1 {
            for &rank in &nonempty_ranks {
                let bucket = layout.real_id(rank);
                let mut fetcher = OffsetFetcher::new(&offsets, &layout, rank);
                let items = engine.extract_bucket(bucket, &mut fetcher)?;
                let output = engine.postprocess_bucket(bucket, items)?;
                let output_bytes = engine.output_memory(&output);
                stats.sort_working_bytes = stats.sort_working_bytes.max(
                    base_working_bytes
                        .saturating_add(output_bytes)
                        .saturating_add(extraction_reserve),
                );
                consume(output)?;
            }
        } else {
            let (output_peak, pending_peak) = stream_rank_outputs(
                engine,
                &layout,
                &offsets,
                &nonempty_ranks,
                n_threads,
                pool,
                &mut *consume,
            )?;
            stats.pending_outputs = stats.pending_outputs.max(pending_peak);
            stats.sort_working_bytes = stats.sort_working_bytes.max(
                base_working_bytes
                    .saturating_add(output_peak)
                    .saturating_add(extraction_reserve),
            );
        }
        stats.lv1_iterations += 1;
        stats.differential_offsets += num_lv1;
        stats.large_differences += offsets.special_len() as u64;
        start = end;
    }
    Ok(stats)
}

#[cfg(test)]
pub(crate) fn run_engine<E: DifferentialEngine>(
    engine: &E,
    pool: &ThreadPool,
    host_mem: u64,
    mem_flag: i32,
    n_threads: usize,
) -> Result<EngineRun<E::Output>, String> {
    let mut outputs = Vec::new();
    let stats =
        run_engine_with_consumer(engine, pool, host_mem, mem_flag, n_threads, &mut |output| {
            outputs.push(output);
            Ok(())
        })?;
    Ok(EngineRun { outputs, stats })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmsort::kmsort;
    use std::collections::BTreeMap;

    #[test]
    fn differential_offsets_match_cpp_literals() {
        let offsets = DifferentialOffsets::new(3);
        let base = 7_i64;
        let second = base + DIFFERENTIAL_LIMIT;
        let third = second + DIFFERENTIAL_LIMIT + 9;
        offsets.write(0, 0, base).unwrap();
        offsets.write(1, DIFFERENTIAL_LIMIT, second).unwrap();
        offsets.write(2, third - second, third).unwrap();
        assert_eq!(
            offsets.encoded_values(),
            vec![0, DIFFERENTIAL_LIMIT as u32, DIFFERENTIAL_LIMIT as u32 + 1]
        );
        assert_eq!(offsets.special_values(), vec![third]);
        assert_eq!(offsets.decode(0, base), base);
        assert_eq!(offsets.decode(1, base), second);
        assert_eq!(offsets.decode(2, second), third);
        assert!(offsets.write(0, -1, base).is_err());
    }

    #[test]
    fn large_difference_stores_full_offset_not_truncated_delta() {
        let offsets = DifferentialOffsets::new(2);
        let base = 11_i64;
        let full = base + 3 + DIFFERENTIAL_LIMIT + 1;
        offsets.write(0, 3, base + 3).unwrap();
        offsets.write(1, full - base - 3, full).unwrap();
        assert_eq!(offsets.encoded_values()[1], DIFFERENTIAL_LIMIT as u32 + 1);
        assert_eq!(offsets.special_values(), vec![full]);
        assert_eq!(offsets.decode(1, base + 3), full);
    }

    #[test]
    fn bucket_layout_is_largest_first_with_descending_id_ties() {
        let mut first = vec![0_u64; NUM_BUCKETS];
        let mut second = vec![0_u64; NUM_BUCKETS];
        first[1] = 4;
        second[1] = 6;
        first[2] = 10;
        second[3] = 5;
        let layout = BucketLayout::new(vec![first, second], vec![0, 100]);
        assert_eq!(layout.real_id(0), 2);
        assert_eq!(layout.real_id(1), 1);
        assert_eq!(layout.real_id(2), 3);
        assert_eq!(layout.rank(1), 1);
        assert_eq!(layout.rank(2), 0);
        assert_eq!(layout.real_id(NUM_BUCKETS - 1), 0);
        assert_eq!(layout.thread_meta[0].bucket_sizes[0], 10);
        assert_eq!(layout.thread_meta[0].bucket_sizes[1], 4);
        assert_eq!(layout.thread_meta[1].bucket_sizes[1], 6);
        assert_eq!(layout.thread_meta[1].offset_base, 100);
    }

    #[test]
    fn sequential_fetcher_uses_precomputed_thread_begins() {
        let mut first = vec![0_u64; NUM_BUCKETS];
        let mut second = vec![0_u64; NUM_BUCKETS];
        first[1] = 2;
        second[1] = 3;
        first[2] = 1;
        let mut layout = BucketLayout::new(vec![first, second], vec![0, 100]);
        layout.compute_thread_begin(0, 2);
        assert_eq!(layout.thread_meta[0].bucket_begin[..2], [0, 5]);
        assert_eq!(layout.thread_meta[1].bucket_begin[..2], [2, 6]);

        let offsets = DifferentialOffsets::new(5);
        offsets.write(0, 0, 0).unwrap();
        offsets.write(1, 0, 0).unwrap();
        offsets.write(2, 0, 100).unwrap();
        let large = 100 + DIFFERENTIAL_LIMIT + 1;
        offsets.write(3, large - 100, large).unwrap();
        offsets.write(4, 0, large).unwrap();
        let mut fetcher = OffsetFetcher::new(&offsets, &layout, 0);
        assert_eq!(fetcher.fetch_index, 0);
        let mut positions = Vec::new();
        let mut values = Vec::new();
        while let Some(value) = fetcher.next() {
            values.push(value);
            positions.push(fetcher.fetch_index);
        }
        assert_eq!(values, [0, 0, 100, large, large]);
        assert_eq!(positions, [1, 2, 3, 4, 5]);
        assert_eq!(fetcher.remaining(), 0);
    }

    #[test]
    fn parallel_large_sort_matches_kmsort_with_duplicates() {
        let mut state = 0x8f3d_21c4_97ab_6501_u64;
        let mut values = Vec::new();
        for _ in 0..5000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            values.push(state % 97);
        }
        let mut expected = values.clone();
        kmsort(&mut expected);
        let mut actual = values;
        sort_offset_items(&mut actual, 64);
        assert_eq!(actual, expected);
    }

    #[test]
    fn memory_item_adjustment_matches_cpp_rounding() {
        let (lv1, lv2) = adjust_item_numbers(1_000, 10, 10, 5, 20).unwrap();
        assert_eq!((lv1, lv2), (202, 19));
        assert_eq!(
            adjust_item_numbers(28, 24, 1, 1, 20).unwrap(),
            (1, 1),
            "rounded 95% steps must still make progress at tiny item counts"
        );
        assert!(adjust_item_numbers(1, 10, 10, 5, 20).is_err());
    }

    struct TestEngine {
        occurrences: Vec<Vec<(usize, i64)>>,
        bases: Vec<i64>,
        slow_bucket: Option<usize>,
        fail_bucket: Option<usize>,
    }

    impl DifferentialEngine for TestEngine {
        type Item = i64;
        type Output = (usize, Vec<i64>);

        fn num_sequences(&self) -> usize {
            self.occurrences.len()
        }

        fn memory_for_data(&self) -> u64 {
            0
        }

        fn output_memory(&self, output: &Self::Output) -> u64 {
            (size_of::<Self::Output>() + output.1.capacity() * size_of::<i64>()) as u64
        }

        fn output_memory_bound(&self, item_count: u64) -> u64 {
            size_of::<Self::Output>() as u64
                + item_count.saturating_mul((2 * size_of::<i64>()) as u64)
        }

        fn encode_diff_base(&self, sequence_id: usize) -> i64 {
            self.bases[sequence_id]
        }

        fn scan_sequence<F>(&self, sequence_id: usize, emit: &mut F) -> Result<(), String>
        where
            F: FnMut(usize, i64) -> Result<(), String>,
        {
            for &(bucket, full_offset) in &self.occurrences[sequence_id] {
                emit(bucket, full_offset)?;
            }
            Ok(())
        }

        fn extract_bucket(
            &self,
            _bucket: usize,
            fetcher: &mut OffsetFetcher<'_>,
        ) -> Result<Vec<Self::Item>, String> {
            let mut items = extract_offset_items(fetcher, 64, |full_offset| full_offset);
            items.sort_unstable();
            Ok(items)
        }

        fn postprocess_bucket(
            &self,
            bucket: usize,
            items: Vec<Self::Item>,
        ) -> Result<Self::Output, String> {
            if self.slow_bucket == Some(bucket) {
                std::thread::sleep(std::time::Duration::from_millis(1_000));
            }
            if self.fail_bucket == Some(bucket) {
                return Err(format!("injected rank error {bucket}"));
            }
            Ok((bucket, items))
        }
    }

    fn randomized_engine() -> (TestEngine, Vec<(usize, Vec<i64>)>) {
        let mut state = 0x4d59_5df4_d0f3_3173_u64;
        let mut occurrences = Vec::new();
        let mut bases = Vec::new();
        let mut expected = BTreeMap::<usize, Vec<i64>>::new();
        for sequence_id in 0..37_usize {
            let base = (sequence_id as i64) << 40;
            bases.push(base);
            let mut rows = Vec::new();
            for index in 0..127_i64 {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let bucket = (state as usize) % 53;
                let full_offset = base + index * 2;
                rows.push((bucket, full_offset));
                expected.entry(bucket).or_default().push(full_offset);
            }
            occurrences.push(rows);
        }
        for values in expected.values_mut() {
            values.sort_unstable();
        }
        let mut expected = expected.into_iter().collect::<Vec<_>>();
        expected.sort_unstable_by(|(bucket_a, values_a), (bucket_b, values_b)| {
            values_b
                .len()
                .cmp(&values_a.len())
                .then(bucket_b.cmp(bucket_a))
        });
        (
            TestEngine {
                occurrences,
                bases,
                slow_bucket: None,
                fail_bucket: None,
            },
            expected,
        )
    }

    fn run_test_engine(engine: &TestEngine) -> EngineRun<(usize, Vec<i64>)> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        run_engine(engine, &pool, 320, 0, 4).unwrap()
    }

    #[test]
    fn ranked_occurrences_merge_in_output_rank_order() {
        let engine = TestEngine {
            occurrences: vec![vec![(7168, 4), (0, 8), (1, 12), (0, 16)]],
            bases: vec![0],
            slow_bucket: None,
            fail_bucket: None,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let run = run_engine(&engine, &pool, 1_000_000, 1, 1).unwrap();
        assert_eq!(
            run.outputs,
            vec![(0, vec![8, 16]), (7168, vec![4]), (1, vec![12])]
        );
    }

    #[test]
    fn delayed_first_rank_bounds_pending_outputs_and_preserves_rank_order() {
        let bases = (1..=16)
            .map(|value| (value as i64) << 40)
            .collect::<Vec<_>>();
        let mut occurrences = (0..64).map(|offset| (0, offset * 2)).collect::<Vec<_>>();
        for bucket in 1..16 {
            occurrences.push((bucket, bases[bucket]));
        }
        let engine = TestEngine {
            occurrences: vec![occurrences],
            bases: vec![0],
            slow_bucket: Some(0),
            fail_bucket: None,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let run = run_engine(&engine, &pool, 1_000_000, 1, 4).unwrap();
        let expected = std::iter::once((0, (0..64).map(|offset| offset * 2).collect::<Vec<_>>()))
            .chain((1..16).rev().map(|bucket| (bucket, vec![bases[bucket]])))
            .collect::<Vec<_>>();
        assert_eq!(run.outputs, expected);
        assert!(
            run.stats.pending_outputs > 0,
            "later ranks were not retained"
        );
        assert!(
            run.stats.pending_outputs <= 4,
            "pending outputs {} exceeded the four-result bound",
            run.stats.pending_outputs
        );
    }

    #[test]
    fn delayed_rank_error_stops_admission_and_drains_in_flight_results() {
        let bases = (1..=16)
            .map(|value| (value as i64) << 40)
            .collect::<Vec<_>>();
        let mut occurrences = (0..64).map(|offset| (0, offset * 2)).collect::<Vec<_>>();
        for bucket in 1..16 {
            occurrences.push((bucket, bases[bucket]));
        }
        let engine = TestEngine {
            occurrences: vec![occurrences],
            bases: vec![0],
            slow_bucket: Some(0),
            fail_bucket: Some(15),
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut consumed = Vec::new();
        let error = run_engine_with_consumer(&engine, &pool, 1_000_000, 1, 4, &mut |output| {
            consumed.push(output);
            Ok(())
        })
        .unwrap_err();
        assert_eq!(error, "injected rank error 15");
        let expected = std::iter::once((0, (0..64).map(|offset| offset * 2).collect::<Vec<_>>()))
            .chain((1..16).rev().map(|bucket| (bucket, vec![bases[bucket]])))
            .collect::<Vec<_>>();
        assert!(consumed.len() < expected.len());
        assert_eq!(consumed, expected[..consumed.len()]);
    }

    #[test]
    fn randomized_offsets_sort_across_multiple_bounded_batches() {
        let (engine, expected) = randomized_engine();
        let run = run_test_engine(&engine);
        assert_eq!(run.outputs, expected);
        assert!(run.stats.lv1_iterations > 1);
        assert_eq!(run.stats.differential_offsets, 37 * 127);
        assert!(run.stats.sort_working_bytes <= 4 * 37 * 127 + 8 * 37 * 127);
    }

    #[test]
    fn duplicate_engine_runs_are_deterministic() {
        let (engine, _) = randomized_engine();
        let first = run_test_engine(&engine);
        let second = run_test_engine(&engine);
        assert_eq!(first.outputs, second.outputs);
        assert_eq!(first.stats, second.stats);
    }
}
