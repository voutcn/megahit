use crate::contig_output::{ContigFile, ContigSink, output_contigs_with_pool};
use crate::sdbg::{MAX_MULTIPLICITY, Sdbg};
use crate::seq_to_sdbg::{ParallelActivity, indexed_map, suffixed_path};
use crate::unitig_graph::{UnitigGraph, VertexAdapter};
use rayon::ThreadPool;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::path::PathBuf;

#[derive(Clone, Debug)]
pub struct AssembleOptions {
    pub sdbg_name: PathBuf,
    pub output_prefix: PathBuf,
    pub num_cpu_threads: usize,
    pub local_width: u32,
    pub max_tip_len: i32,
    pub min_standalone: u32,
    pub min_depth: f64,
    pub is_final_round: bool,
    pub bubble_level: i32,
    pub merge_len: i32,
    pub merge_similar: f64,
    pub prune_level: i32,
    pub disconnect_ratio: f64,
    pub low_local_ratio: f64,
    pub cleaning_rounds: i32,
    pub output_standalone: bool,
    pub careful_bubble: bool,
}

impl Default for AssembleOptions {
    fn default() -> Self {
        Self {
            sdbg_name: PathBuf::new(),
            output_prefix: PathBuf::from("out"),
            num_cpu_threads: 0,
            local_width: 1000,
            max_tip_len: -1,
            min_standalone: 200,
            min_depth: -1.0,
            is_final_round: false,
            bubble_level: 2,
            merge_len: 20,
            merge_similar: 0.98,
            prune_level: 2,
            disconnect_ratio: 0.1,
            low_local_ratio: 0.2,
            cleaning_rounds: 5,
            output_standalone: false,
            careful_bubble: false,
        }
    }
}

pub fn run(options: &AssembleOptions) -> Result<(), String> {
    run_impl(options, true).map(|_| ())
}

fn run_impl(options: &AssembleOptions, parallel: bool) -> Result<usize, String> {
    if options.sdbg_name.as_os_str().is_empty() {
        return Err("no succinct de Bruijn graph name!".to_string());
    }
    if options.num_cpu_threads == 0 {
        std::thread::available_parallelism().map_err(|error| error.to_string())?;
    }
    let pool = if parallel {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(options.num_cpu_threads)
                .build()
                .map_err(|error| error.to_string())?,
        )
    } else {
        None
    };
    let activity = ParallelActivity::default();
    let mut sdbg = Sdbg::load_from_file(&options.sdbg_name)?;
    let is_k1 = sdbg.k() == 1;
    let max_tip_len = if options.max_tip_len == -1 {
        (sdbg.k() * 2) as i32
    } else {
        options.max_tip_len
    };
    let min_depth = if options.min_depth <= 0.0 {
        infer_min_depth(&sdbg)
    } else {
        options.min_depth
    };
    if max_tip_len > 0 && !is_k1 {
        remove_sdbg_tips_with_pool(&mut sdbg, max_tip_len, pool.as_ref())?;
    }
    let mut graph = UnitigGraph::new_with_threads(sdbg, options.num_cpu_threads)?;
    let bubble_path = suffixed_path(&options.output_prefix, ".bubble_seq.fa");
    let mut bubble_file = ContigFile::new(bubble_path)?;

    let cleaning_rounds = if is_k1 { 0 } else { options.cleaning_rounds };
    for round in 1..=cleaning_rounds {
        let mut changed = false;
        if round > 1 {
            changed |= remove_tips(&mut graph, max_tip_len as u32, pool.as_ref(), &activity)? > 0;
        }
        if options.bubble_level >= 1 {
            let removed = pop_naive_bubbles(
                &mut graph,
                true,
                if options.careful_bubble {
                    Some(&mut bubble_file)
                } else {
                    None
                },
                pool.as_ref(),
                &activity,
            )?;
            changed |= removed > 0;
        }
        if options.bubble_level >= 2 {
            let removed = pop_complex_bubbles(
                &mut graph,
                true,
                options.merge_len,
                options.merge_similar,
                if options.careful_bubble {
                    Some(&mut bubble_file)
                } else {
                    None
                },
                pool.as_ref(),
                &activity,
            )?;
            changed |= removed > 0;
        }
        changed |= disconnect_weak_links(
            &mut graph,
            options.disconnect_ratio,
            pool.as_ref(),
            &activity,
        )? > 0;
        if options.prune_level >= 3 {
            remove_low_depth(&mut graph, min_depth, pool.as_ref(), &activity)?;
            pop_naive_bubbles(
                &mut graph,
                true,
                if options.careful_bubble {
                    Some(&mut bubble_file)
                } else {
                    None
                },
                pool.as_ref(),
                &activity,
            )?;
            if options.bubble_level >= 2 && options.merge_len > 0 {
                pop_complex_bubbles(
                    &mut graph,
                    true,
                    options.merge_len,
                    options.merge_similar,
                    if options.careful_bubble {
                        Some(&mut bubble_file)
                    } else {
                        None
                    },
                    pool.as_ref(),
                    &activity,
                )?;
            }
        } else if options.prune_level >= 2 {
            remove_local_low_depth(
                &mut graph,
                min_depth,
                max_tip_len as u32,
                options.local_width,
                options.low_local_ratio.min(0.1),
                true,
                pool.as_ref(),
                &activity,
            )?;
        }
        if !changed {
            break;
        }
    }

    let mut contig_file = ContigFile::new(suffixed_path(&options.output_prefix, ".contigs.fa"))?;
    let mut standalone_file =
        ContigFile::new(suffixed_path(&options.output_prefix, ".final.contigs.fa"))?;
    if !(options.is_final_round && options.prune_level >= 1) {
        write_regular_output(
            &graph,
            &mut contig_file,
            &mut standalone_file,
            options.output_standalone,
            options.min_standalone,
            pool.as_ref(),
            &activity,
        )?;
    }

    let mut additional_file = if options.prune_level >= 1 {
        Some(ContigFile::new(suffixed_path(
            &options.output_prefix,
            ".addi.fa",
        ))?)
    } else {
        None
    };
    if options.prune_level >= 1 {
        iterate_local_low_depth(
            &mut graph,
            min_depth,
            max_tip_len as u32,
            options.local_width,
            options.low_local_ratio,
            options.is_final_round,
            pool.as_ref(),
            &activity,
        )?;
        if options.bubble_level >= 2 && options.merge_len > 0 {
            pop_complex_bubbles(
                &mut graph,
                false,
                options.merge_len,
                options.merge_similar,
                None,
                pool.as_ref(),
                &activity,
            )?;
        }
        if options.is_final_round {
            write_regular_output(
                &graph,
                &mut contig_file,
                &mut standalone_file,
                options.output_standalone,
                options.min_standalone,
                pool.as_ref(),
                &activity,
            )?;
        } else {
            output_contigs_with_pool(
                &graph,
                additional_file.as_mut().unwrap(),
                None,
                true,
                0,
                pool.as_ref(),
                &activity,
            )?;
        }
    }

    contig_file.finish()?;
    standalone_file.finish()?;
    bubble_file.finish()?;
    if let Some(file) = additional_file {
        file.finish()?;
    }
    Ok(if parallel { activity.peak().max(1) } else { 1 })
}

fn write_regular_output(
    graph: &UnitigGraph,
    contig_file: &mut ContigFile,
    standalone_file: &mut ContigFile,
    output_standalone: bool,
    min_standalone: u32,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<(), String> {
    if output_standalone {
        output_contigs_with_pool(
            graph,
            contig_file,
            Some(standalone_file),
            false,
            min_standalone,
            pool,
            activity,
        )?;
    } else {
        output_contigs_with_pool(
            graph,
            contig_file,
            None,
            false,
            min_standalone,
            pool,
            activity,
        )?;
    }
    Ok(())
}

pub fn infer_min_depth(graph: &Sdbg) -> f64 {
    let mut histogram = vec![0_usize; MAX_MULTIPLICITY as usize + 1];
    for edge in 0..graph.size() {
        if graph.is_valid_edge(edge) {
            histogram[graph.edge_multiplicity(edge) as usize] += 1;
        }
    }
    if histogram.iter().all(|&count| count == 0) {
        return 1.0;
    }
    let mut coverage = first_local_minimum(&histogram) as f64;
    let mut size = histogram.iter().sum::<usize>();
    for _ in 0..100 {
        let threshold = coverage.round().max(0.0) as usize;
        for (_, count) in histogram.iter_mut().enumerate().take(threshold) {
            size -= *count;
            *count = 0;
        }
        let median = median(&histogram, size);
        let next = (median as f64).sqrt();
        if (coverage - next).abs() < 1e-2 {
            return coverage;
        }
        coverage = next;
    }
    1.0
}

fn first_local_minimum(histogram: &[usize]) -> usize {
    let mut entries = histogram
        .iter()
        .enumerate()
        .filter(|(_, count)| **count > 0);
    let Some((mut minimum, mut minimum_count)) = entries
        .next()
        .map(|(multiplicity, &count)| (multiplicity, count))
    else {
        return 0;
    };
    let maximum = histogram.iter().rposition(|&count| count > 0).unwrap();
    let mut increasing = 0;
    for (multiplicity, &count) in entries {
        if count <= minimum_count {
            minimum = multiplicity;
            minimum_count = count;
            increasing = 0;
        } else {
            increasing += 1;
            if increasing >= 4 {
                break;
            }
        }
    }
    if minimum == maximum { 0 } else { minimum }
}

fn median(histogram: &[usize], size: usize) -> usize {
    let half = size / 2;
    let mut sum = 0_usize;
    for (multiplicity, &count) in histogram.iter().enumerate() {
        sum += count;
        if sum > half {
            return multiplicity;
        }
    }
    0
}

fn backward_sdbg_tip_into(
    graph: &Sdbg,
    edge: u64,
    length: i32,
    path: &mut Vec<u64>,
) -> (bool, Option<u64>) {
    path.clear();
    if !graph.outgoing_is_empty(edge) {
        return (false, None);
    }
    path.push(edge);
    let mut previous = None;
    let mut current = edge;
    let mut is_tip = false;
    for _ in 1..length {
        let (status, previous_edge) = graph.unique_prev_edge_status(current);
        previous = previous_edge;
        if status != 1 {
            is_tip = status == 0;
            break;
        }
        let previous_edge = previous_edge.unwrap();
        if graph.unique_next_edge(previous_edge) != Some(current) {
            is_tip = true;
            break;
        }
        path.push(previous_edge);
        current = previous_edge;
    }
    (is_tip, previous)
}

fn forward_sdbg_tip_into(
    graph: &Sdbg,
    edge: u64,
    length: i32,
    path: &mut Vec<u64>,
) -> (bool, Option<u64>) {
    path.clear();
    if !graph.incoming_is_empty(edge) {
        return (false, None);
    }
    path.push(edge);
    let mut previous = None;
    let mut current = edge;
    let mut is_tip = false;
    for _ in 1..length {
        let (status, next_edge) = graph.unique_next_edge_status(current);
        previous = next_edge;
        if status != 1 {
            is_tip = status == 0;
            break;
        }
        let next = next_edge.unwrap();
        if graph.unique_prev_edge(next) != Some(current) {
            is_tip = true;
            break;
        }
        path.push(next);
        current = next;
    }
    (is_tip, previous)
}

const SKIP_SDBG_TIP: u64 = u64::MAX;
const NO_SDBG_TIP_PREVIOUS: u64 = u64::MAX - 1;

fn sdbg_tip_code(is_tip: bool, previous: Option<u64>) -> u64 {
    if is_tip {
        previous.unwrap_or(NO_SDBG_TIP_PREVIOUS)
    } else {
        SKIP_SDBG_TIP
    }
}

fn apply_sdbg_tip(path: &[u64], code: u64, ignored: &mut [bool], to_remove: &mut [bool]) -> u64 {
    for &edge in path {
        to_remove[edge as usize] = true;
    }
    ignored[path[0] as usize] = true;
    ignored[*path.last().unwrap() as usize] = true;
    if code != NO_SDBG_TIP_PREVIOUS {
        ignored[code as usize] = false;
    }
    1
}

#[derive(Default)]
struct SdbgTipBatch {
    codes: Vec<u64>,
    paths: Vec<(u64, Vec<u64>)>,
}

fn sdbg_tip_batch(
    graph: &Sdbg,
    length: i32,
    backward: bool,
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> SdbgTipBatch {
    let item_count = graph.size() as usize;
    let worker_count = pool.current_num_threads();
    let partition_size = item_count.div_ceil(worker_count).max(1);
    let partitions = pool.install(|| {
        (0..worker_count)
            .into_par_iter()
            .map(|worker_id| {
                let _active = activity.enter();
                let start = (worker_id * partition_size).min(item_count);
                let end = (start + partition_size).min(item_count);
                let mut codes = Vec::with_capacity(end - start);
                let mut paths = Vec::new();
                let mut path = Vec::new();
                for edge in start..end {
                    let (is_tip, previous) = if backward {
                        backward_sdbg_tip_into(graph, edge as u64, length, &mut path)
                    } else {
                        forward_sdbg_tip_into(graph, edge as u64, length, &mut path)
                    };
                    codes.push(sdbg_tip_code(is_tip, previous));
                    if is_tip {
                        paths.push((edge as u64, path.clone()));
                    }
                }
                (codes, paths)
            })
            .collect::<Vec<_>>()
    });
    let mut result = SdbgTipBatch {
        codes: Vec::with_capacity(item_count),
        ..Default::default()
    };
    for (codes, paths) in partitions {
        result.codes.extend(codes);
        result.paths.extend(paths);
    }
    result
}

fn replay_sdbg_tips(batch: &SdbgTipBatch, ignored: &mut [bool], to_remove: &mut [bool]) -> u64 {
    let mut number_tips = 0_u64;
    let mut path_index = 0_usize;
    for (edge, code) in batch.codes.iter().copied().enumerate() {
        if code == SKIP_SDBG_TIP {
            continue;
        }
        let (path_edge, path) = &batch.paths[path_index];
        debug_assert_eq!(*path_edge, edge as u64);
        path_index += 1;
        if ignored[edge] {
            continue;
        }
        number_tips += apply_sdbg_tip(path, code, ignored, to_remove);
    }
    number_tips
}

fn trim_sdbg_with_pool(
    graph: &mut Sdbg,
    length: i32,
    ignored: &mut [bool],
    pool: &ThreadPool,
    activity: &ParallelActivity,
) -> Result<u64, String> {
    let backward = sdbg_tip_batch(graph, length, true, pool, activity);
    let mut to_remove = vec![false; graph.size() as usize];
    let mut number_tips = replay_sdbg_tips(&backward, ignored, &mut to_remove);
    let forward = sdbg_tip_batch(graph, length, false, pool, activity);
    number_tips += replay_sdbg_tips(&forward, ignored, &mut to_remove);
    for edge in 0..graph.size() {
        if to_remove[edge as usize] {
            graph.set_invalid_edge(edge);
        }
    }
    Ok(number_tips)
}

pub fn remove_sdbg_tips_with_pool(
    graph: &mut Sdbg,
    max_tip_len: i32,
    pool: Option<&ThreadPool>,
) -> Result<u64, String> {
    let Some(pool) = pool else {
        return Ok(remove_sdbg_tips(graph, max_tip_len));
    };
    if max_tip_len <= 0 {
        return Ok(0);
    }
    let activity = ParallelActivity::default();
    let mut ignored = indexed_map(Some(pool), &activity, graph.size() as usize, |edge| {
        let edge = edge as u64;
        let indegree_zero = graph.incoming_is_empty(edge);
        let outdegree_zero = graph.outgoing_is_empty(edge);
        Ok(!graph.is_valid_edge(edge) || (!indegree_zero && !outdegree_zero))
    })?;
    let mut removed = 0_u64;
    let mut length = 2;
    while length < max_tip_len {
        removed += trim_sdbg_with_pool(graph, length, &mut ignored, pool, &activity)?;
        length = length.saturating_mul(2);
    }
    removed += trim_sdbg_with_pool(graph, max_tip_len, &mut ignored, pool, &activity)?;
    Ok(removed)
}

pub fn remove_sdbg_tips(graph: &mut Sdbg, max_tip_len: i32) -> u64 {
    if max_tip_len <= 0 {
        return 0;
    }
    let mut ignored = vec![false; graph.size() as usize];
    for edge in 0..graph.size() {
        let indegree_zero = graph.incoming_is_empty(edge);
        let outdegree_zero = graph.outgoing_is_empty(edge);
        if !graph.is_valid_edge(edge) || (!indegree_zero && !outdegree_zero) {
            ignored[edge as usize] = true;
        }
    }
    let mut removed = 0_u64;
    let mut length = 2;
    while length < max_tip_len {
        removed += trim_sdbg(graph, length, &mut ignored);
        length = length.saturating_mul(2);
    }
    removed + trim_sdbg(graph, max_tip_len, &mut ignored)
}

fn trim_sdbg(graph: &mut Sdbg, length: i32, ignored: &mut [bool]) -> u64 {
    let mut number_tips = 0_u64;
    let mut to_remove = vec![false; graph.size() as usize];
    for edge in 0..graph.size() {
        if ignored[edge as usize] || !graph.outgoing_is_empty(edge) {
            continue;
        }
        let mut previous = None;
        let mut current = edge;
        let mut is_tip = false;
        let mut path = vec![edge];
        for _ in 1..length {
            let (status, previous_edge) = graph.unique_prev_edge_status(current);
            previous = previous_edge;
            if status != 1 {
                is_tip = status == 0;
                break;
            }
            let previous_edge = previous_edge.unwrap();
            if graph.unique_next_edge(previous_edge) != Some(current) {
                is_tip = true;
                break;
            }
            path.push(previous_edge);
            current = previous_edge;
        }
        if is_tip {
            for &edge in &path {
                to_remove[edge as usize] = true;
            }
            number_tips += 1;
            ignored[edge as usize] = true;
            ignored[*path.last().unwrap() as usize] = true;
            if let Some(previous) = previous {
                ignored[previous as usize] = false;
            }
        }
    }

    for edge in 0..graph.size() {
        if ignored[edge as usize] || !graph.incoming_is_empty(edge) {
            continue;
        }
        let mut next = None;
        let mut current = edge;
        let mut is_tip = false;
        let mut path = vec![edge];
        for _ in 1..length {
            let (status, next_edge) = graph.unique_next_edge_status(current);
            next = next_edge;
            if status != 1 {
                is_tip = status == 0;
                break;
            }
            let next_edge = next_edge.unwrap();
            if graph.unique_prev_edge(next_edge) != Some(current) {
                is_tip = true;
                break;
            }
            path.push(next_edge);
            current = next_edge;
        }
        if is_tip {
            for &edge in &path {
                to_remove[edge as usize] = true;
            }
            number_tips += 1;
            ignored[edge as usize] = true;
            ignored[*path.last().unwrap() as usize] = true;
            if let Some(next) = next {
                ignored[next as usize] = false;
            }
        }
    }
    for edge in 0..graph.size() {
        if to_remove[edge as usize] {
            graph.set_invalid_edge(edge);
        }
    }
    number_tips
}

pub(crate) fn remove_tips(
    graph: &mut UnitigGraph,
    max_tip_len: u32,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let mut removed = 0_u32;
    let mut threshold = 2_u32;
    while threshold < max_tip_len {
        removed += remove_tips_at_threshold(graph, threshold, pool, activity)?;
        graph.refresh_with_pool(false, pool, activity)?;
        threshold = threshold.saturating_mul(2).min(max_tip_len);
    }
    Ok(removed)
}

fn remove_tips_at_threshold(
    graph: &mut UnitigGraph,
    threshold: u32,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let decisions = indexed_map(pool, activity, graph.size(), |index| {
        let adapter = graph.make_vertex_adapter(index, 0);
        if graph.length(adapter) >= threshold {
            return Ok(false);
        }
        if graph.is_standalone(adapter) {
            return Ok(true);
        }
        let next = graph.next_adapters(adapter)?;
        let previous = graph.previous_adapters(adapter)?;
        if next.is_empty() && previous.is_empty() {
            Ok(true)
        } else if next.len() == 1 && previous.is_empty() {
            Ok(graph.average_depth(next[0]) > 8.0 * graph.average_depth(adapter))
        } else {
            Ok(next.is_empty()
                && previous.len() == 1
                && graph.average_depth(previous[0]) > 8.0 * graph.average_depth(adapter))
        }
    })?;
    let mut removed = 0_u32;
    for (index, delete) in decisions.into_iter().enumerate() {
        if delete {
            let adapter = graph.make_vertex_adapter(index, 0);
            removed += u32::from(graph.set_to_delete(adapter));
        }
    }
    Ok(removed)
}

pub(crate) fn disconnect_weak_links(
    graph: &mut UnitigGraph,
    local_ratio: f64,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let decisions = indexed_map(pool, activity, graph.size(), |index| {
        let mut to_disconnect = Vec::new();
        for strand in 0..2 {
            let adapter = graph.make_vertex_adapter(index, strand);
            if graph.is_standalone(adapter) || graph.is_palindrome(adapter) {
                continue;
            }
            let next = graph.next_adapters(adapter)?;
            if next.len() <= 1 {
                continue;
            }
            let total_depth = next
                .iter()
                .map(|&adapter| graph.average_depth(adapter))
                .sum::<f64>();
            for adapter in next {
                if graph.average_depth(adapter) <= local_ratio * total_depth {
                    to_disconnect.push(adapter);
                }
            }
        }
        Ok(to_disconnect)
    })?;
    let mut disconnected = 0_u32;
    for adapters in decisions {
        for adapter in adapters {
            disconnected += u32::from(graph.set_to_disconnect(adapter));
        }
    }
    graph.refresh_with_pool(false, pool, activity)?;
    Ok(disconnected)
}

pub(crate) fn remove_low_depth(
    graph: &mut UnitigGraph,
    min_depth: f64,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let decisions = indexed_map(pool, activity, graph.size(), |index| {
        let adapter = graph.make_vertex_adapter(index, 0);
        Ok(graph.average_depth(adapter) < min_depth)
    })?;
    let mut removed = 0_u32;
    for (index, delete) in decisions.into_iter().enumerate() {
        if delete {
            let adapter = graph.make_vertex_adapter(index, 0);
            removed += u32::from(graph.set_to_delete(adapter));
        }
    }
    graph.refresh_with_pool(false, pool, activity)?;
    Ok(removed)
}

pub(crate) fn remove_local_low_depth(
    graph: &mut UnitigGraph,
    min_depth: f64,
    max_len: u32,
    local_width: u32,
    local_ratio: f64,
    permanent: bool,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<(bool, u32), String> {
    let decisions = indexed_map(pool, activity, graph.size(), |index| {
        let adapter = graph.make_vertex_adapter(index, 0);
        if graph.is_standalone(adapter) || graph.length(adapter) > max_len {
            return Ok(None);
        }
        let indegree = graph.in_degree(adapter);
        let outdegree = graph.out_degree(adapter);
        if indegree + outdegree == 0 {
            return Ok(None);
        }
        if (indegree <= 1 && outdegree <= 1) || indegree == 0 || outdegree == 0 {
            Ok(Some((
                graph.average_depth(adapter),
                local_depth(graph, adapter, local_width)?,
            )))
        } else {
            Ok(None)
        }
    })?;
    let mut changed = false;
    let mut need_refresh = false;
    let mut removed = 0_u32;
    for (index, decision) in decisions.into_iter().enumerate() {
        let Some((depth, mean)) = decision else {
            continue;
        };
        if changed && depth > min_depth {
            continue;
        }
        let mut threshold = min_depth;
        if min_depth < mean * local_ratio {
            changed = true;
        } else {
            threshold = mean * local_ratio;
        }
        if depth < threshold {
            changed = true;
            need_refresh = true;
            let adapter = graph.make_vertex_adapter(index, 0);
            removed += u32::from(graph.set_to_delete(adapter));
        }
    }
    if need_refresh {
        graph.refresh_with_pool(!permanent, pool, activity)?;
    }
    Ok((changed, removed))
}

fn local_depth(
    graph: &UnitigGraph,
    adapter: VertexAdapter,
    local_width: u32,
) -> Result<f64, String> {
    let mut total_depth = 0.0;
    let mut edges = 0_u64;
    for strand in 0..2 {
        let adapter = if strand == 0 {
            adapter
        } else {
            adapter.reversed()
        };
        for next in graph.next_adapters(adapter)? {
            let next_length = graph.length(next);
            let length = next_length.min(local_width);
            edges += u64::from(length);
            if next_length <= local_width {
                total_depth += graph.total_depth(next) as f64;
            } else {
                total_depth += graph.average_depth(next) * f64::from(local_width);
            }
        }
    }
    Ok(if edges == 0 {
        0.0
    } else {
        total_depth / edges as f64
    })
}

pub(crate) fn iterate_local_low_depth(
    graph: &mut UnitigGraph,
    mut min_depth: f64,
    max_len: u32,
    local_width: u32,
    local_ratio: f64,
    permanent: bool,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let mut total_removed = 0_u32;
    while min_depth < f64::from(MAX_MULTIPLICITY) {
        let (changed, removed) = remove_local_low_depth(
            graph,
            min_depth,
            max_len,
            local_width,
            local_ratio,
            permanent,
            pool,
            activity,
        )?;
        if !changed {
            break;
        }
        total_removed += removed;
        min_depth *= 1.1;
    }
    Ok(total_removed)
}

pub(crate) fn pop_naive_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    bubble_writer: Option<&mut dyn ContigSink>,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let max_len = graph.k() + 2;
    pop_bubbles(
        graph,
        permanent,
        max_len,
        &|_, _, _| Ok(true),
        bubble_writer,
        pool,
        activity,
    )
}

pub(crate) fn pop_complex_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    merge_level: i32,
    similarity: f64,
    bubble_writer: Option<&mut dyn ContigSink>,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    if merge_level <= 0 || similarity <= 0.0 {
        return Ok(0);
    }
    let max_len = (merge_level as f64 * f64::from(graph.k()) / similarity).round() as u32;
    if max_len as f64 * (1.0 - similarity) < 1.0 {
        return Ok(0);
    }
    pop_bubbles(
        graph,
        permanent,
        max_len,
        &|graph, a, b| {
            let a_length = graph.length(a) + graph.k() - 1;
            let b_length = graph.length(b) + graph.k() - 1;
            if f64::from(b_length) * similarity > f64::from(a_length)
                || f64::from(a_length) * similarity > f64::from(b_length)
            {
                return Ok(false);
            }
            let a = graph.vertex_to_dna_string(a)?;
            let b = graph.vertex_to_dna_string(b)?;
            Ok(sequence_similarity(a.as_bytes(), b.as_bytes(), similarity) >= similarity)
        },
        bubble_writer,
        pool,
        activity,
    )
}

fn pop_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    max_len: u32,
    checker: &dyn Fn(&UnitigGraph, VertexAdapter, VertexAdapter) -> Result<bool, String>,
    mut bubble_writer: Option<&mut dyn ContigSink>,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<u32, String> {
    let mut removed = 0_u32;
    for index in 0..graph.size() {
        for strand in 0..2 {
            let adapter = graph.make_vertex_adapter(index, strand);
            if graph.is_standalone(adapter) {
                continue;
            }
            removed += search_and_pop_bubble(graph, adapter, max_len, checker, &mut bubble_writer)?;
        }
    }
    graph.refresh_with_pool(!permanent, pool, activity)?;
    Ok(removed)
}

fn search_and_pop_bubble(
    graph: &mut UnitigGraph,
    adapter: VertexAdapter,
    max_len: u32,
    checker: &dyn Fn(&UnitigGraph, VertexAdapter, VertexAdapter) -> Result<bool, String>,
    bubble_writer: &mut Option<&mut dyn ContigSink>,
) -> Result<u32, String> {
    let mut middle = graph.next_adapters(adapter)?;
    if middle.len() <= 1
        || middle
            .iter()
            .any(|&adapter| graph.length(adapter) > max_len)
    {
        return Ok(0);
    }
    let mut right = None;
    for &branch in &middle {
        if graph.in_degree(branch) != 1 {
            return Ok(0);
        }
        let possible_right = graph.next_adapters(branch)?;
        if possible_right.len() != 1 {
            return Ok(0);
        }
        if let Some(current_right) = right {
            if graph.b(current_right) != graph.b(possible_right[0]) {
                return Ok(0);
            }
        } else {
            let current_right = possible_right[0];
            if graph.canonical_id(current_right) < graph.canonical_id(adapter)
                || graph.in_degree(current_right) != middle.len()
            {
                return Ok(0);
            }
            right = Some(current_right);
        }
    }
    middle.sort_by(|&a, &b| {
        graph
            .average_depth(b)
            .partial_cmp(&graph.average_depth(a))
            .unwrap_or(Ordering::Equal)
            .then_with(|| graph.canonical_id(a).cmp(&graph.canonical_id(b)))
    });
    for &branch in middle.iter().skip(1) {
        if !checker(graph, middle[0], branch)? {
            return Ok(0);
        }
    }

    let mut removed = 0_u32;
    let mut careful_merged = false;
    for &branch in middle.iter().skip(1) {
        removed += u32::from(graph.set_to_delete(branch));
        if graph.average_depth(branch) >= graph.average_depth(middle[0]) * 0.2
            && bubble_writer.is_some()
        {
            let sequence = graph.vertex_to_dna_string(branch)?;
            bubble_writer.as_deref_mut().unwrap().write_contig(
                &sequence,
                graph.k(),
                0,
                0,
                graph.average_depth(branch),
            )?;
            careful_merged = true;
        }
    }
    if careful_merged {
        for adapter in [adapter, right.unwrap()] {
            let sequence = graph.vertex_to_dna_string(adapter)?;
            bubble_writer.as_deref_mut().unwrap().write_contig(
                &sequence,
                graph.k(),
                0,
                0,
                graph.average_depth(adapter),
            )?;
        }
    }
    Ok(removed)
}

fn sequence_similarity(a: &[u8], b: &[u8], min_similarity: f64) -> f64 {
    let n = a.len() as isize;
    let m = b.len() as isize;
    let max_indel = ((a.len().max(b.len()) as f64) * (1.0 - min_similarity)) as isize;
    if (n - m).abs() > max_indel || max_indel < 1 {
        return 0.0;
    }
    let width = (max_indel * 2 + 1) as usize;
    let mut dp = vec![vec![0_isize; width], vec![0_isize; width]];
    let index = |j: isize, i: isize| (j - i + max_indel) as usize;
    for j in 0..=max_indel {
        dp[0][index(j, 0)] = j;
    }
    for i in 1..=n {
        let current = (i & 1) as usize;
        let previous = (current ^ 1) as usize;
        dp[current].fill(0x3f3f_3f3f);
        if i - max_indel <= 0 {
            dp[current][index(0, i)] = i;
        }
        let end = m.min(i + max_indel);
        for j in (i - max_indel).max(1)..=end {
            let at = index(j, i);
            dp[current][at] = dp[current][at].min(
                dp[previous][index(j - 1, i - 1)]
                    + isize::from(a[i as usize - 1] != b[j as usize - 1]),
            );
            if j > i - max_indel {
                dp[current][at] = dp[current][at].min(dp[current][index(j - 1, i)] + 1);
            }
            if j < i + max_indel {
                dp[current][at] = dp[current][at].min(dp[previous][index(j, i - 1)] + 1);
            }
        }
    }
    1.0 - dp[(n & 1) as usize][index(m, n)] as f64 / a.len().max(b.len()) as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_lib::SequenceLibCollection;
    use crate::read_to_sdbg::{Read2SdbgOptions, run as run_read2sdbg};
    use crate::sequence::parse_fastx;
    use std::fs;

    struct TestDir(PathBuf);

    impl Drop for TestDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    fn build_graph(temp: &PathBuf, reads: &[Vec<u8>], k: usize) -> PathBuf {
        let library = temp.join("library");
        let fasta = temp.join("reads.fa");
        let config = temp.join("reads.lib");
        let mut input = Vec::new();
        for (index, read) in reads.iter().enumerate() {
            input.extend_from_slice(format!(">read{index}\n").as_bytes());
            input.extend_from_slice(read);
            input.push(b'\n');
        }
        fs::write(&fasta, input).unwrap();
        fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
        SequenceLibCollection::build(&config, &library).unwrap();
        let prefix = temp.join("graph");
        run_read2sdbg(&Read2SdbgOptions {
            k,
            solid_threshold: 1,
            host_mem: 1_000_000_000.0,
            n_threads: 1,
            read_lib_file: library,
            output_prefix: prefix.clone(),
            mem_flag: 1,
            need_mercy: false,
        })
        .unwrap();
        prefix
    }

    fn options(sdbg_name: PathBuf, output_prefix: PathBuf, level: i32) -> AssembleOptions {
        AssembleOptions {
            sdbg_name,
            output_prefix,
            num_cpu_threads: 4,
            max_tip_len: -2,
            min_depth: 2.0,
            min_standalone: 0,
            bubble_level: 2,
            disconnect_ratio: 0.1,
            cleaning_rounds: 1,
            careful_bubble: true,
            prune_level: level,
            ..Default::default()
        }
    }

    fn decoded(path: PathBuf) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
        let mut records = parse_fastx(&fs::read(path).unwrap())
            .unwrap()
            .into_iter()
            .map(|record| (record.name, record.comment, record.sequence))
            .collect::<Vec<_>>();
        records.sort();
        records
    }

    fn assert_same_outputs(serial: &PathBuf, parallel: &PathBuf) {
        for suffix in [".contigs.fa", ".addi.fa", ".final.contigs.fa"] {
            let a = suffixed_path(serial, suffix);
            let b = suffixed_path(parallel, suffix);
            assert_eq!(
                a.exists(),
                b.exists(),
                "output presence differs for {suffix}"
            );
            if a.exists() {
                assert_eq!(fs::read(&a).unwrap(), fs::read(&b).unwrap(), "{suffix}");
            }
        }
        assert_eq!(
            decoded(suffixed_path(serial, ".bubble_seq.fa")),
            decoded(suffixed_path(parallel, ".bubble_seq.fa"))
        );
    }

    #[test]
    fn many_vertex_pruning_matches_serial_and_uses_workers() {
        let temp =
            std::env::temp_dir().join(format!("megahit-prune-parallel-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let mut state = 0x4d59_5df4_d0f3_3173_u64;
        let reads = (0..1100)
            .map(|_| {
                (0..24)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        b"ACGT"[(state >> 62) as usize]
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let graph = build_graph(&temp, &reads, 9);
        for level in 0..=3 {
            let serial = temp.join(format!("serial-{level}"));
            let parallel = temp.join(format!("parallel-{level}"));
            assert_eq!(
                run_impl(&options(graph.clone(), serial.clone(), level), false).unwrap(),
                1
            );
            let workers = run_impl(&options(graph.clone(), parallel.clone(), level), true).unwrap();
            assert!(workers > 1, "prune level {level} used only one worker");
            assert_same_outputs(&serial, &parallel);
        }
    }

    #[test]
    fn parallel_pruning_k255_matches_serial() {
        let temp = std::env::temp_dir().join(format!("megahit-prune-k255-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let source = parse_fastx(
            &fs::read(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/loop.fa")).unwrap(),
        )
        .unwrap()[0]
            .sequence[..300]
            .to_vec();
        let graph = build_graph(&temp, &[source], 255);
        for level in 0..=3 {
            let serial = temp.join(format!("serial-{level}"));
            let parallel = temp.join(format!("parallel-{level}"));
            assert_eq!(
                run_impl(&options(graph.clone(), serial.clone(), level), false).unwrap(),
                1
            );
            let workers = run_impl(&options(graph.clone(), parallel.clone(), level), true).unwrap();
            assert!(
                workers > 1,
                "k=255 prune level {level} used only one worker"
            );
            assert_same_outputs(&serial, &parallel);
        }
    }
}
