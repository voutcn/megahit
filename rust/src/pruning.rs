use crate::contig_output::{ContigFile, ContigSink, output_contigs};
use crate::sdbg::{MAX_MULTIPLICITY, Sdbg};
use crate::seq_to_sdbg::suffixed_path;
use crate::unitig_graph::{UnitigGraph, VertexAdapter};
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
    if options.sdbg_name.as_os_str().is_empty() {
        return Err("no succinct de Bruijn graph name!".to_string());
    }
    if options.num_cpu_threads == 0 {
        std::thread::available_parallelism().map_err(|error| error.to_string())?;
    }
    let mut sdbg = Sdbg::load_from_file(&options.sdbg_name)?;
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
    if max_tip_len > 0 {
        remove_sdbg_tips(&mut sdbg, max_tip_len);
    }
    let mut graph = UnitigGraph::new(sdbg)?;
    let bubble_path = suffixed_path(&options.output_prefix, ".bubble_seq.fa");
    let mut bubble_file = ContigFile::new(bubble_path)?;

    for round in 1..=options.cleaning_rounds {
        let mut changed = false;
        if round > 1 {
            changed |= remove_tips(&mut graph, max_tip_len as u32)? > 0;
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
            )?;
            changed |= removed > 0;
        }
        changed |= disconnect_weak_links(&mut graph, options.disconnect_ratio)? > 0;
        if options.prune_level >= 3 {
            remove_low_depth(&mut graph, min_depth)?;
            pop_naive_bubbles(
                &mut graph,
                true,
                if options.careful_bubble {
                    Some(&mut bubble_file)
                } else {
                    None
                },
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
        )?;
        if options.bubble_level >= 2 && options.merge_len > 0 {
            pop_complex_bubbles(
                &mut graph,
                false,
                options.merge_len,
                options.merge_similar,
                None,
            )?;
        }
        if options.is_final_round {
            write_regular_output(
                &graph,
                &mut contig_file,
                &mut standalone_file,
                options.output_standalone,
                options.min_standalone,
            )?;
        } else {
            output_contigs(&graph, additional_file.as_mut().unwrap(), None, true, 0)?;
        }
    }

    contig_file.finish()?;
    standalone_file.finish()?;
    bubble_file.finish()?;
    if let Some(file) = additional_file {
        file.finish()?;
    }
    Ok(())
}

fn write_regular_output(
    graph: &UnitigGraph,
    contig_file: &mut ContigFile,
    standalone_file: &mut ContigFile,
    output_standalone: bool,
    min_standalone: u32,
) -> Result<(), String> {
    if output_standalone {
        output_contigs(
            graph,
            contig_file,
            Some(standalone_file),
            false,
            min_standalone,
        )?;
    } else {
        output_contigs(graph, contig_file, None, false, min_standalone)?;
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

pub fn remove_sdbg_tips(graph: &mut Sdbg, max_tip_len: i32) -> u64 {
    if max_tip_len <= 0 {
        return 0;
    }
    let mut ignored = vec![false; graph.size() as usize];
    for edge in 0..graph.size() {
        let indegree_zero = graph.incoming_edges(edge).1.is_empty();
        let outdegree_zero = graph.outgoing_edges(edge).1.is_empty();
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
        if ignored[edge as usize] || !graph.outgoing_edges(edge).1.is_empty() {
            continue;
        }
        let mut previous = None;
        let mut current = edge;
        let mut is_tip = false;
        let mut path = vec![edge];
        for _ in 1..length {
            let incoming = graph.incoming_edges(current).1;
            previous = if incoming.len() == 1 {
                Some(incoming[0])
            } else {
                None
            };
            if incoming.len() != 1 {
                is_tip = incoming.is_empty();
                break;
            }
            let previous_edge = previous.unwrap();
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
        if ignored[edge as usize] || !graph.incoming_edges(edge).1.is_empty() {
            continue;
        }
        let mut next = None;
        let mut current = edge;
        let mut is_tip = false;
        let mut path = vec![edge];
        for _ in 1..length {
            let outgoing = graph.outgoing_edges(current).1;
            next = if outgoing.len() == 1 {
                Some(outgoing[0])
            } else {
                None
            };
            if outgoing.len() != 1 {
                is_tip = outgoing.is_empty();
                break;
            }
            let next_edge = next.unwrap();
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

pub fn remove_tips(graph: &mut UnitigGraph, max_tip_len: u32) -> Result<u32, String> {
    let mut removed = 0_u32;
    let mut threshold = 2_u32;
    while threshold < max_tip_len {
        removed += remove_tips_at_threshold(graph, threshold)?;
        graph.refresh(false)?;
        threshold = threshold.saturating_mul(2).min(max_tip_len);
    }
    Ok(removed)
}

fn remove_tips_at_threshold(graph: &mut UnitigGraph, threshold: u32) -> Result<u32, String> {
    let mut removed = 0_u32;
    for index in 0..graph.size() {
        let adapter = graph.make_vertex_adapter(index, 0);
        if graph.length(adapter) >= threshold {
            continue;
        }
        if graph.is_standalone(adapter) {
            removed += u32::from(graph.set_to_delete(adapter));
            continue;
        }
        let next = graph.next_adapters(adapter)?;
        let previous = graph.previous_adapters(adapter)?;
        if next.is_empty() && previous.is_empty() {
            removed += u32::from(graph.set_to_delete(adapter));
        } else if next.len() == 1 && previous.is_empty() {
            if graph.average_depth(next[0]) > 8.0 * graph.average_depth(adapter) {
                removed += u32::from(graph.set_to_delete(adapter));
            }
        } else if next.is_empty()
            && previous.len() == 1
            && graph.average_depth(previous[0]) > 8.0 * graph.average_depth(adapter)
        {
            removed += u32::from(graph.set_to_delete(adapter));
        }
    }
    Ok(removed)
}

pub fn disconnect_weak_links(graph: &mut UnitigGraph, local_ratio: f64) -> Result<u32, String> {
    let mut disconnected = 0_u32;
    for index in 0..graph.size() {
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
                    disconnected += u32::from(graph.set_to_disconnect(adapter));
                }
            }
        }
    }
    graph.refresh(false)?;
    Ok(disconnected)
}

pub fn remove_low_depth(graph: &mut UnitigGraph, min_depth: f64) -> Result<u32, String> {
    let mut removed = 0_u32;
    for index in 0..graph.size() {
        let adapter = graph.make_vertex_adapter(index, 0);
        if graph.average_depth(adapter) < min_depth {
            removed += u32::from(graph.set_to_delete(adapter));
        }
    }
    graph.refresh(false)?;
    Ok(removed)
}

pub fn remove_local_low_depth(
    graph: &mut UnitigGraph,
    min_depth: f64,
    max_len: u32,
    local_width: u32,
    local_ratio: f64,
    permanent: bool,
) -> Result<(bool, u32), String> {
    let mut changed = false;
    let mut need_refresh = false;
    let mut removed = 0_u32;
    for index in 0..graph.size() {
        let adapter = graph.make_vertex_adapter(index, 0);
        if graph.is_standalone(adapter) || graph.length(adapter) > max_len {
            continue;
        }
        let indegree = graph.in_degree(adapter);
        let outdegree = graph.out_degree(adapter);
        if indegree + outdegree == 0 {
            continue;
        }
        if (indegree <= 1 && outdegree <= 1) || indegree == 0 || outdegree == 0 {
            let depth = graph.average_depth(adapter);
            if changed && depth > min_depth {
                continue;
            }
            let mean = local_depth(graph, adapter, local_width)?;
            let mut threshold = min_depth;
            if min_depth < mean * local_ratio {
                changed = true;
            } else {
                threshold = mean * local_ratio;
            }
            if depth < threshold {
                changed = true;
                need_refresh = true;
                removed += u32::from(graph.set_to_delete(adapter));
            }
        }
    }
    if need_refresh {
        graph.refresh(!permanent)?;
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

pub fn iterate_local_low_depth(
    graph: &mut UnitigGraph,
    mut min_depth: f64,
    max_len: u32,
    local_width: u32,
    local_ratio: f64,
    permanent: bool,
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
        )?;
        if !changed {
            break;
        }
        total_removed += removed;
        min_depth *= 1.1;
    }
    Ok(total_removed)
}

pub fn pop_naive_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    bubble_writer: Option<&mut dyn ContigSink>,
) -> Result<u32, String> {
    let max_len = graph.k() + 2;
    pop_bubbles(
        graph,
        permanent,
        max_len,
        &|_, _, _| Ok(true),
        bubble_writer,
    )
}

pub fn pop_complex_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    merge_level: i32,
    similarity: f64,
    bubble_writer: Option<&mut dyn ContigSink>,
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
    )
}

fn pop_bubbles(
    graph: &mut UnitigGraph,
    permanent: bool,
    max_len: u32,
    checker: &dyn Fn(&UnitigGraph, VertexAdapter, VertexAdapter) -> Result<bool, String>,
    mut bubble_writer: Option<&mut dyn ContigSink>,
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
    graph.refresh(!permanent)?;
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
