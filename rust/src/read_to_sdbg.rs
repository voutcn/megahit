use crate::MAX_K;
use crate::read_lib::SequenceLibCollection;
use crate::sdbg::MAX_MULTIPLICITY;
use crate::seq_to_sdbg::{
    BwtRow, NUM_BUCKETS, RowMultiplicity, SdbgBuildStats, SdbgWriter, bounded_bucket_batches,
    bucket_for, compact_base, reverse_complement, suffixed_path,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const SENTINEL: u8 = 4;

#[derive(Clone, Debug)]
pub struct Read2SdbgOptions {
    pub k: usize,
    pub solid_threshold: u32,
    pub host_mem: f64,
    pub n_threads: usize,
    pub read_lib_file: PathBuf,
    pub output_prefix: PathBuf,
    pub mem_flag: i32,
    pub need_mercy: bool,
}

impl Default for Read2SdbgOptions {
    fn default() -> Self {
        Self {
            k: 21,
            solid_threshold: 2,
            host_mem: 0.0,
            n_threads: 0,
            read_lib_file: PathBuf::new(),
            output_prefix: PathBuf::from("out"),
            mem_flag: 1,
            need_mercy: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Read2SdbgStats {
    pub solid_edges: usize,
    pub mercy_edges: usize,
    pub sdbg: SdbgBuildStats,
    pub memory_passes: usize,
}

#[derive(Clone, Debug)]
struct ReadRow {
    head: u8,
    tail: u8,
    previous: u8,
    next: u8,
    read_id: usize,
    offset: usize,
    strand: u8,
}

pub fn run(options: &Read2SdbgOptions) -> Result<Read2SdbgStats, String> {
    validate(options)?;
    let collection = SequenceLibCollection::read(&options.read_lib_file)?;
    let mut reads = Vec::with_capacity(collection.package.seq_count());
    let mut full_offsets = Vec::with_capacity(collection.package.seq_count());
    let mut total_bases = 0;
    for read_id in 0..collection.package.seq_count() {
        let length = collection.package.sequence_length(read_id);
        let words = collection.package.fetch_sequence(read_id);
        let mut read = (0..length)
            .map(|index| compact_base(&words, index))
            .collect::<Vec<_>>();
        read.reverse();
        full_offsets.push(total_bases);
        total_bases += length;
        reads.push(read);
    }
    let num_mercy_files = mercy_file_count(reads.len());
    let mut is_solid = vec![false; total_bases];
    let mut solid_edges = 0;
    let mut stage1_passes = 1;
    if options.solid_threshold > 1 {
        (solid_edges, stage1_passes) = collect_solid_edges(
            options,
            &reads,
            &full_offsets,
            num_mercy_files,
            &mut is_solid,
        )?;
    } else {
        create_mercy_files(&options.output_prefix, num_mercy_files)?;
    }
    let mercy_edges = if options.need_mercy && options.solid_threshold > 1 {
        add_mercy_edges(
            options,
            &reads,
            &full_offsets,
            num_mercy_files,
            &mut is_solid,
        )?
    } else {
        0
    };

    let mut bucket_sizes = [0_usize; NUM_BUCKETS];
    for_each_read_bwt_row(options, &reads, &full_offsets, &is_solid, |s, _| {
        bucket_sizes[bucket_for(&s)] += 1
    });
    let batches = bounded_bucket_batches(
        &bucket_sizes,
        options.host_mem,
        options.mem_flag,
        options.n_threads,
        size_of::<BwtRow>() + options.k + 64,
        total_bases + total_bases / 8 + full_offsets.len() * size_of::<usize>(),
    );
    let mut writer = SdbgWriter::new(&options.output_prefix, options.k, options.n_threads)?;
    for batch in batches {
        let mut groups = BTreeMap::<Vec<u8>, Vec<BwtRow>>::new();
        for_each_read_bwt_row(options, &reads, &full_offsets, &is_solid, |s, row| {
            if batch.contains(&bucket_for(&s)) {
                groups.entry(s).or_default().push(row);
            }
        });
        writer.write_groups(groups, RowMultiplicity::GroupSize)?;
    }
    let sdbg = writer.finish()?;
    let memory_passes = stage1_passes + sdbg.memory_passes;
    Ok(Read2SdbgStats {
        solid_edges,
        mercy_edges,
        sdbg,
        memory_passes,
    })
}

fn for_each_read_bwt_row(
    options: &Read2SdbgOptions,
    reads: &[Vec<u8>],
    full_offsets: &[usize],
    is_solid: &[bool],
    mut callback: impl FnMut(Vec<u8>, BwtRow),
) {
    for (read_id, read) in reads.iter().enumerate() {
        if read.len() < options.k + 1 {
            continue;
        }
        let full_offset = full_offsets[read_id];
        for offset in 0..=read.len() - options.k - 1 {
            let for_sure_solid = options.solid_threshold == 1;
            if !for_sure_solid && !is_solid[full_offset + offset] {
                continue;
            }
            let solid = |position: usize| for_sure_solid || is_solid[full_offset + position];
            let left = offset == 0 || !solid(offset - 1);
            let right = offset + options.k == read.len() - 1 || !solid(offset + 1);
            let edge = &read[offset..offset + options.k + 1];
            let reverse = reverse_complement(edge);
            add_read_rows(edge, false, left, right, &mut callback);
            if edge != reverse {
                add_read_rows(&reverse, true, left, right, &mut callback);
            }
        }
    }
}

fn validate(options: &Read2SdbgOptions) -> Result<(), String> {
    if options.read_lib_file.as_os_str().is_empty() {
        return Err("No input file!".to_string());
    }
    if options.host_mem == 0.0 {
        return Err("Please specify the host memory!".to_string());
    }
    if options.k == 0 || options.k > MAX_K {
        return Err(format!("kmer size must be in 1..={MAX_K}"));
    }
    if options.solid_threshold == 0 {
        return Err("minimum k-mer frequency must be positive".to_string());
    }
    if options.n_threads == 0 {
        return Err("thread count must be positive".to_string());
    }
    Ok(())
}

fn mercy_file_count(read_count: usize) -> usize {
    let mut files = 1;
    while files * 10_485_760 < read_count && files < 64 {
        files <<= 1;
    }
    files
}

fn create_mercy_files(prefix: &Path, count: usize) -> Result<(), String> {
    for file_id in 0..count {
        File::create(suffixed_path(prefix, &format!(".mercy_cand.{file_id}")))
            .map_err(|error| error.to_string())?;
    }
    Ok(())
}

fn collect_solid_edges(
    options: &Read2SdbgOptions,
    reads: &[Vec<u8>],
    full_offsets: &[usize],
    num_mercy_files: usize,
    is_solid: &mut [bool],
) -> Result<(usize, usize), String> {
    let mut bucket_sizes = [0_usize; NUM_BUCKETS];
    for_each_stage1_row(options, reads, |s, _| {
        bucket_sizes[bucket_for(&s)] += 1;
    });
    let memory_for_data = reads.iter().map(Vec::len).sum::<usize>()
        + is_solid.len() / 8
        + full_offsets.len() * size_of::<usize>();
    let batches = bounded_bucket_batches(
        &bucket_sizes,
        options.host_mem,
        options.mem_flag,
        options.n_threads,
        size_of::<ReadRow>() + options.k + 64,
        memory_for_data,
    );
    let memory_passes = batches.len();
    let mut mercy_files = Vec::with_capacity(num_mercy_files);
    for file_id in 0..num_mercy_files {
        let file = File::create(suffixed_path(
            &options.output_prefix,
            &format!(".mercy_cand.{file_id}"),
        ))
        .map_err(|error| error.to_string())?;
        mercy_files.push(BufWriter::new(file));
    }
    let mut multiplicity_counts = vec![0_u64; MAX_MULTIPLICITY as usize + 1];
    let mut solid_edges = 0;

    for batch in batches {
        let selected = batch.iter().copied().collect::<BTreeSet<_>>();
        let rank = batch
            .iter()
            .enumerate()
            .map(|(index, bucket)| (*bucket, index))
            .collect::<BTreeMap<_, _>>();
        let mut groups = BTreeMap::<Vec<u8>, Vec<ReadRow>>::new();
        for_each_stage1_row(options, reads, |s, row| {
            if selected.contains(&bucket_for(&s)) {
                groups.entry(s).or_default().push(row);
            }
        });
        let mut ranked = groups.into_iter().collect::<Vec<_>>();
        ranked.sort_unstable_by(|a, b| {
            rank[&bucket_for(&a.0)]
                .cmp(&rank[&bucket_for(&b.0)])
                .then(a.0.cmp(&b.0))
        });
        for (_, mut rows) in ranked {
            rows.sort_by_key(|row| (row.head, row.tail));
            let mut count_previous_head = [[0_u64; 5]; 5];
            let mut count_tail_next = [[0_u64; 5]; 5];
            let mut count_head_tail = [[0_u64; 5]; 5];
            let first_previous = rows[0].previous;
            let first_next = rows[0].next;
            for row in &rows {
                count_previous_head[first_previous as usize][row.head as usize] += 1;
                count_tail_next[row.tail as usize][first_next as usize] += 1;
                count_head_tail[row.head as usize][row.tail as usize] += 1;
            }
            let mut has_in = 0_u8;
            let mut has_out = 0_u8;
            let mut left_has_out = 0_u8;
            let mut right_has_in = 0_u8;
            for base in 0..4 {
                for other in 0..4 {
                    has_in |= u8::from(
                        count_previous_head[other][base] >= options.solid_threshold as u64,
                    ) << base;
                    has_out |=
                        u8::from(count_tail_next[base][other] >= options.solid_threshold as u64)
                            << base;
                    if count_head_tail[base][other] >= options.solid_threshold as u64 {
                        left_has_out |= 1 << base;
                        right_has_in |= 1 << other;
                    }
                }
            }

            let mut start = 0;
            while start < rows.len() {
                let head = rows[start].head;
                let tail = rows[start].tail;
                let mut end = start + 1;
                while end < rows.len() && rows[end].head == head && rows[end].tail == tail {
                    end += 1;
                }
                let count = end - start;
                if head != SENTINEL && tail != SENTINEL {
                    let clipped = count.min(MAX_MULTIPLICITY as usize);
                    multiplicity_counts[clipped] += 1;
                }
                let is_solid_edge = head != SENTINEL
                    && tail != SENTINEL
                    && count >= options.solid_threshold as usize;
                if is_solid_edge {
                    solid_edges += 1;
                }
                for row in &rows[start..end] {
                    let full_offset = full_offsets[row.read_id];
                    let left_offset = full_offset as i64 + row.offset as i64
                        - if row.strand == 0 { 1 } else { 0 };
                    let right_offset = full_offset as i64 + row.offset as i64
                        - if row.strand == 0 { 0 } else { 1 };
                    if is_solid_edge {
                        is_solid[full_offset + row.offset - 1] = true;
                        if has_in & (1 << head) == 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                left_offset,
                                1 + row.strand,
                            )?;
                        }
                        if has_out & (1 << tail) == 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                right_offset,
                                2 - row.strand,
                            )?;
                        }
                        continue;
                    }

                    if head != SENTINEL {
                        if left_has_out & (1 << head) != 0 {
                            let kind = if has_in & (1 << head) != 0 {
                                0
                            } else {
                                1 + row.strand
                            };
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                left_offset,
                                kind,
                            )?;
                        } else if has_in & (1 << head) != 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                left_offset,
                                2 - row.strand,
                            )?;
                        }
                    }
                    if tail != SENTINEL {
                        if right_has_in & (1 << tail) != 0 {
                            let kind = if has_out & (1 << tail) != 0 {
                                0
                            } else {
                                2 - row.strand
                            };
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                right_offset,
                                kind,
                            )?;
                        } else if has_out & (1 << tail) != 0 {
                            write_mercy_candidate(
                                &mut mercy_files[row.read_id & (num_mercy_files - 1)],
                                right_offset,
                                1 + row.strand,
                            )?;
                        }
                    }
                }
                start = end;
            }
        }
    }
    for file in &mut mercy_files {
        file.flush().map_err(|error| error.to_string())?;
    }
    let counting = File::create(suffixed_path(&options.output_prefix, ".counting"))
        .map_err(|error| error.to_string())?;
    let mut counting = BufWriter::new(counting);
    for multiplicity in 1..=MAX_MULTIPLICITY as usize {
        writeln!(
            counting,
            "{multiplicity} {}",
            multiplicity_counts[multiplicity]
        )
        .map_err(|error| error.to_string())?;
    }
    counting.flush().map_err(|error| error.to_string())?;
    Ok((solid_edges, memory_passes))
}

fn for_each_stage1_row(
    options: &Read2SdbgOptions,
    reads: &[Vec<u8>],
    mut callback: impl FnMut(Vec<u8>, ReadRow),
) {
    for (read_id, read) in reads.iter().enumerate() {
        if read.len() < options.k + 1 {
            continue;
        }
        let last = read.len() - options.k + 1;
        for offset in 0..=last {
            let forward = &read[offset..offset + options.k - 1];
            let reverse = reverse_complement(forward);
            if offset == 0 || offset == last {
                callback(
                    forward.to_vec(),
                    make_read_row(read, read_id, offset, 0, options.k),
                );
                callback(reverse, make_read_row(read, read_id, offset, 1, options.k));
                continue;
            }
            match forward.cmp(&reverse.as_slice()) {
                std::cmp::Ordering::Less => callback(
                    forward.to_vec(),
                    make_read_row(read, read_id, offset, 0, options.k),
                ),
                std::cmp::Ordering::Greater => {
                    callback(reverse, make_read_row(read, read_id, offset, 1, options.k))
                }
                std::cmp::Ordering::Equal => {
                    let previous = read[offset - 1];
                    let next = read[offset + options.k - 1];
                    let strand = u8::from(previous > 3 - next);
                    let key = if strand == 0 {
                        forward.to_vec()
                    } else {
                        reverse
                    };
                    callback(key, make_read_row(read, read_id, offset, strand, options.k));
                }
            }
        }
    }
}

fn make_read_row(read: &[u8], read_id: usize, offset: usize, strand: u8, k: usize) -> ReadRow {
    let head = if offset > 0 {
        read[offset - 1]
    } else {
        SENTINEL
    };
    let previous = if offset > 1 {
        read[offset - 2]
    } else {
        SENTINEL
    };
    let tail = if offset + k - 1 < read.len() {
        read[offset + k - 1]
    } else {
        SENTINEL
    };
    let next = if offset + k < read.len() {
        read[offset + k]
    } else {
        SENTINEL
    };
    if strand == 0 {
        ReadRow {
            head,
            tail,
            previous,
            next,
            read_id,
            offset,
            strand,
        }
    } else {
        ReadRow {
            head: complement(tail),
            tail: complement(head),
            previous: complement(next),
            next: complement(previous),
            read_id,
            offset,
            strand,
        }
    }
}

fn complement(base: u8) -> u8 {
    if base == SENTINEL { SENTINEL } else { 3 - base }
}

fn write_mercy_candidate(output: &mut dyn Write, full_offset: i64, kind: u8) -> Result<(), String> {
    let packed = ((full_offset as u64) << 2) | kind as u64;
    output
        .write_all(&packed.to_le_bytes())
        .map_err(|error| error.to_string())
}

fn add_mercy_edges(
    options: &Read2SdbgOptions,
    reads: &[Vec<u8>],
    full_offsets: &[usize],
    num_mercy_files: usize,
    is_solid: &mut [bool],
) -> Result<usize, String> {
    let mut num_mercy = 0;
    for file_id in 0..num_mercy_files {
        let path = suffixed_path(&options.output_prefix, &format!(".mercy_cand.{file_id}"));
        let mut file = File::open(path).map_err(|error| error.to_string())?;
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)
            .map_err(|error| error.to_string())?;
        if bytes.len() % 8 != 0 {
            return Err("truncated mercy candidate record".to_string());
        }
        let mut candidates = bytes
            .chunks_exact(8)
            .map(|record| u64::from_le_bytes(record.try_into().unwrap()))
            .collect::<Vec<_>>();
        candidates.sort_unstable();
        let mut index = 0;
        while index < candidates.len() {
            let absolute = (candidates[index] >> 2) as usize;
            let read_id = full_offsets.partition_point(|offset| *offset <= absolute) - 1;
            let read = &reads[read_id];
            let mut end = index + 1;
            while end < candidates.len()
                && full_offsets.partition_point(|offset| *offset <= (candidates[end] >> 2) as usize)
                    - 1
                    == read_id
            {
                end += 1;
            }
            let mut no_in = vec![false; read.len()];
            let mut no_out = vec![false; read.len()];
            let mut has_solid_kmer = vec![false; read.len()];
            let mut first_zero_out = read.len() + 1;
            let mut last_zero_in = None;
            for &candidate in &candidates[index..end] {
                let offset = (candidate >> 2) as usize - full_offsets[read_id];
                match candidate & 3 {
                    2 => {
                        no_out[offset] = true;
                        first_zero_out = first_zero_out.min(offset);
                    }
                    1 => {
                        no_in[offset] = true;
                        last_zero_in =
                            Some(last_zero_in.map_or(offset, |value: usize| value.max(offset)));
                    }
                    _ => {}
                }
                has_solid_kmer[offset] = true;
            }
            index = end;
            if last_zero_in.is_none_or(|value| value < first_zero_out) {
                continue;
            }
            for position in 0..read.len().saturating_sub(options.k) {
                if is_solid[full_offsets[read_id] + position] {
                    has_solid_kmer[position] = true;
                    has_solid_kmer[position + 1] = true;
                }
            }
            let mut last_no_out = None;
            for position in 0..=read.len() - options.k {
                if no_in[position] {
                    if let Some(start) = last_no_out {
                        for value in start..position {
                            is_solid[full_offsets[read_id] + value] = true;
                        }
                        num_mercy += position - start;
                    }
                }
                if has_solid_kmer[position] {
                    last_no_out = None;
                }
                if no_out[position] {
                    last_no_out = Some(position);
                }
            }
        }
    }
    Ok(num_mercy)
}

fn add_read_rows(
    edge: &[u8],
    reverse_strand: bool,
    left: bool,
    right: bool,
    callback: &mut impl FnMut(Vec<u8>, BwtRow),
) {
    let k = edge.len() - 1;
    callback(
        edge[1..k].to_vec(),
        BwtRow {
            a: edge[k],
            b: edge[0],
            multiplicity: 0,
        },
    );
    let dollar = || {
        (
            edge[..k - 1].to_vec(),
            BwtRow {
                a: edge[k - 1],
                b: SENTINEL,
                multiplicity: 0,
            },
        )
    };
    let tip = || {
        (
            edge[2..=k].to_vec(),
            BwtRow {
                a: SENTINEL,
                b: edge[1],
                multiplicity: 0,
            },
        )
    };
    if left {
        let (s, row) = if reverse_strand { tip() } else { dollar() };
        callback(s, row);
    }
    if right {
        let (s, row) = if reverse_strand { dollar() } else { tip() };
        callback(s, row);
    }
}
