use crate::sdbg::MAX_MULTIPLICITY;
use crate::seq_to_sdbg::{ParallelActivity, indexed_map};
use crate::unitig_graph::UnitigGraph;
use rayon::ThreadPool;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub const OUTPUT_BLOCK_SIZE: usize = 1024;
pub const STANDALONE_FLAG: u8 = 0x1;
pub const LOOP_FLAG: u8 = 0x2;

pub trait ContigSink {
    fn write_contig(
        &mut self,
        sequence: &str,
        k: u32,
        id: usize,
        flag: u8,
        multiplicity: f64,
    ) -> Result<(), String>;
}

impl ContigSink for Vec<u8> {
    fn write_contig(
        &mut self,
        sequence: &str,
        k: u32,
        id: usize,
        flag: u8,
        multiplicity: f64,
    ) -> Result<(), String> {
        write_record(self, sequence, k, id, flag, multiplicity)
    }
}

pub struct ContigFile {
    path: PathBuf,
    writer: BufWriter<File>,
    records: usize,
}

impl ContigFile {
    pub fn new(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref().to_path_buf();
        let file = File::create(&path)
            .map_err(|error| format!("failed to create {}: {error}", path.display()))?;
        Ok(Self {
            path,
            writer: BufWriter::new(file),
            records: 0,
        })
    }

    pub fn finish(self) -> Result<(), String> {
        let mut writer = self.writer;
        writer.flush().map_err(|error| error.to_string())?;
        let info_path = suffixed(&self.path, ".info");
        std::fs::write(
            info_path,
            format!("{} {}\n", self.records, self.records * 28),
        )
        .map_err(|error| error.to_string())
    }
}

impl ContigSink for ContigFile {
    fn write_contig(
        &mut self,
        sequence: &str,
        k: u32,
        id: usize,
        flag: u8,
        multiplicity: f64,
    ) -> Result<(), String> {
        write_record(&mut self.writer, sequence, k, id, flag, multiplicity)?;
        self.records += 1;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct OutputStats {
    pub blocks: usize,
    pub max_block_vertices: usize,
    pub contig_records: usize,
    pub standalone_records: usize,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
enum Destination {
    #[default]
    None,
    Contig,
    Standalone,
}

#[derive(Debug, Default)]
struct Record {
    sequence: String,
    destination: Destination,
    flag: u8,
    multiplicity: f64,
}

pub fn output_contigs(
    graph: &UnitigGraph,
    contig_writer: &mut dyn ContigSink,
    final_contig_writer: Option<&mut dyn ContigSink>,
    change_only: bool,
    min_standalone: u32,
) -> Result<OutputStats, String> {
    let threads = std::thread::available_parallelism()
        .map_err(|error| error.to_string())?
        .get();
    let pool = if threads == 1 {
        None
    } else {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(|error| error.to_string())?,
        )
    };
    let activity = ParallelActivity::default();
    output_contigs_with_pool(
        graph,
        contig_writer,
        final_contig_writer,
        change_only,
        min_standalone,
        pool.as_ref(),
        &activity,
    )
}

pub(crate) fn output_contigs_with_pool(
    graph: &UnitigGraph,
    contig_writer: &mut dyn ContigSink,
    mut final_contig_writer: Option<&mut dyn ContigSink>,
    change_only: bool,
    min_standalone: u32,
    pool: Option<&ThreadPool>,
    activity: &ParallelActivity,
) -> Result<OutputStats, String> {
    if change_only && final_contig_writer.is_some() {
        return Err("changed-contig output cannot select standalone output".to_string());
    }
    let block_count = graph.size().div_ceil(OUTPUT_BLOCK_SIZE);
    let standalone_output = final_contig_writer.is_some();
    let blocks = indexed_map(pool, activity, block_count, |block| {
        let first = block * OUTPUT_BLOCK_SIZE;
        let last = (first + OUTPUT_BLOCK_SIZE).min(graph.size());
        let mut records = Vec::with_capacity(last - first);
        records.resize_with(last - first, Record::default);
        for index in first..last {
            let adapter = graph.make_vertex_adapter(index, 0);
            if change_only && !graph.is_changed(adapter) {
                continue;
            }
            let record = &mut records[index - first];
            record.multiplicity = if change_only {
                1.0
            } else {
                graph
                    .average_depth(adapter)
                    .min(f64::from(MAX_MULTIPLICITY))
            };
            record.sequence = graph.vertex_to_dna_string(adapter)?;
            if graph.is_loop(adapter) {
                record.flag = LOOP_FLAG | STANDALONE_FLAG;
                record.destination = Destination::Contig;
                if graph.is_palindrome(adapter) {
                    record.sequence = fold_palindrome(&record.sequence, graph.k(), true)?;
                    record.flag = STANDALONE_FLAG;
                }
                if standalone_output {
                    if record.sequence.len() < min_standalone as usize {
                        record.destination = Destination::None;
                        continue;
                    }
                    record.destination = Destination::Standalone;
                }
            } else {
                record.destination = Destination::Contig;
                if graph.in_degree(adapter) == 0 && graph.out_degree(adapter) == 0 {
                    if graph.is_palindrome(adapter) {
                        record.sequence = fold_palindrome(&record.sequence, graph.k(), false)?;
                    }
                    record.flag = STANDALONE_FLAG;
                    if standalone_output {
                        if record.sequence.len() < min_standalone as usize {
                            record.destination = Destination::None;
                            continue;
                        }
                        record.destination = Destination::Standalone;
                    }
                }
            }
        }
        Ok(records)
    })?;
    let mut stats = OutputStats {
        blocks: block_count,
        max_block_vertices: OUTPUT_BLOCK_SIZE.min(graph.size()),
        ..OutputStats::default()
    };
    for (block, records) in blocks.into_iter().enumerate() {
        let first = block * OUTPUT_BLOCK_SIZE;
        let last = (first + OUTPUT_BLOCK_SIZE).min(graph.size());
        for (offset, record) in records.iter().enumerate() {
            let index = first + offset;
            match record.destination {
                Destination::None => {}
                Destination::Contig => {
                    contig_writer.write_contig(
                        &record.sequence,
                        graph.k(),
                        index,
                        record.flag,
                        record.multiplicity,
                    )?;
                    stats.contig_records += 1;
                }
                Destination::Standalone => {
                    final_contig_writer.as_deref_mut().unwrap().write_contig(
                        &record.sequence,
                        graph.k(),
                        index,
                        record.flag,
                        record.multiplicity,
                    )?;
                    stats.standalone_records += 1;
                }
            }
        }
        debug_assert_eq!(last - first, records.len());
    }
    Ok(stats)
}

pub fn write_record(
    writer: &mut dyn Write,
    sequence: &str,
    k: u32,
    id: usize,
    flag: u8,
    multiplicity: f64,
) -> Result<(), String> {
    writeln!(
        writer,
        ">k{k}_{id} flag={flag} multi={multiplicity:.4} len={}",
        sequence.len()
    )
    .map_err(|error| error.to_string())?;
    writeln!(writer, "{sequence}").map_err(|error| error.to_string())
}

fn fold_palindrome(sequence: &str, k: u32, is_loop: bool) -> Result<String, String> {
    let mut bytes = sequence.as_bytes().to_vec();
    if is_loop {
        let k = k as usize;
        for index in 1..=bytes.len().saturating_sub(k) {
            let mut reverse = bytes[index..index + k].to_vec();
            reverse_complement(&mut reverse)?;
            if reverse == bytes[index - 1..index - 1 + k] {
                let folded = bytes[index..]
                    .iter()
                    .take(bytes.len() / 2)
                    .copied()
                    .collect();
                bytes = folded;
                break;
            }
        }
    } else {
        let edges = bytes.len() - k as usize;
        if edges % 2 != 1 {
            return Err("non-loop palindrome has an even edge count".to_string());
        }
        bytes.truncate((edges - 1) / 2 + k as usize + 1);
    }
    String::from_utf8(bytes).map_err(|error| error.to_string())
}

fn reverse_complement(sequence: &mut [u8]) -> Result<(), String> {
    sequence.reverse();
    for base in sequence {
        *base = match *base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => return Err("invalid base in palindrome".to_string()),
        };
    }
    Ok(())
}

fn suffixed(path: &Path, suffix: &str) -> PathBuf {
    let mut value = OsString::from(path.as_os_str());
    value.push(suffix);
    value.into()
}
