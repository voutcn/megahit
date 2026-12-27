use megahit::sequence::FastxReader;
use megahit::{MAX_K, PACKAGE_VERSION};
use std::collections::BTreeMap;
use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Write};
use std::process::{Child, Command, ExitCode, Stdio};
use std::thread::JoinHandle;

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            if !error.is_empty() {
                eprintln!("{error}");
            }
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), String> {
    let arguments: Vec<String> = env::args().skip(1).collect();
    let Some((command, args)) = arguments.split_first() else {
        show_help();
        return Err(String::new());
    };

    match command.as_str() {
        "dumpversion" => println!("{PACKAGE_VERSION}"),
        "kmax" => println!("{MAX_K}"),
        "checkcpu" => println!("{}", u8::from(has_popcnt() && has_bmi2())),
        "checkpopcnt" => println!("{}", u8::from(has_popcnt())),
        "checkbmi2" => println!("{}", u8::from(has_bmi2())),
        "readstat" => readstat(args)?,
        "filterbylen" => filterbylen(args)?,
        "contig2fastg" => contig2fastg(args)?,
        _ => {
            show_help();
            return Err(String::new());
        }
    }
    Ok(())
}

fn show_help() {
    eprint!(
        "Usage: megahit_core <sub_program> [sub options]\n\
         \x20   sub-programs:\n\
         \x20      contig2fastg   convert MEGAHIT's k*.contigs.fa to fastg format\n\
         \x20      readstat       calculate read stats (# of reads, bases, longest, shortest, average)\n\
         \x20      filterbylen    filter contigs by length\n\
         \x20      checkcpu       check whether the run-time CPU supports POPCNT and BMI2\n\
         \x20      checkpopcnt    check whether the run-time CPU supports POPCNT\n\
         \x20      checkbmi2      check whether the run-time CPU supports BMI2\n\
         \x20      dumpversion    dump version\n\
         \x20      kmax           the largest k value supported\n"
    );
}

#[cfg(target_arch = "x86_64")]
fn has_popcnt() -> bool {
    std::arch::is_x86_feature_detected!("popcnt")
}

#[cfg(not(target_arch = "x86_64"))]
fn has_popcnt() -> bool {
    false
}

#[cfg(target_arch = "x86_64")]
fn has_bmi2() -> bool {
    std::arch::is_x86_feature_detected!("bmi2")
}

#[cfg(not(target_arch = "x86_64"))]
fn has_bmi2() -> bool {
    false
}

struct Compressor {
    child: Child,
    feeder: JoinHandle<io::Result<()>>,
    program: &'static str,
}

struct Input {
    reader: Box<dyn BufRead>,
    compressor: Option<Compressor>,
}

impl Input {
    fn stdin() -> Result<Self, String> {
        Self::new(io::stdin())
    }

    fn file(path: &str) -> Result<Self, String> {
        Self::new(File::open(path).map_err(|error| error.to_string())?)
    }

    fn new<R: Read + Send + 'static>(mut source: R) -> Result<Self, String> {
        let mut prefix = vec![0; 3];
        let mut prefix_len = 0;
        while prefix_len < prefix.len() {
            match source.read(&mut prefix[prefix_len..]) {
                Ok(0) => break,
                Ok(read) => prefix_len += read,
                Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error.to_string()),
            }
        }
        prefix.truncate(prefix_len);
        let program = if prefix.starts_with(b"\x1f\x8b") {
            Some("gzip")
        } else if prefix.starts_with(b"BZh") {
            Some("bzip2")
        } else {
            None
        };
        let mut source = BufReader::new(Cursor::new(prefix).chain(source));

        let Some(program) = program else {
            return Ok(Self {
                reader: Box::new(source),
                compressor: None,
            });
        };
        let mut child = Command::new(program)
            .arg("-dc")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|error| format!("failed to start {program}: {error}"))?;
        let mut child_stdin = child
            .stdin
            .take()
            .ok_or_else(|| format!("failed to open {program} input"))?;
        let child_stdout = child
            .stdout
            .take()
            .ok_or_else(|| format!("failed to open {program} output"))?;
        let feeder = std::thread::Builder::new()
            .spawn(move || {
                io::copy(&mut source, &mut child_stdin)?;
                Ok(())
            })
            .map_err(|error| error.to_string())?;

        Ok(Self {
            reader: Box::new(BufReader::new(child_stdout)),
            compressor: Some(Compressor {
                child,
                feeder,
                program,
            }),
        })
    }

    fn reader(&mut self) -> &mut dyn BufRead {
        &mut *self.reader
    }

    fn finish(self) -> Result<(), String> {
        let Self { reader, compressor } = self;
        drop(reader);
        let Some(Compressor {
            mut child,
            feeder,
            program,
        }) = compressor
        else {
            return Ok(());
        };
        let status = child.wait().map_err(|error| error.to_string())?;
        let feeding = feeder
            .join()
            .map_err(|_| format!("{program} input thread panicked"))?
            .map_err(|error| format!("{program} input failed: {error}"));
        if !status.success() {
            return Err(format!("{program} decompression failed with {status}"));
        }
        feeding
    }
}

fn finish_input<T>(input: Input, result: Result<T, String>) -> Result<T, String> {
    input.finish().and(result)
}

fn readstat(args: &[String]) -> Result<(), String> {
    if !args.is_empty() {
        return Err("Usage: cat *.fq | readstat".to_string());
    }
    let mut input = Input::stdin()?;
    let stats = read_stats(input.reader());
    let (count, total, longest, shortest) = finish_input(input, stats)?;
    let average = if count == 0 {
        "nan".to_string()
    } else {
        format!("{:.6}", total as f64 / count as f64)
    };
    print!(
        "number reads: {count}\ntotal size: {total}\nlongest: {longest}\nshortest: {shortest}\navg: {average}\n"
    );
    Ok(())
}

fn read_stats(reader: &mut dyn BufRead) -> Result<(usize, usize, usize, usize), String> {
    let mut records = FastxReader::new(reader);
    let mut count = 0;
    let mut total = 0;
    let mut longest = 0;
    let mut shortest = 999_999_999;
    while let Some(record) = records.next_record()? {
        let len = record.sequence.len();
        count += 1;
        total += len;
        longest = longest.max(len);
        shortest = shortest.min(len);
    }
    Ok((count, total, longest, shortest))
}

fn filterbylen(args: &[String]) -> Result<(), String> {
    let Some(min_len) = args.first() else {
        return Err("Usage: cat contigs.fa | filterbylen <min_len>".to_string());
    };
    let min_len = min_len
        .parse::<usize>()
        .map_err(|_| "filterbylen: invalid minimum length".to_string())?;
    let mut input = Input::stdin()?;
    let stdout = io::stdout();
    let mut output = stdout.lock();
    let lengths = filter_records(input.reader(), min_len, &mut output);
    drop(output);
    let mut lengths = finish_input(input, lengths)?;

    let total: usize = lengths.iter().sum();
    let shortest = lengths.iter().min().copied().unwrap_or(0);
    let longest = lengths.iter().max().copied().unwrap_or(0);
    let average = if lengths.is_empty() {
        0
    } else {
        total / lengths.len()
    };
    lengths.sort_unstable_by_key(|len| std::cmp::Reverse(*len));
    let mut cumulative = 0;
    let mut n50 = 0;
    for len in &lengths {
        cumulative += len;
        if cumulative as f64 >= total as f64 * 0.5 {
            n50 = *len;
            break;
        }
    }
    eprintln!(
        "{} contigs, total {total} bp, min {shortest} bp, max {longest} bp, avg {average} bp, N50 {n50} bp",
        lengths.len()
    );
    Ok(())
}

fn filter_records(
    reader: &mut dyn BufRead,
    min_len: usize,
    output: &mut dyn Write,
) -> Result<Vec<usize>, String> {
    let mut records = FastxReader::new(reader);
    let mut lengths = Vec::new();
    while let Some(record) = records.next_record()? {
        if record.sequence.len() < min_len {
            continue;
        }
        lengths.push(record.sequence.len());
        output.write_all(b">").map_err(|error| error.to_string())?;
        output
            .write_all(&record.name)
            .map_err(|error| error.to_string())?;
        output.write_all(b" ").map_err(|error| error.to_string())?;
        output
            .write_all(&record.comment)
            .map_err(|error| error.to_string())?;
        output.write_all(b"\n").map_err(|error| error.to_string())?;
        output
            .write_all(&record.sequence)
            .map_err(|error| error.to_string())?;
        output.write_all(b"\n").map_err(|error| error.to_string())?;
    }
    Ok(lengths)
}

fn contig2fastg(args: &[String]) -> Result<(), String> {
    if args.len() < 2 {
        return Err("Usage: contig2fastg <kmer_size> <k_KMER_SIZE.contigs.fa>".to_string());
    }
    let k = args[0]
        .parse::<usize>()
        .map_err(|_| "contig2fastg: invalid k-mer size".to_string())?;
    let mut input = Input::file(&args[1])?;
    let contigs = read_contigs(input.reader(), k);
    let (contigs, multiplicities) = finish_input(input, contigs)?;

    let mut start_kmer_to_id: BTreeMap<Vec<u8>, Vec<isize>> = BTreeMap::new();
    for (index, contig) in contigs.iter().enumerate() {
        start_kmer_to_id
            .entry(contig[..k].to_vec())
            .or_default()
            .push(index as isize + 1);
        start_kmer_to_id
            .entry(reverse_complement(&contig[contig.len() - k..]))
            .or_default()
            .push(-(index as isize) - 1);
    }

    let names: Vec<String> = contigs
        .iter()
        .zip(&multiplicities)
        .enumerate()
        .map(|(index, (contig, multiplicity))| node_name(index + 1, contig.len(), *multiplicity))
        .collect();
    let reverse_names: Vec<String> = names.iter().map(|name| format!("{name}'")).collect();

    let stdout = io::stdout();
    let mut output = stdout.lock();
    for (index, contig) in contigs.iter().enumerate() {
        for direction in 0..2 {
            let sequence = if direction == 0 {
                contig.clone()
            } else {
                reverse_complement(contig)
            };
            let mut header = if direction == 0 {
                format!(">{}", names[index])
            } else {
                format!(">{}", reverse_names[index])
            };
            if let Some(neighbors) = start_kmer_to_id.get(&sequence[sequence.len() - k..]) {
                for (neighbor_index, id) in neighbors.iter().enumerate() {
                    header.push(if neighbor_index == 0 { ':' } else { ',' });
                    if *id > 0 {
                        header.push_str(&names[*id as usize - 1]);
                    } else {
                        header.push_str(&reverse_names[-*id as usize - 1]);
                    }
                }
            }
            header.push(';');
            writeln!(output, "{header}").map_err(|error| error.to_string())?;
            output
                .write_all(&sequence)
                .map_err(|error| error.to_string())?;
            output.write_all(b"\n").map_err(|error| error.to_string())?;
        }
    }
    Ok(())
}

fn read_contigs(reader: &mut dyn BufRead, k: usize) -> Result<(Vec<Vec<u8>>, Vec<f64>), String> {
    let mut records = FastxReader::new(reader);
    let mut contigs = Vec::new();
    let mut multiplicities = Vec::new();
    while let Some(record) = records.next_record()? {
        if record.sequence.len() < k + 1 {
            continue;
        }
        multiplicities.push(parse_multiplicity(&record.comment)?);
        contigs.push(record.sequence);
    }
    Ok((contigs, multiplicities))
}

fn parse_multiplicity(comment: &[u8]) -> Result<f64, String> {
    let tail = comment
        .get(7..)
        .and_then(|tail| tail.strip_prefix(b"multi="))
        .ok_or_else(|| "contig2fastg: invalid contig comment".to_string())?;
    let end = tail
        .iter()
        .position(|byte| byte.is_ascii_whitespace())
        .unwrap_or(tail.len());
    std::str::from_utf8(&tail[..end])
        .map_err(|error| error.to_string())?
        .parse::<f64>()
        .map_err(|error| error.to_string())
}

fn node_name(index: usize, len: usize, multiplicity: f64) -> String {
    format!(
        "NODE_{index}_length_{len}_cov_{multiplicity:.4}_ID_{}",
        index * 2 - 1
    )
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|base| match base {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        })
        .collect()
}
