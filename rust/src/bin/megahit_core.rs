use megahit::sequence::{FastxRecord, parse_fastx};
use megahit::{MAX_K, PACKAGE_VERSION};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::io::{self, Read, Write};
use std::process::ExitCode;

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

fn stdin_bytes() -> Result<Vec<u8>, String> {
    let mut input = Vec::new();
    io::stdin()
        .read_to_end(&mut input)
        .map_err(|error| error.to_string())?;
    Ok(input)
}

fn readstat(args: &[String]) -> Result<(), String> {
    if !args.is_empty() {
        return Err("Usage: cat *.fq | readstat".to_string());
    }
    let records = parse_fastx(&stdin_bytes()?)?;
    let count = records.len();
    let total: usize = records.iter().map(|record| record.sequence.len()).sum();
    let longest = records
        .iter()
        .map(|record| record.sequence.len())
        .max()
        .unwrap_or(0);
    let shortest = records
        .iter()
        .map(|record| record.sequence.len())
        .min()
        .unwrap_or(999_999_999);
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

fn filterbylen(args: &[String]) -> Result<(), String> {
    let Some(min_len) = args.first() else {
        return Err("Usage: cat contigs.fa | filterbylen <min_len>".to_string());
    };
    let min_len = min_len
        .parse::<usize>()
        .map_err(|_| "filterbylen: invalid minimum length".to_string())?;
    let records = parse_fastx(&stdin_bytes()?)?;
    let mut retained: Vec<&FastxRecord> = records
        .iter()
        .filter(|record| record.sequence.len() >= min_len)
        .collect();

    let stdout = io::stdout();
    let mut output = stdout.lock();
    for record in &retained {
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

    let total: usize = retained.iter().map(|record| record.sequence.len()).sum();
    let shortest = retained
        .iter()
        .map(|record| record.sequence.len())
        .min()
        .unwrap_or(0);
    let longest = retained
        .iter()
        .map(|record| record.sequence.len())
        .max()
        .unwrap_or(0);
    let average = if retained.is_empty() {
        0
    } else {
        total / retained.len()
    };
    retained.sort_unstable_by_key(|record| std::cmp::Reverse(record.sequence.len()));
    let mut cumulative = 0;
    let mut n50 = 0;
    for record in &retained {
        cumulative += record.sequence.len();
        if cumulative as f64 >= total as f64 * 0.5 {
            n50 = record.sequence.len();
            break;
        }
    }
    eprintln!(
        "{} contigs, total {total} bp, min {shortest} bp, max {longest} bp, avg {average} bp, N50 {n50} bp",
        retained.len()
    );
    Ok(())
}

fn contig2fastg(args: &[String]) -> Result<(), String> {
    if args.len() < 2 {
        return Err("Usage: contig2fastg <kmer_size> <k_KMER_SIZE.contigs.fa>".to_string());
    }
    let k = args[0]
        .parse::<usize>()
        .map_err(|_| "contig2fastg: invalid k-mer size".to_string())?;
    let input = fs::read(&args[1]).map_err(|error| error.to_string())?;
    let records = parse_fastx(&input)?;
    let mut contigs = Vec::new();
    let mut multiplicities = Vec::new();

    for record in records {
        if record.sequence.len() < k + 1 {
            continue;
        }
        multiplicities.push(parse_multiplicity(&record.comment)?);
        contigs.push(record.sequence);
    }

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
