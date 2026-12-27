use megahit::io::{Input, finish_input};
use megahit::iterate::{IterateOptions, run as run_iterate};
use megahit::kmer_counter::{KmerCounterOptions, count as count_kmers};
use megahit::localasm::{LocalAsmOption, RunLocalAssembly};
use megahit::pruning::{AssembleOptions, run as run_assembly};
use megahit::read_lib::SequenceLibCollection;
use megahit::read_to_sdbg::{Read2SdbgOptions, run as run_read2sdbg};
use megahit::seq_to_sdbg::{Seq2SdbgOptions, run as run_seq2sdbg};
use megahit::sequence::FastxReader;
use megahit::{MAX_K, PACKAGE_VERSION};
use std::collections::BTreeMap;
use std::env;
use std::io::{self, BufRead, Write};
use std::path::PathBuf;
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
        "buildlib" => buildlib(args)?,
        "count" => count(args)?,
        "read2sdbg" => read2sdbg(args)?,
        "seq2sdbg" => seq2sdbg(args)?,
        "iterate" => iterate(args)?,
        "assemble" => assemble(args)?,
        "local" => local(args)?,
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
         \x20      buildlib       build read library\n\
         \x20      count          kmer counting\n\
         \x20      read2sdbg      build an SdBG directly from reads\n\
         \x20      seq2sdbg       build an SdBG from edges and contigs\n\
         \x20      iterate        extract edges for the next k\n\
         \x20      assemble       assemble contigs from SdBG\n\
         \x20      local          local assembly\n\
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

fn buildlib(args: &[String]) -> Result<(), String> {
    if args.len() < 2 {
        return Err("Usage buildlib <read_lib_file> <out_prefix>".to_string());
    }
    SequenceLibCollection::build(&args[0], &args[1])
}

fn count(args: &[String]) -> Result<(), String> {
    let mut options = KmerCounterOptions::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if !matches!(
            name,
            "-k" | "--kmer_k"
                | "-m"
                | "--min_kmer_frequency"
                | "--host_mem"
                | "--num_cpu_threads"
                | "--read_lib_file"
                | "--output_prefix"
                | "--mem_flag"
        ) {
            return Err(format!("count: unknown option {name}"));
        }
        let value = count_option_value(args, &mut index, inline_value, name)?;
        match name {
            "-k" | "--kmer_k" => {
                options.k = value
                    .parse()
                    .map_err(|_| "count: invalid kmer size".to_string())?;
            }
            "-m" | "--min_kmer_frequency" => {
                options.solid_threshold = value
                    .parse()
                    .map_err(|_| "count: invalid minimum k-mer frequency".to_string())?;
            }
            "--host_mem" => {
                options.host_mem = value
                    .parse()
                    .map_err(|_| "count: invalid host memory".to_string())?;
            }
            "--num_cpu_threads" => {
                options.n_threads = value
                    .parse()
                    .map_err(|_| "count: invalid thread count".to_string())?;
            }
            "--read_lib_file" => options.read_lib_file = PathBuf::from(value),
            "--output_prefix" => options.output_prefix = PathBuf::from(value),
            "--mem_flag" => {
                options.mem_flag = value
                    .parse()
                    .map_err(|_| "count: invalid memory flag".to_string())?;
            }
            _ => unreachable!(),
        }
    }
    if options.read_lib_file.as_os_str().is_empty() {
        return Err("No read library configuration file!".to_string());
    }
    if options.host_mem == 0.0 {
        return Err("Please specify the host memory!".to_string());
    }
    let stats = count_kmers(&options)?;
    eprintln!(
        "Total number of candidate reads: {} ({})",
        stats.candidate_reads, stats.reads_with_tips
    );
    eprintln!("Total number of solid edges: {}", stats.solid_edges);
    Ok(())
}

fn count_option_value<'a>(
    args: &'a [String],
    index: &mut usize,
    inline_value: Option<&'a str>,
    name: &str,
) -> Result<&'a str, String> {
    if let Some(value) = inline_value {
        return Ok(value);
    }
    let value = args
        .get(*index)
        .ok_or_else(|| format!("count: option {name} requires an argument"))?;
    *index += 1;
    Ok(value)
}

fn read2sdbg(args: &[String]) -> Result<(), String> {
    let mut options = Read2SdbgOptions::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if name == "--need_mercy" {
            if inline_value.is_some() {
                return Err("read2sdbg: --need_mercy takes no argument".to_string());
            }
            options.need_mercy = true;
            continue;
        }
        if !matches!(
            name,
            "-k" | "--kmer_k"
                | "-m"
                | "--min_kmer_frequency"
                | "--host_mem"
                | "--num_cpu_threads"
                | "--read_lib_file"
                | "--output_prefix"
                | "--mem_flag"
        ) {
            return Err(format!("read2sdbg: unknown option {name}"));
        }
        let value = sorting_option_value("read2sdbg", args, &mut index, inline_value, name)?;
        match name {
            "-k" | "--kmer_k" => {
                options.k = value
                    .parse()
                    .map_err(|_| "read2sdbg: invalid k-mer size".to_string())?;
            }
            "-m" | "--min_kmer_frequency" => {
                options.solid_threshold = value
                    .parse()
                    .map_err(|_| "read2sdbg: invalid minimum k-mer frequency".to_string())?;
            }
            "--host_mem" => {
                options.host_mem = value
                    .parse()
                    .map_err(|_| "read2sdbg: invalid host memory".to_string())?;
            }
            "--num_cpu_threads" => {
                options.n_threads = value
                    .parse()
                    .map_err(|_| "read2sdbg: invalid thread count".to_string())?;
            }
            "--read_lib_file" => options.read_lib_file = PathBuf::from(value),
            "--output_prefix" => options.output_prefix = PathBuf::from(value),
            "--mem_flag" => {
                options.mem_flag = value
                    .parse()
                    .map_err(|_| "read2sdbg: invalid memory flag".to_string())?;
            }
            _ => unreachable!(),
        }
    }
    if options.n_threads == 0 {
        options.n_threads = std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get();
    }
    run_read2sdbg(&options)?;
    Ok(())
}

fn seq2sdbg(args: &[String]) -> Result<(), String> {
    let mut options = Seq2SdbgOptions::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if name == "--need_mercy" {
            if inline_value.is_some() {
                return Err("seq2sdbg: --need_mercy takes no argument".to_string());
            }
            options.need_mercy = true;
            continue;
        }
        if !matches!(
            name,
            "--host_mem"
                | "-k"
                | "--kmer_size"
                | "--kmer_from"
                | "-t"
                | "--num_cpu_threads"
                | "--contig"
                | "--bubble"
                | "--addi_contig"
                | "--local_contig"
                | "--input_prefix"
                | "-o"
                | "--output_prefix"
                | "--mem_flag"
        ) {
            return Err(format!("seq2sdbg: unknown option {name}"));
        }
        let value = sorting_option_value("seq2sdbg", args, &mut index, inline_value, name)?;
        match name {
            "--host_mem" => {
                options.host_mem = value
                    .parse()
                    .map_err(|_| "seq2sdbg: invalid host memory".to_string())?;
            }
            "-k" | "--kmer_size" => {
                options.k = value
                    .parse()
                    .map_err(|_| "seq2sdbg: invalid k-mer size".to_string())?;
            }
            "--kmer_from" => {
                options.k_from = value
                    .parse()
                    .map_err(|_| "seq2sdbg: invalid previous k-mer size".to_string())?;
            }
            "-t" | "--num_cpu_threads" => {
                options.n_threads = value
                    .parse()
                    .map_err(|_| "seq2sdbg: invalid thread count".to_string())?;
            }
            "--contig" => options.contig = PathBuf::from(value),
            "--bubble" => options.bubble_seq = PathBuf::from(value),
            "--addi_contig" => options.addi_contig = PathBuf::from(value),
            "--local_contig" => options.local_contig = PathBuf::from(value),
            "--input_prefix" => options.input_prefix = PathBuf::from(value),
            "-o" | "--output_prefix" => options.output_prefix = PathBuf::from(value),
            "--mem_flag" => {
                options.mem_flag = value
                    .parse()
                    .map_err(|_| "seq2sdbg: invalid memory flag".to_string())?;
            }
            _ => unreachable!(),
        }
    }
    if options.n_threads == 0 {
        options.n_threads = std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get();
    }
    run_seq2sdbg(&options)?;
    Ok(())
}

fn iterate(args: &[String]) -> Result<(), String> {
    let mut options = IterateOptions::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if !matches!(
            name,
            "-c" | "--contig_file"
                | "-b"
                | "--bubble_file"
                | "-r"
                | "--read_file"
                | "-t"
                | "--num_cpu_threads"
                | "-k"
                | "--kmer_k"
                | "-s"
                | "--step"
                | "-o"
                | "--output_prefix"
        ) {
            return Err(format!("iterate: unknown option {name}"));
        }
        let value = sorting_option_value("iterate", args, &mut index, inline_value, name)?;
        match name {
            "-c" | "--contig_file" => options.contig_file = PathBuf::from(value),
            "-b" | "--bubble_file" => options.bubble_file = PathBuf::from(value),
            "-r" | "--read_file" => options.read_file = PathBuf::from(value),
            "-t" | "--num_cpu_threads" => {
                options.num_cpu_threads = value
                    .parse()
                    .map_err(|_| "iterate: invalid thread count".to_string())?;
            }
            "-k" | "--kmer_k" => {
                options.kmer_k = value
                    .parse()
                    .map_err(|_| "iterate: invalid k-mer size".to_string())?;
            }
            "-s" | "--step" => {
                options.step = value
                    .parse()
                    .map_err(|_| "iterate: invalid step size".to_string())?;
            }
            "-o" | "--output_prefix" => options.output_prefix = PathBuf::from(value),
            _ => unreachable!(),
        }
    }
    if options.num_cpu_threads == 0 {
        options.num_cpu_threads = std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get();
    }
    run_iterate(&options)?;
    Ok(())
}

fn assemble(args: &[String]) -> Result<(), String> {
    let mut options = AssembleOptions::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if matches!(
            name,
            "--is_final_round" | "--output_standalone" | "--careful_bubble" | "--no-local"
        ) {
            if inline_value.is_some() {
                return Err(format!("assemble: {name} takes no argument"));
            }
            match name {
                "--is_final_round" => options.is_final_round = true,
                "--output_standalone" | "--no-local" => options.output_standalone = true,
                "--careful_bubble" => options.careful_bubble = true,
                _ => unreachable!(),
            }
            continue;
        }
        if !matches!(
            name,
            "-s" | "--sdbg_name"
                | "-o"
                | "--output_prefix"
                | "-t"
                | "--num_cpu_threads"
                | "--max_tip_len"
                | "--min_standalone"
                | "--bubble_level"
                | "--merge_len"
                | "--merge_similar"
                | "--prune_level"
                | "--disconnect_ratio"
                | "--low_local_ratio"
                | "--cleaning_rounds"
                | "--min_depth"
        ) {
            return Err(format!("assemble: unknown option {name}"));
        }
        let value = sorting_option_value("assemble", args, &mut index, inline_value, name)?;
        match name {
            "-s" | "--sdbg_name" => options.sdbg_name = PathBuf::from(value),
            "-o" | "--output_prefix" => options.output_prefix = PathBuf::from(value),
            "-t" | "--num_cpu_threads" => {
                options.num_cpu_threads = value
                    .parse()
                    .map_err(|_| "assemble: invalid thread count".to_string())?;
            }
            "--max_tip_len" => {
                options.max_tip_len = value
                    .parse()
                    .map_err(|_| "assemble: invalid maximum tip length".to_string())?;
            }
            "--min_standalone" => {
                options.min_standalone = value
                    .parse()
                    .map_err(|_| "assemble: invalid minimum standalone length".to_string())?;
            }
            "--bubble_level" => {
                options.bubble_level = value
                    .parse()
                    .map_err(|_| "assemble: invalid bubble level".to_string())?;
            }
            "--merge_len" => {
                options.merge_len = value
                    .parse()
                    .map_err(|_| "assemble: invalid merge length".to_string())?;
            }
            "--merge_similar" => {
                options.merge_similar = value
                    .parse()
                    .map_err(|_| "assemble: invalid merge similarity".to_string())?;
            }
            "--prune_level" => {
                options.prune_level = value
                    .parse()
                    .map_err(|_| "assemble: invalid pruning level".to_string())?;
            }
            "--disconnect_ratio" => {
                options.disconnect_ratio = value
                    .parse()
                    .map_err(|_| "assemble: invalid disconnect ratio".to_string())?;
            }
            "--low_local_ratio" => {
                options.low_local_ratio = value
                    .parse()
                    .map_err(|_| "assemble: invalid low-local ratio".to_string())?;
            }
            "--cleaning_rounds" => {
                options.cleaning_rounds = value
                    .parse()
                    .map_err(|_| "assemble: invalid cleaning round count".to_string())?;
            }
            "--min_depth" => {
                options.min_depth = value
                    .parse()
                    .map_err(|_| "assemble: invalid minimum depth".to_string())?;
            }
            _ => unreachable!(),
        }
    }
    run_assembly(&options)
}

fn local(args: &[String]) -> Result<(), String> {
    let mut options = LocalAsmOption::default();
    let mut index = 0;
    while index < args.len() {
        let (name, inline_value) = match args[index].split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (args[index].as_str(), None),
        };
        index += 1;
        if !matches!(
            name,
            "-c" | "--contig_file"
                | "-l"
                | "--lib_file_prefix"
                | "--kmin"
                | "--kmax"
                | "--step"
                | "--seed_kmer"
                | "--min_contig_len"
                | "--min_mapping_len"
                | "--sparsity"
                | "--similarity"
                | "-t"
                | "--num_threads"
                | "-o"
                | "--output_file"
        ) {
            return Err(format!("local: unknown option {name}"));
        }
        let value = sorting_option_value("local", args, &mut index, inline_value, name)?;
        match name {
            "-c" | "--contig_file" => options.contig_file = PathBuf::from(value),
            "-l" | "--lib_file_prefix" => options.lib_file_prefix = PathBuf::from(value),
            "--kmin" => {
                options.kmin = value
                    .parse()
                    .map_err(|_| "local: invalid minimum IDBA k-mer size".to_string())?;
            }
            "--kmax" => {
                options.kmax = value
                    .parse()
                    .map_err(|_| "local: invalid maximum IDBA k-mer size".to_string())?;
            }
            "--step" => {
                options.step = value
                    .parse()
                    .map_err(|_| "local: invalid IDBA k-mer step".to_string())?;
            }
            "--seed_kmer" => {
                options.seed_kmer = value
                    .parse()
                    .map_err(|_| "local: invalid seed k-mer size".to_string())?;
            }
            "--min_contig_len" => {
                options.min_contig_len = value
                    .parse()
                    .map_err(|_| "local: invalid minimum contig length".to_string())?;
            }
            "--min_mapping_len" => {
                options.min_mapping_len = value
                    .parse()
                    .map_err(|_| "local: invalid minimum mapping length".to_string())?;
            }
            "--sparsity" => {
                options.sparsity = value
                    .parse()
                    .map_err(|_| "local: invalid mapping sparsity".to_string())?;
            }
            "--similarity" => {
                options.similarity = value
                    .parse()
                    .map_err(|_| "local: invalid mapping similarity".to_string())?;
            }
            "-t" | "--num_threads" => {
                options.num_threads = value
                    .parse()
                    .map_err(|_| "local: invalid thread count".to_string())?;
            }
            "-o" | "--output_file" => options.output_file = PathBuf::from(value),
            _ => unreachable!(),
        }
    }
    if options.contig_file.as_os_str().is_empty() {
        return Err("local: no contig file!".to_string());
    }
    if options.lib_file_prefix.as_os_str().is_empty() {
        return Err("local: no read file!".to_string());
    }
    if options.output_file.as_os_str().is_empty() {
        return Err("local: no output file!".to_string());
    }
    RunLocalAssembly(&options)?;
    Ok(())
}

fn sorting_option_value<'a>(
    command: &str,
    args: &'a [String],
    index: &mut usize,
    inline_value: Option<&'a str>,
    name: &str,
) -> Result<&'a str, String> {
    if let Some(value) = inline_value {
        return Ok(value);
    }
    let value = args
        .get(*index)
        .ok_or_else(|| format!("{command}: option {name} requires an argument"))?;
    *index += 1;
    Ok(value)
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
