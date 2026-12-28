use crate::sequence::FastxReader;
use crate::{MAX_K, PACKAGE_VERSION};
use serde_json::{Value, json};
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

const USAGE: &str = r#"contact: Dinghua Li <voutcn@gmail.com>

Usage:
  megahit [options] {{-1 <pe1> -2 <pe2> | --12 <pe12> | -r <se>}} [-o <out_dir>]

  Input options that can be specified for multiple times (supporting plain text and gz/bz2 extensions)
    -1                       <pe1>          comma-separated list of fasta/q paired-end #1 files
    -2                       <pe2>          comma-separated list of fasta/q paired-end #2 files
    --12                     <pe12>         comma-separated list of interleaved fasta/q paired-end files
    -r/--read                <se>           comma-separated list of fasta/q single-end files

Optional Arguments:
  Basic assembly options:
    --min-count              <int>          minimum multiplicity for filtering (k_min+1)-mers [2]
    --k-list                 <int,int,..>   comma-separated list of kmer size [21,29,39,59,79,99,119,141]
    --k-min                  <int>          minimum kmer size (<= {max_k}), must be odd [21]
    --k-max                  <int>          maximum kmer size (<= {max_k}), must be odd [141]
    --k-step                 <int>          increment of kmer size (<= 28), must be even [10]

  Advanced assembly options:
    --no-mercy                              do not add mercy kmers
    --bubble-level           <int>          intensity of bubble merging (0-2) [2]
    --merge-level            <l,s>          complex bubble length and similarity [20,0.95]
    --prune-level            <int>          strength of low depth pruning (0-3) [2]
    --prune-depth            <int>          minimum unitig average kmer depth [2]
    --disconnect-ratio       <float>        weak-link disconnect ratio [0.1]
    --low-local-ratio        <float>        local low-depth ratio [0.2]
    --max-tip-len            <int>          remove tips less than this value [2*k]
    --cleaning-rounds        <int>          number of graph cleaning rounds [5]
    --no-local                              disable local assembly
    --kmin-1pass                            use 1pass mode to build SdBG of k_min

  Presets parameters:
    --presets                <str>          meta-sensitive or meta-large

  Hardware options:
    -m/--memory              <float>        memory in bytes, or a fraction below 1 [0.9]
    --mem-flag               <int>          SdBG builder memory mode [1]
    -t/--num-cpu-threads     <int>          number of CPU threads [logical processors]
    --no-hw-accel                           run without BMI2 and POPCNT dispatch

  Output options:
    -o/--out-dir             <string>       output directory [./megahit_out]
    --out-prefix             <string>       output contig prefix
    --min-contig-len         <int>          minimum output contig length [200]
    --keep-tmp-files                        keep all temporary files
    --tmp-dir                <string>       set temp directory

Other Arguments:
    --continue                              continue from the last available checkpoint
    --test                                  run MEGAHIT on the bundled toy dataset
    -f/--force                              allow an existing output directory
    -h/--help                               print this usage message
    -v/--version                            print version
"#;

static UNIQUE_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
struct Options {
    out_dir: PathBuf,
    temp_dir: PathBuf,
    test_mode: bool,
    continue_mode: bool,
    force_overwrite: bool,
    memory: f64,
    min_contig_len: usize,
    k_min: usize,
    k_max: usize,
    k_step: usize,
    k_list: Vec<usize>,
    auto_k: bool,
    set_list_by_min_max_step: bool,
    min_count: u32,
    has_popcnt: bool,
    hw_accel: bool,
    max_tip_len: i32,
    no_mercy: bool,
    no_local: bool,
    bubble_level: i32,
    merge_len: i32,
    merge_similar: f64,
    prune_level: i32,
    prune_depth: f64,
    num_cpu_threads: usize,
    disconnect_ratio: f64,
    low_local_ratio: f64,
    cleaning_rounds: i32,
    keep_tmp_files: bool,
    mem_flag: i32,
    out_prefix: String,
    kmin_1pass: bool,
    pe1: Vec<PathBuf>,
    pe2: Vec<PathBuf>,
    pe12: Vec<PathBuf>,
    se: Vec<PathBuf>,
    presets: String,
    verbose: bool,
    early_terminated_at: Option<usize>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            out_dir: PathBuf::new(),
            temp_dir: PathBuf::new(),
            test_mode: false,
            continue_mode: false,
            force_overwrite: false,
            memory: 0.9,
            min_contig_len: 200,
            k_min: 21,
            k_max: 141,
            k_step: 10,
            k_list: vec![21, 29, 39, 59, 79, 99, 119, 141],
            auto_k: true,
            set_list_by_min_max_step: false,
            min_count: 2,
            has_popcnt: true,
            hw_accel: true,
            max_tip_len: -1,
            no_mercy: false,
            no_local: false,
            bubble_level: 2,
            merge_len: 20,
            merge_similar: 0.95,
            prune_level: 2,
            prune_depth: 2.0,
            num_cpu_threads: 0,
            disconnect_ratio: 0.1,
            low_local_ratio: 0.2,
            cleaning_rounds: 5,
            keep_tmp_files: false,
            mem_flag: 1,
            out_prefix: String::new(),
            kmin_1pass: false,
            pe1: Vec::new(),
            pe2: Vec::new(),
            pe12: Vec::new(),
            se: Vec::new(),
            presets: String::new(),
            verbose: false,
            early_terminated_at: None,
        }
    }
}

impl Options {
    fn option_file_name(&self) -> PathBuf {
        self.out_dir.join("options.json")
    }

    fn contig_dir(&self) -> PathBuf {
        self.out_dir.join("intermediate_contigs")
    }

    fn read_lib_path(&self) -> PathBuf {
        self.temp_dir.join("reads.lib")
    }

    fn log_file_name(&self) -> PathBuf {
        if self.out_prefix.is_empty() {
            self.out_dir.join("log")
        } else {
            self.out_dir.join(format!("{}.log", self.out_prefix))
        }
    }

    fn final_contig_name(&self) -> PathBuf {
        if self.out_prefix.is_empty() {
            self.out_dir.join("final.contigs.fa")
        } else {
            self.out_dir.join(format!("{}.contigs.fa", self.out_prefix))
        }
    }

    fn host_mem(&self) -> Result<u64, String> {
        if self.memory <= 0.0 {
            return Err("Please specify a positive number for -m flag.".to_string());
        }
        if self.memory < 1.0 {
            let total = detect_available_mem()?;
            Ok((total as f64 * self.memory).floor() as u64)
        } else {
            Ok(self.memory.floor() as u64)
        }
    }

    fn dump(&self) -> Result<(), String> {
        let value = self.to_json();
        fs::write(self.option_file_name(), value.to_string()).map_err(|error| error.to_string())
    }

    fn load(path: &Path) -> Result<Self, String> {
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        let value: Value = serde_json::from_slice(&bytes).map_err(|error| error.to_string())?;
        let object = value
            .as_object()
            .ok_or_else(|| "options.json must contain an object".to_string())?;
        let mut options = Self::default();
        macro_rules! boolean {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_bool) {
                    options.$field = value;
                }
            };
        }
        macro_rules! unsigned {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_u64) {
                    options.$field = value as _;
                }
            };
        }
        macro_rules! signed {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_i64) {
                    options.$field = value as _;
                }
            };
        }
        macro_rules! float {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_f64) {
                    options.$field = value;
                }
            };
        }
        macro_rules! string {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_str) {
                    options.$field = value.to_string();
                }
            };
        }
        macro_rules! path {
            ($name:literal, $field:ident) => {
                if let Some(value) = object.get($name).and_then(Value::as_str) {
                    options.$field = PathBuf::from(value);
                }
            };
        }
        macro_rules! paths {
            ($name:literal, $field:ident) => {
                if let Some(values) = object.get($name).and_then(Value::as_array) {
                    options.$field = values
                        .iter()
                        .filter_map(Value::as_str)
                        .map(PathBuf::from)
                        .collect();
                }
            };
        }
        path!("out_dir", out_dir);
        path!("temp_dir", temp_dir);
        boolean!("test_mode", test_mode);
        boolean!("continue_mode", continue_mode);
        boolean!("force_overwrite", force_overwrite);
        float!("memory", memory);
        unsigned!("min_contig_len", min_contig_len);
        unsigned!("k_min", k_min);
        unsigned!("k_max", k_max);
        unsigned!("k_step", k_step);
        if let Some(values) = object.get("k_list").and_then(Value::as_array) {
            options.k_list = values
                .iter()
                .filter_map(Value::as_u64)
                .map(|v| v as usize)
                .collect();
        }
        boolean!("auto_k", auto_k);
        boolean!("set_list_by_min_max_step", set_list_by_min_max_step);
        unsigned!("min_count", min_count);
        boolean!("has_popcnt", has_popcnt);
        boolean!("hw_accel", hw_accel);
        signed!("max_tip_len", max_tip_len);
        boolean!("no_mercy", no_mercy);
        boolean!("no_local", no_local);
        signed!("bubble_level", bubble_level);
        signed!("merge_len", merge_len);
        float!("merge_similar", merge_similar);
        signed!("prune_level", prune_level);
        float!("prune_depth", prune_depth);
        unsigned!("num_cpu_threads", num_cpu_threads);
        float!("disconnect_ratio", disconnect_ratio);
        float!("low_local_ratio", low_local_ratio);
        signed!("cleaning_rounds", cleaning_rounds);
        boolean!("keep_tmp_files", keep_tmp_files);
        signed!("mem_flag", mem_flag);
        string!("out_prefix", out_prefix);
        boolean!("kmin_1pass", kmin_1pass);
        paths!("pe1", pe1);
        paths!("pe2", pe2);
        paths!("pe12", pe12);
        paths!("se", se);
        string!("presets", presets);
        boolean!("verbose", verbose);
        options.early_terminated_at = object
            .get("early_terminated_at")
            .and_then(Value::as_u64)
            .map(|value| value as usize);
        Ok(options)
    }

    fn to_json(&self) -> Value {
        json!({
            "out_dir": self.out_dir.to_string_lossy(),
            "temp_dir": self.temp_dir.to_string_lossy(),
            "test_mode": self.test_mode,
            "continue_mode": self.continue_mode,
            "force_overwrite": self.force_overwrite,
            "memory": self.memory,
            "min_contig_len": self.min_contig_len,
            "k_min": self.k_min,
            "k_max": self.k_max,
            "k_step": self.k_step,
            "k_list": self.k_list,
            "auto_k": self.auto_k,
            "set_list_by_min_max_step": self.set_list_by_min_max_step,
            "min_count": self.min_count,
            "has_popcnt": self.has_popcnt,
            "hw_accel": self.hw_accel,
            "max_tip_len": self.max_tip_len,
            "no_mercy": self.no_mercy,
            "no_local": self.no_local,
            "bubble_level": self.bubble_level,
            "merge_len": self.merge_len,
            "merge_similar": self.merge_similar,
            "prune_level": self.prune_level,
            "prune_depth": self.prune_depth,
            "num_cpu_threads": self.num_cpu_threads,
            "disconnect_ratio": self.disconnect_ratio,
            "low_local_ratio": self.low_local_ratio,
            "cleaning_rounds": self.cleaning_rounds,
            "keep_tmp_files": self.keep_tmp_files,
            "mem_flag": self.mem_flag,
            "out_prefix": self.out_prefix,
            "kmin_1pass": self.kmin_1pass,
            "pe1": paths_json(&self.pe1),
            "pe2": paths_json(&self.pe2),
            "pe12": paths_json(&self.pe12),
            "se": paths_json(&self.se),
            "presets": self.presets,
            "verbose": self.verbose,
            "early_terminated_at": self.early_terminated_at,
        })
    }
}

fn paths_json(paths: &[PathBuf]) -> Vec<String> {
    paths
        .iter()
        .map(|path| path.to_string_lossy().into_owned())
        .collect()
}

pub fn main_entry() -> ExitCode {
    match run(std::env::args().skip(1).collect()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("megahit: {error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run(arguments: Vec<String>) -> Result<(), String> {
    let Some(options) = parse_options(&arguments)? else {
        return Ok(());
    };
    let mut driver = Driver::setup(options)?;
    driver.execute().map_err(|error| match error {
        RunError::Fatal(error) => error,
        RunError::EarlyTerminate(k) => format!("unexpected early termination at k={k}"),
    })
}

fn parse_options(arguments: &[String]) -> Result<Option<Options>, String> {
    if arguments.is_empty() {
        return Err(format!("MEGAHIT {PACKAGE_VERSION}\n{}", usage()));
    }
    let mut options = Options::default();
    let mut index = 0;
    while index < arguments.len() {
        let (name, inline) = match arguments[index].split_once('=') {
            Some((name, value)) if name.starts_with("--") => (name, Some(value)),
            _ => (arguments[index].as_str(), None),
        };
        index += 1;
        match name {
            "-h" | "--help" => {
                print!("MEGAHIT {PACKAGE_VERSION}\n{}", usage());
                return Ok(None);
            }
            "-v" | "--version" => {
                println!("MEGAHIT {PACKAGE_VERSION}");
                return Ok(None);
            }
            _ => {}
        }
        if matches!(
            name,
            "--kmin-1pass"
                | "--no-mercy"
                | "--no-local"
                | "--keep-tmp-files"
                | "--continue"
                | "--verbose"
                | "--test"
                | "--no-hw-accel"
                | "-f"
                | "--force"
                | "--cpu-only"
                | "--no-low-local"
                | "--use-gpu"
        ) {
            reject_inline(name, inline)?;
            match name {
                "--kmin-1pass" => options.kmin_1pass = true,
                "--no-mercy" => options.no_mercy = true,
                "--no-local" => options.no_local = true,
                "--keep-tmp-files" => options.keep_tmp_files = true,
                "--continue" => options.continue_mode = true,
                "--verbose" => options.verbose = true,
                "--test" => options.test_mode = true,
                "--no-hw-accel" => {
                    options.hw_accel = false;
                    options.has_popcnt = false;
                }
                "-f" | "--force" => options.force_overwrite = true,
                "--cpu-only" | "--no-low-local" | "--use-gpu" => {
                    eprintln!("option {name} is deprecated!");
                }
                _ => unreachable!(),
            }
            continue;
        }
        if !matches!(
            name,
            "-o" | "--out-dir"
                | "-m"
                | "--memory"
                | "--min-contig-len"
                | "-t"
                | "--num-cpu-threads"
                | "--k-min"
                | "--k-max"
                | "--k-step"
                | "--k-list"
                | "--min-count"
                | "--max-tip-len"
                | "--merge-level"
                | "--prune-level"
                | "--prune-depth"
                | "--bubble-level"
                | "--disconnect-ratio"
                | "--low-local-ratio"
                | "--cleaning-rounds"
                | "--tmp-dir"
                | "--mem-flag"
                | "--out-prefix"
                | "--presets"
                | "-r"
                | "--read"
                | "-1"
                | "-2"
                | "--12"
                | "-l"
                | "--max-read-len"
                | "--gpu-mem"
        ) {
            return Err(format!("Invalid option {name}"));
        }
        let value = option_value(arguments, &mut index, inline, name)?;
        match name {
            "-o" | "--out-dir" => options.out_dir = absolute_path(&value)?,
            "-m" | "--memory" => options.memory = parse_number(name, &value)?,
            "--min-contig-len" => options.min_contig_len = parse_number(name, &value)?,
            "-t" | "--num-cpu-threads" => options.num_cpu_threads = parse_number(name, &value)?,
            "--k-min" => {
                options.k_min = parse_number(name, &value)?;
                options.set_list_by_min_max_step = true;
                options.auto_k = false;
            }
            "--k-max" => {
                options.k_max = parse_number(name, &value)?;
                options.set_list_by_min_max_step = true;
                options.auto_k = false;
            }
            "--k-step" => {
                options.k_step = parse_number(name, &value)?;
                options.set_list_by_min_max_step = true;
                options.auto_k = false;
            }
            "--k-list" => {
                options.k_list = value
                    .split(',')
                    .map(|v| parse_number::<usize>(name, v))
                    .collect::<Result<_, _>>()?;
                options.k_list.sort_unstable();
                options.auto_k = false;
                options.set_list_by_min_max_step = false;
            }
            "--min-count" => options.min_count = parse_number(name, &value)?,
            "--max-tip-len" => options.max_tip_len = parse_number(name, &value)?,
            "--merge-level" => {
                let fields = value.split(',').collect::<Vec<_>>();
                if fields.len() != 2 {
                    return Err("--merge-level requires length,similarity".to_string());
                }
                options.merge_len = parse_number::<f64>(name, fields[0])? as i32;
                options.merge_similar = parse_number(name, fields[1])?;
            }
            "--prune-level" => options.prune_level = parse_number(name, &value)?,
            "--prune-depth" => options.prune_depth = parse_number(name, &value)?,
            "--bubble-level" => options.bubble_level = parse_number(name, &value)?,
            "--disconnect-ratio" => options.disconnect_ratio = parse_number(name, &value)?,
            "--low-local-ratio" => options.low_local_ratio = parse_number(name, &value)?,
            "--cleaning-rounds" => options.cleaning_rounds = parse_number(name, &value)?,
            "--tmp-dir" => options.temp_dir = absolute_path(&value)?,
            "--mem-flag" => options.mem_flag = parse_number(name, &value)?,
            "--out-prefix" => options.out_prefix = value,
            "--presets" => options.presets = value,
            "-r" | "--read" => append_paths(&mut options.se, &value)?,
            "-1" => append_paths(&mut options.pe1, &value)?,
            "-2" => append_paths(&mut options.pe2, &value)?,
            "--12" => append_paths(&mut options.pe12, &value)?,
            "-l" | "--max-read-len" | "--gpu-mem" => {
                eprintln!("option {name} is deprecated!");
            }
            _ => unreachable!(),
        }
    }
    Ok(Some(options))
}

fn reject_inline(name: &str, inline: Option<&str>) -> Result<(), String> {
    if inline.is_some() {
        Err(format!("{name} takes no argument"))
    } else {
        Ok(())
    }
}

fn option_value(
    arguments: &[String],
    index: &mut usize,
    inline: Option<&str>,
    name: &str,
) -> Result<String, String> {
    if let Some(value) = inline {
        return Ok(value.to_string());
    }
    let value = arguments
        .get(*index)
        .ok_or_else(|| format!("option {name} requires an argument"))?
        .clone();
    *index += 1;
    Ok(value)
}

fn parse_number<T: std::str::FromStr>(name: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("invalid value for {name}: {value}"))
}

fn append_paths(paths: &mut Vec<PathBuf>, value: &str) -> Result<(), String> {
    for path in value.split(',') {
        paths.push(absolute_path(path)?);
    }
    Ok(())
}

fn absolute_path(value: &str) -> Result<PathBuf, String> {
    let expanded = if value == "~" {
        std::env::var_os("HOME")
            .map(PathBuf::from)
            .ok_or_else(|| "cannot expand ~ without HOME".to_string())?
    } else if let Some(rest) = value.strip_prefix("~/") {
        PathBuf::from(
            std::env::var_os("HOME").ok_or_else(|| "cannot expand ~ without HOME".to_string())?,
        )
        .join(rest)
    } else {
        PathBuf::from(value)
    };
    if expanded.is_absolute() {
        Ok(expanded)
    } else {
        Ok(std::env::current_dir()
            .map_err(|error| error.to_string())?
            .join(expanded))
    }
}

fn usage() -> String {
    USAGE.replace("{max_k}", &MAX_K.to_string())
}

fn check_and_correct_options(options: &mut Options, logger: &mut Logger) -> Result<(), String> {
    if options.memory < 0.0 {
        return Err("-m cannot be less than 0!".to_string());
    }
    if !options.presets.is_empty() {
        options.auto_k = true;
        match options.presets.as_str() {
            "meta-sensitive" => {
                options.min_count = 1;
                options.k_list = vec![21, 29, 39, 49, 59, 69, 79, 89, 99, 109, 119, 129, 141];
                options.set_list_by_min_max_step = false;
            }
            "meta-large" => {
                options.min_count = 1;
                options.k_min = 27;
                options.k_max = 127;
                options.k_step = 10;
                options.set_list_by_min_max_step = true;
            }
            _ => return Err(format!("Invalid preset: {}", options.presets)),
        }
    }
    if options.set_list_by_min_max_step {
        if options.k_step % 2 == 1 {
            return Err("k-step must be even number!".to_string());
        }
        if options.k_step == 0 {
            return Err("k-step must be greater than 0!".to_string());
        }
        if options.k_min > options.k_max {
            return Err("Error: k_min > k_max!".to_string());
        }
        options.k_list.clear();
        let mut k = options.k_min;
        while k < options.k_max {
            options.k_list.push(k);
            k += options.k_step;
        }
        options.k_list.push(options.k_max);
    }
    if options.k_list.is_empty() {
        return Err("k list should not be empty!".to_string());
    }
    if options.k_list[0] < 15 || *options.k_list.last().unwrap() > MAX_K {
        return Err(format!("All k's should be in range [15, {MAX_K}]"));
    }
    if options.k_list.iter().any(|k| k % 2 == 0) {
        return Err("All k must be odd number!".to_string());
    }
    if options
        .k_list
        .windows(2)
        .any(|pair| pair[1].saturating_sub(pair[0]) > 28)
    {
        return Err("--k-step (adjacent k difference) must be <= 28".to_string());
    }
    options.k_min = options.k_list[0];
    options.k_max = *options.k_list.last().unwrap();
    if options.min_count == 0 {
        return Err("--min-count must be greater than 0.".to_string());
    }
    if options.min_count == 1 {
        options.kmin_1pass = true;
        options.no_mercy = true;
    }
    if !(0..=3).contains(&options.prune_level) {
        return Err("--prune-level must be in 0-3.".to_string());
    }
    if options.merge_len < 0 {
        return Err("--merge-level: length must be >= 0".to_string());
    }
    if !(0.0..=1.0).contains(&options.merge_similar) {
        return Err("--merge-level: similarity must be in [0, 1]".to_string());
    }
    if !(0.0..=0.5).contains(&options.disconnect_ratio) {
        return Err("--disconnect-ratio should be in [0, 0.5].".to_string());
    }
    if options.low_local_ratio <= 0.0 || options.low_local_ratio > 0.5 {
        return Err("--low-local-ratio should be in (0, 0.5].".to_string());
    }
    if options.cleaning_rounds <= 0 {
        return Err("--cleaning-rounds must be >= 1".to_string());
    }
    let available = std::thread::available_parallelism()
        .map_err(|error| error.to_string())?
        .get();
    if options.num_cpu_threads > available {
        logger.info(&format!(
            "Maximum number of available CPU thread is {available}. Number of thread is reset to {available}."
        ));
        options.num_cpu_threads = available;
    }
    if options.num_cpu_threads == 0 {
        options.num_cpu_threads = available;
    }
    if options.prune_depth < 0.0 && options.prune_level < 3 {
        options.prune_depth = f64::from(options.min_count);
    }
    if options.bubble_level < 0 {
        logger.info("Reset bubble level to 0.");
        options.bubble_level = 0;
    }
    if options.bubble_level > 2 {
        logger.info("Reset bubble level to 2.");
        options.bubble_level = 2;
    }
    options.host_mem()?;
    Ok(())
}

fn detect_available_mem() -> Result<u64, String> {
    #[cfg(target_os = "macos")]
    {
        let output = Command::new("sysctl")
            .args(["-n", "hw.memsize"])
            .output()
            .map_err(|error| error.to_string())?;
        if !output.status.success() {
            return Err("failed to detect available memory size".to_string());
        }
        return String::from_utf8_lossy(&output.stdout)
            .trim()
            .parse()
            .map_err(|_| "failed to parse hw.memsize".to_string());
    }
    #[cfg(target_os = "linux")]
    {
        let text = fs::read_to_string("/proc/meminfo").map_err(|error| error.to_string())?;
        for line in text.lines() {
            if let Some(value) = line.strip_prefix("MemTotal:") {
                let kib = value
                    .split_whitespace()
                    .next()
                    .ok_or_else(|| "invalid MemTotal".to_string())?
                    .parse::<u64>()
                    .map_err(|_| "invalid MemTotal".to_string())?;
                return Ok(kib * 1024);
            }
        }
        Err("failed to detect available memory size".to_string())
    }
    #[cfg(not(any(target_os = "macos", target_os = "linux")))]
    {
        Err("failed to detect available memory size; specify memory in bytes".to_string())
    }
}

fn find_test_data_path() -> Result<PathBuf, String> {
    let executable = std::env::current_exe().map_err(|error| error.to_string())?;
    let executable_dir = executable.parent().unwrap_or(Path::new("."));
    let source_root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let candidates = [
        executable_dir.join("../test_data"),
        executable_dir.join("../share/megahit/test_data"),
        source_root.join("test_data"),
    ];
    for candidate in candidates {
        if [
            "r1.il.fa.gz",
            "r2.il.fa.bz2",
            "r3_1.fa",
            "r3_2.fa",
            "r4.fa",
            "loop.fa",
        ]
        .iter()
        .all(|name| candidate.join(name).is_file())
        {
            return Ok(candidate);
        }
    }
    Err(format!(
        "Test data not found! Executable path = {}",
        executable_dir.display()
    ))
}

fn check_reads(options: &mut Options) -> Result<(), String> {
    if options.test_mode {
        let test_data = find_test_data_path()?;
        options.pe12 = vec![
            test_data.join("r1.il.fa.gz"),
            test_data.join("r2.il.fa.bz2"),
        ];
        options.pe1 = vec![test_data.join("r3_1.fa")];
        options.pe2 = vec![test_data.join("r3_2.fa")];
        options.se = vec![test_data.join("r4.fa"), test_data.join("loop.fa")];
    }
    if options.pe1.len() != options.pe2.len() {
        return Err("Number of paired-end files not match!".to_string());
    }
    for path in options
        .pe1
        .iter()
        .chain(&options.pe2)
        .chain(&options.se)
        .chain(&options.pe12)
    {
        if !path.exists() {
            return Err(format!("Cannot find file {}", path.display()));
        }
    }
    Ok(())
}

#[derive(Debug)]
enum RunError {
    Fatal(String),
    EarlyTerminate(usize),
}

impl From<String> for RunError {
    fn from(error: String) -> Self {
        Self::Fatal(error)
    }
}

type RunResult<T> = Result<T, RunError>;

struct Logger {
    file: BufWriter<File>,
    verbose: bool,
}

impl Logger {
    fn new(path: &Path, verbose: bool) -> Result<Self, String> {
        let file = File::options()
            .create(true)
            .append(true)
            .open(path)
            .map_err(|error| error.to_string())?;
        Ok(Self {
            file: BufWriter::new(file),
            verbose,
        })
    }

    fn info(&mut self, message: &str) {
        let _ = writeln!(self.file, "{message}");
        let _ = self.file.flush();
        eprintln!("{message}");
    }

    fn debug(&mut self, message: &str) {
        let _ = writeln!(self.file, "{message}");
        let _ = self.file.flush();
        if self.verbose {
            eprintln!("{message}");
        }
    }
}

struct Checkpoint {
    current: usize,
    logged: Option<usize>,
    file: PathBuf,
}

impl Checkpoint {
    fn new(file: PathBuf) -> Self {
        Self {
            current: 0,
            logged: None,
            file,
        }
    }

    fn load(&mut self) -> Result<(), String> {
        self.logged = None;
        if self.file.exists() {
            let mut highest = None;
            for line in fs::read_to_string(&self.file)
                .map_err(|error| error.to_string())?
                .lines()
            {
                let fields = line.split_whitespace().collect::<Vec<_>>();
                if fields.len() == 2 && fields[1] == "done" {
                    if let Ok(checkpoint) = fields[0].parse::<usize>() {
                        highest =
                            Some(highest.map_or(checkpoint, |old: usize| old.max(checkpoint)));
                    }
                }
            }
            self.logged = highest;
        }
        Ok(())
    }

    fn should_run(&self) -> bool {
        self.logged.is_none_or(|logged| self.current > logged)
    }

    fn done(&mut self) -> Result<(), String> {
        let mut file = File::options()
            .create(true)
            .append(true)
            .open(&self.file)
            .map_err(|error| error.to_string())?;
        writeln!(file, "{}\tdone", self.current).map_err(|error| error.to_string())
    }
}

struct Driver {
    options: Options,
    checkpoint: Checkpoint,
    logger: Logger,
    core: PathBuf,
}

impl Driver {
    fn setup(mut options: Options) -> Result<Self, String> {
        if options.out_dir.as_os_str().is_empty() {
            options.out_dir = if options.test_mode {
                unique_directory(&std::env::temp_dir(), "megahit_test_")?
            } else {
                absolute_path("./megahit_out")?
            };
        }
        let option_file = options.option_file_name();
        let continuing = options.continue_mode && option_file.is_file();
        if options.continue_mode && !continuing {
            eprintln!(
                "Cannot find {}, switching to normal mode",
                option_file.display()
            );
            options.continue_mode = false;
        }
        if continuing {
            eprintln!("Continue mode activated. Ignore all options except for -o/--out-dir.");
            options = Options::load(&option_file)?;
            options.continue_mode = true;
        } else {
            if !options.force_overwrite && !options.test_mode && options.out_dir.exists() {
                return Err(format!(
                    "Output directory {} already exists, please change -o to avoid overwriting.",
                    options.out_dir.display()
                ));
            }
            if options.temp_dir.as_os_str().is_empty() {
                options.temp_dir = options.out_dir.join("tmp");
            } else {
                let parent = options.temp_dir.clone();
                fs::create_dir_all(&parent).map_err(|error| error.to_string())?;
                options.temp_dir = unique_directory(&parent, "megahit_tmp_")?;
            }
        }
        fs::create_dir_all(&options.out_dir).map_err(|error| error.to_string())?;
        fs::create_dir_all(&options.temp_dir).map_err(|error| error.to_string())?;
        fs::create_dir_all(options.contig_dir()).map_err(|error| error.to_string())?;
        let mut logger = Logger::new(&options.log_file_name(), options.verbose)?;
        check_and_correct_options(&mut options, &mut logger)?;
        check_reads(&mut options)?;
        let mut checkpoint = Checkpoint::new(options.out_dir.join("checkpoints.txt"));
        if continuing {
            checkpoint.load()?;
        }
        let executable = std::env::current_exe().map_err(|error| error.to_string())?;
        let core = executable
            .parent()
            .unwrap_or(Path::new("."))
            .join(executable_name("megahit_core"));
        if !core.is_file() {
            return Err(format!(
                "Cannot find {}, please build both Rust binaries.",
                core.display()
            ));
        }
        Ok(Self {
            options,
            checkpoint,
            logger,
            core,
        })
    }

    fn checkpoint(
        &mut self,
        operation: impl FnOnce(&mut Options, &mut Logger, &Path) -> RunResult<()>,
    ) -> RunResult<()> {
        if self.checkpoint.should_run() {
            operation(&mut self.options, &mut self.logger, &self.core)?;
            self.checkpoint.done()?;
        } else {
            self.logger
                .debug(&format!("passing check point {}", self.checkpoint.current));
        }
        self.checkpoint.current += 1;
        Ok(())
    }

    fn execute(&mut self) -> RunResult<()> {
        let started = Instant::now();
        self.logger.info(&format!("MEGAHIT {PACKAGE_VERSION}"));
        if self.options.hw_accel {
            self.logger
                .info("Using native Rust core with run-time CPU feature detection");
        } else {
            self.logger
                .info("Using native Rust core without hardware dispatch by request");
        }
        self.options.dump()?;
        self.checkpoint(create_library_file)?;
        self.checkpoint(build_library)?;
        if self.set_max_k_by_lib()? {
            self.logger
                .info(&format!("k-max reset to: {}", self.options.k_max));
        }
        self.logger.info(&format!(
            "Start assembly. Number of CPU threads {}",
            self.options.num_cpu_threads
        ));
        self.logger.info(&format!(
            "k list: {}",
            self.options
                .k_list
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ));
        self.logger
            .info(&format!("Memory used: {}", self.options.host_mem()?));

        self.build_first_graph()?;
        let k_min = self.options.k_min;
        self.assemble(k_min)?;
        let mut current_k = k_min;
        let mut next_index = 0;
        let mut early_terminated = false;
        while current_k < self.options.k_max {
            next_index += 1;
            let next_k = self.options.k_list[next_index];
            if !self.options.no_local {
                self.local_assemble(current_k, next_k)?;
            }
            self.iterate(current_k, next_k - current_k)?;
            if self.options.early_terminated_at == Some(current_k) {
                self.merge_final(current_k)?;
                early_terminated = true;
                break;
            }
            match self.build_graph(next_k, current_k) {
                Ok(()) => {}
                Err(RunError::EarlyTerminate(previous_k)) => {
                    self.options.early_terminated_at = Some(previous_k);
                    self.options.dump()?;
                    self.merge_final(previous_k)?;
                    early_terminated = true;
                    break;
                }
                Err(error) => return Err(error),
            }
            self.assemble(next_k)?;
            current_k = next_k;
        }
        if !early_terminated {
            let final_k = self.options.k_max;
            self.merge_final(final_k)?;
        }
        if !self.options.keep_tmp_files && self.options.temp_dir.exists() {
            fs::remove_dir_all(&self.options.temp_dir).map_err(|error| error.to_string())?;
        }
        File::create(self.options.out_dir.join("done")).map_err(|error| error.to_string())?;
        self.logger.info(&format!(
            "ALL DONE. Time elapsed: {:.6} seconds",
            started.elapsed().as_secs_f64()
        ));
        let _ = self.logger.file.flush();
        if !self.options.keep_tmp_files && self.options.test_mode {
            fs::remove_dir_all(&self.options.out_dir).map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    fn set_max_k_by_lib(&mut self) -> RunResult<bool> {
        if !self.options.auto_k || self.options.k_list.len() == 1 {
            return Ok(false);
        }
        let metadata =
            fs::read_to_string(suffixed_path(&self.options.read_lib_path(), ".lib_info"))
                .map_err(|error| error.to_string())?;
        let mut max_read_len = 0;
        for line in metadata.lines().skip(2).step_by(2) {
            let value = line
                .split_whitespace()
                .nth(2)
                .ok_or_else(|| "invalid read library metadata".to_string())?
                .parse::<usize>()
                .map_err(|_| "invalid maximum read length".to_string())?;
            max_read_len = max_read_len.max(value);
        }
        let new_list = self
            .options
            .k_list
            .iter()
            .copied()
            .filter(|k| *k < max_read_len + 20)
            .collect::<Vec<_>>();
        if new_list.is_empty() || new_list == self.options.k_list {
            return Ok(false);
        }
        self.options.k_min = new_list[0];
        self.options.k_max = *new_list.last().unwrap();
        self.options.k_list = new_list;
        Ok(true)
    }

    fn build_first_graph(&mut self) -> RunResult<()> {
        if self.options.kmin_1pass {
            self.checkpoint(|options, logger, core| {
                let k = options.k_min;
                let mut args = vec![
                    "read2sdbg".to_string(),
                    "-k".to_string(),
                    k.to_string(),
                    "-m".to_string(),
                    options.min_count.to_string(),
                    "--host_mem".to_string(),
                    options.host_mem()?.to_string(),
                    "--mem_flag".to_string(),
                    options.mem_flag.to_string(),
                    "--output_prefix".to_string(),
                    graph_prefix(options, k)?.to_string_lossy().into_owned(),
                    "--num_cpu_threads".to_string(),
                    options.num_cpu_threads.to_string(),
                    "--read_lib_file".to_string(),
                    options.read_lib_path().to_string_lossy().into_owned(),
                ];
                if !options.no_mercy {
                    args.push("--need_mercy".to_string());
                }
                run_core(
                    core,
                    options,
                    logger,
                    args,
                    "Extracting solid (k+1)-mers and building sdbg",
                    false,
                )?;
                if !options.keep_tmp_files {
                    remove_temp_after_build(options, k)?;
                }
                Ok(())
            })
        } else {
            self.checkpoint(|options, logger, core| {
                let args = vec![
                    "count".to_string(),
                    "-k".to_string(),
                    options.k_min.to_string(),
                    "-m".to_string(),
                    options.min_count.to_string(),
                    "--host_mem".to_string(),
                    options.host_mem()?.to_string(),
                    "--mem_flag".to_string(),
                    options.mem_flag.to_string(),
                    "--output_prefix".to_string(),
                    graph_prefix(options, options.k_min)?
                        .to_string_lossy()
                        .into_owned(),
                    "--num_cpu_threads".to_string(),
                    options.num_cpu_threads.to_string(),
                    "--read_lib_file".to_string(),
                    options.read_lib_path().to_string_lossy().into_owned(),
                ];
                run_core(
                    core,
                    options,
                    logger,
                    args,
                    "Extract solid (k+1)-mers",
                    false,
                )
            })?;
            self.build_graph(self.options.k_min, 0)
        }
    }

    fn build_graph(&mut self, k: usize, from: usize) -> RunResult<()> {
        self.checkpoint(move |options, logger, core| {
            let prefix = graph_prefix(options, k)?;
            let mut args = vec![
                "seq2sdbg".to_string(),
                "--host_mem".to_string(),
                options.host_mem()?.to_string(),
                "--mem_flag".to_string(),
                options.mem_flag.to_string(),
                "--output_prefix".to_string(),
                prefix.to_string_lossy().into_owned(),
                "--num_cpu_threads".to_string(),
                options.num_cpu_threads.to_string(),
                "-k".to_string(),
                k.to_string(),
                "--kmer_from".to_string(),
                from.to_string(),
            ];
            let mut file_size = 0_u64;
            let edge_zero = suffixed_path(&prefix, ".edges.0");
            if edge_zero.exists() {
                args.push("--input_prefix".to_string());
                args.push(prefix.to_string_lossy().into_owned());
                let mut thread = 0;
                loop {
                    let path = suffixed_path(&prefix, &format!(".edges.{thread}"));
                    if !path.exists() {
                        break;
                    }
                    file_size += path.metadata().map_err(|error| error.to_string())?.len();
                    thread += 1;
                }
            }
            let contig = contig_prefix(options, from);
            for (flag, suffix) in [
                ("--addi_contig", ".addi.fa"),
                ("--local_contig", ".local.fa"),
            ] {
                let path = suffixed_path(&contig, suffix);
                if path.exists() {
                    args.push(flag.to_string());
                    args.push(path.to_string_lossy().into_owned());
                    file_size += path.metadata().map_err(|error| error.to_string())?.len();
                }
            }
            let contigs = suffixed_path(&contig, ".contigs.fa");
            if contigs.exists() {
                args.push("--contig".to_string());
                args.push(contigs.to_string_lossy().into_owned());
                args.push("--bubble".to_string());
                args.push(
                    suffixed_path(&contig, ".bubble_seq.fa")
                        .to_string_lossy()
                        .into_owned(),
                );
            }
            if file_size == 0 && from != 0 {
                return Err(RunError::EarlyTerminate(from));
            }
            if !options.no_mercy && k == options.k_min {
                args.push("--need_mercy".to_string());
            }
            run_core(
                core,
                options,
                logger,
                args,
                &format!("Build graph for k = {k}"),
                false,
            )?;
            if !options.keep_tmp_files {
                remove_temp_after_build(options, k)?;
            }
            Ok(())
        })
    }

    fn assemble(&mut self, k: usize) -> RunResult<()> {
        self.checkpoint(move |options, logger, core| {
            let mut min_standalone = (options.k_max * 3 - 1)
                .min((options.min_contig_len as f64 * 1.5) as usize)
                .max(options.min_contig_len);
            if options.max_tip_len >= 0 {
                min_standalone =
                    (options.max_tip_len as usize + options.k_max - 1).max(options.min_contig_len);
            }
            let max_tip_len = if options.max_tip_len == -1
                && (k * 3 - 1) as f64 > options.min_contig_len as f64 * 1.5
            {
                ((options.min_contig_len as f64 * 1.5 + 1.0 - k as f64) as i32).max(1)
            } else {
                options.max_tip_len
            };
            let mut args = vec![
                "assemble".to_string(),
                "-s".to_string(),
                graph_prefix(options, k)?.to_string_lossy().into_owned(),
                "-o".to_string(),
                contig_prefix(options, k).to_string_lossy().into_owned(),
                "-t".to_string(),
                options.num_cpu_threads.to_string(),
                "--min_standalone".to_string(),
                min_standalone.to_string(),
                "--prune_level".to_string(),
                options.prune_level.to_string(),
                "--merge_len".to_string(),
                options.merge_len.to_string(),
                "--merge_similar".to_string(),
                options.merge_similar.to_string(),
                "--cleaning_rounds".to_string(),
                options.cleaning_rounds.to_string(),
                "--disconnect_ratio".to_string(),
                options.disconnect_ratio.to_string(),
                "--low_local_ratio".to_string(),
                options.low_local_ratio.to_string(),
                "--min_depth".to_string(),
                options.prune_depth.to_string(),
                "--bubble_level".to_string(),
                options.bubble_level.to_string(),
                "--max_tip_len".to_string(),
                max_tip_len.to_string(),
            ];
            if k < options.k_max {
                args.push("--careful_bubble".to_string());
            }
            if k == options.k_max {
                args.push("--is_final_round".to_string());
            }
            if options.no_local {
                args.push("--output_standalone".to_string());
            }
            run_core(
                core,
                options,
                logger,
                args,
                &format!("Assemble contigs from SdBG for k = {k}"),
                false,
            )?;
            if !options.keep_tmp_files && k != options.k_max {
                remove_temp_after_assemble(options, k)?;
            }
            Ok(())
        })
    }

    fn local_assemble(&mut self, k: usize, next_k: usize) -> RunResult<()> {
        self.checkpoint(move |options, logger, core| {
            let contig = contig_prefix(options, k);
            let args = vec![
                "local".to_string(),
                "-c".to_string(),
                suffixed_path(&contig, ".contigs.fa")
                    .to_string_lossy()
                    .into_owned(),
                "-l".to_string(),
                options.read_lib_path().to_string_lossy().into_owned(),
                "-t".to_string(),
                options.num_cpu_threads.to_string(),
                "-o".to_string(),
                suffixed_path(&contig, ".local.fa")
                    .to_string_lossy()
                    .into_owned(),
                "--kmax".to_string(),
                next_k.to_string(),
            ];
            run_core(
                core,
                options,
                logger,
                args,
                &format!("Local assembly for k = {k}"),
                false,
            )
        })
    }

    fn iterate(&mut self, k: usize, step: usize) -> RunResult<()> {
        self.checkpoint(move |options, logger, core| {
            let contig = contig_prefix(options, k);
            let args = vec![
                "iterate".to_string(),
                "-c".to_string(),
                suffixed_path(&contig, ".contigs.fa")
                    .to_string_lossy()
                    .into_owned(),
                "-b".to_string(),
                suffixed_path(&contig, ".bubble_seq.fa")
                    .to_string_lossy()
                    .into_owned(),
                "-t".to_string(),
                options.num_cpu_threads.to_string(),
                "-k".to_string(),
                k.to_string(),
                "-s".to_string(),
                step.to_string(),
                "-o".to_string(),
                graph_prefix(options, k + step)?
                    .to_string_lossy()
                    .into_owned(),
                "-r".to_string(),
                suffixed_path(&options.read_lib_path(), ".bin")
                    .to_string_lossy()
                    .into_owned(),
            ];
            run_core(
                core,
                options,
                logger,
                args,
                &format!("Extract iterative edges from k = {k} to {}", k + step),
                false,
            )
        })
    }

    fn merge_final(&mut self, final_k: usize) -> RunResult<()> {
        self.checkpoint(move |options, logger, _core| {
            logger.info("Merging to output final contigs");
            let mut inputs = fs::read_dir(options.contig_dir())
                .map_err(|error| error.to_string())?
                .map(|entry| {
                    entry
                        .map(|entry| entry.path())
                        .map_err(|error| error.to_string())
                })
                .collect::<Result<Vec<_>, String>>()?;
            inputs.retain(|path| {
                path.file_name()
                    .is_some_and(|name| name.to_string_lossy().ends_with(".final.contigs.fa"))
            });
            inputs.sort();
            inputs.push(suffixed_path(
                &contig_prefix(options, final_k),
                ".contigs.fa",
            ));
            filter_final_contigs(options, &inputs)
        })
    }
}

fn executable_name(stem: &str) -> OsString {
    let mut name = OsString::from(stem);
    name.push(std::env::consts::EXE_SUFFIX);
    name
}

fn unique_directory(parent: &Path, prefix: &str) -> Result<PathBuf, String> {
    let timestamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(|error| error.to_string())?
        .as_nanos();
    for _ in 0..1000 {
        let id = UNIQUE_ID.fetch_add(1, Ordering::Relaxed);
        let path = parent.join(format!("{prefix}{timestamp}-{}-{id}", std::process::id()));
        match fs::create_dir(&path) {
            Ok(()) => return Ok(path),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(error) => return Err(error.to_string()),
        }
    }
    Err(format!(
        "failed to create unique directory under {}",
        parent.display()
    ))
}

fn graph_prefix(options: &Options, k: usize) -> Result<PathBuf, String> {
    let directory = options.temp_dir.join(format!("k{k}"));
    fs::create_dir_all(&directory).map_err(|error| error.to_string())?;
    Ok(directory.join(k.to_string()))
}

fn contig_prefix(options: &Options, k: usize) -> PathBuf {
    options.contig_dir().join(format!("k{k}"))
}

fn suffixed_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = OsString::from(prefix.as_os_str());
    path.push(suffix);
    PathBuf::from(path)
}

fn create_library_file(options: &mut Options, _logger: &mut Logger, _core: &Path) -> RunResult<()> {
    let mut library =
        BufWriter::new(File::create(options.read_lib_path()).map_err(|error| error.to_string())?);
    for path in &options.pe12 {
        writeln!(library, "{}", path.display()).map_err(|error| error.to_string())?;
        writeln!(library, "interleaved {}", path.display()).map_err(|error| error.to_string())?;
    }
    for (first, second) in options.pe1.iter().zip(&options.pe2) {
        writeln!(library, "{},{}", first.display(), second.display())
            .map_err(|error| error.to_string())?;
        writeln!(library, "pe {} {}", first.display(), second.display())
            .map_err(|error| error.to_string())?;
    }
    for path in &options.se {
        writeln!(library, "{}", path.display()).map_err(|error| error.to_string())?;
        writeln!(library, "se {}", path.display()).map_err(|error| error.to_string())?;
    }
    library.flush().map_err(|error| error.to_string())?;
    Ok(())
}

fn build_library(options: &mut Options, logger: &mut Logger, core: &Path) -> RunResult<()> {
    let args = vec![
        "buildlib".to_string(),
        options.read_lib_path().to_string_lossy().into_owned(),
        options.read_lib_path().to_string_lossy().into_owned(),
    ];
    run_core(
        core,
        options,
        logger,
        args,
        "Convert reads to binary library",
        true,
    )
}

fn run_core(
    core: &Path,
    options: &Options,
    logger: &mut Logger,
    args: Vec<String>,
    message: &str,
    verbose: bool,
) -> RunResult<()> {
    let started = Instant::now();
    logger.info(message);
    logger.debug(&format!("command {} {}", core.display(), args.join(" ")));
    let mut child = Command::new(core)
        .args(&args)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|error| error.to_string())?;
    let stderr = child
        .stderr
        .take()
        .ok_or_else(|| "failed to capture core stderr".to_string())?;
    for line in BufReader::new(stderr).lines() {
        let line = line.map_err(|error| error.to_string())?;
        if verbose || options.verbose {
            logger.info(&line);
        } else {
            logger.debug(&line);
        }
    }
    let status = child.wait().map_err(|error| error.to_string())?;
    if !status.success() {
        return Err(RunError::Fatal(format!(
            "Core command failed with {status}: {} {}",
            core.display(),
            args.join(" ")
        )));
    }
    logger.info(&format!(
        "{message}. Core time elapsed: {:.6} seconds",
        started.elapsed().as_secs_f64()
    ));
    Ok(())
}

fn remove_if_exists(path: PathBuf) -> Result<(), String> {
    match fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.to_string()),
    }
}

fn remove_temp_after_build(options: &Options, k: usize) -> Result<(), String> {
    let prefix = graph_prefix(options, k)?;
    for thread in 0..options.num_cpu_threads {
        remove_if_exists(suffixed_path(&prefix, &format!(".edges.{thread}")))?;
    }
    for file in 0..64 {
        remove_if_exists(suffixed_path(&prefix, &format!(".mercy_cand.{file}")))?;
    }
    for thread in 0..options.num_cpu_threads {
        remove_if_exists(suffixed_path(&prefix, &format!(".mercy.{thread}")))?;
    }
    remove_if_exists(suffixed_path(&prefix, ".cand"))
}

fn remove_temp_after_assemble(options: &Options, k: usize) -> Result<(), String> {
    let prefix = graph_prefix(options, k)?;
    for extension in ["w", "last", "isd", "dn", "f", "mul", "mul2"] {
        remove_if_exists(suffixed_path(&prefix, &format!(".{extension}")))?;
    }
    for thread in 0..options.num_cpu_threads {
        remove_if_exists(suffixed_path(&prefix, &format!(".sdbg.{thread}")))?;
    }
    Ok(())
}

fn filter_final_contigs(options: &Options, inputs: &[PathBuf]) -> RunResult<()> {
    let output = File::create(options.final_contig_name()).map_err(|error| error.to_string())?;
    let mut output = BufWriter::new(output);
    let mut lengths = Vec::new();
    for path in inputs {
        let file = File::open(path)
            .map_err(|error| format!("failed to open {}: {error}", path.display()))?;
        let mut reader = FastxReader::new(BufReader::new(file));
        while let Some(record) = reader.next_record()? {
            if record.sequence.len() < options.min_contig_len {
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
    }
    output.flush().map_err(|error| error.to_string())?;
    let total: usize = lengths.iter().sum();
    let shortest = lengths.iter().min().copied().unwrap_or(0);
    let longest = lengths.iter().max().copied().unwrap_or(0);
    let average = if lengths.is_empty() {
        0
    } else {
        total / lengths.len()
    };
    lengths.sort_unstable_by_key(|length| std::cmp::Reverse(*length));
    let mut cumulative = 0;
    let mut n50 = 0;
    for length in &lengths {
        cumulative += length;
        if cumulative as f64 >= total as f64 * 0.5 {
            n50 = *length;
            break;
        }
    }
    eprintln!(
        "{} contigs, total {total} bp, min {shortest} bp, max {longest} bp, avg {average} bp, N50 {n50} bp",
        lengths.len()
    );
    Ok(())
}
