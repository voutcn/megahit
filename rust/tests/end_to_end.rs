use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

struct TestDir(PathBuf);

impl TestDir {
    fn new(name: &str) -> Self {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = env::temp_dir().join(format!(
            "megahit-rust-{name}-{}-{nonce}",
            std::process::id()
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run_megahit(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_megahit"))
        .args(args)
        .env("LC_ALL", "C")
        .env("MEGAHIT_NUM_MERCY_FACTOR", "1.0")
        .env("OMP_DYNAMIC", "FALSE")
        .env("PYTHONHASHSEED", "0")
        .env("TZ", "UTC")
        .output()
        .unwrap()
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "megahit failed\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn fasta_multiset(path: &Path) -> BTreeMap<(Vec<u8>, Vec<u8>, Vec<u8>), usize> {
    let bytes = fs::read(path).unwrap();
    let mut records = BTreeMap::new();
    let mut lines = bytes.split(|byte| *byte == b'\n');
    let mut current = None::<(Vec<u8>, Vec<u8>, Vec<u8>)>;
    for line in &mut lines {
        if let Some(header) = line.strip_prefix(b">") {
            if let Some(record) = current.take() {
                *records.entry(record).or_insert(0) += 1;
            }
            let split = header
                .iter()
                .position(|byte| byte.is_ascii_whitespace())
                .unwrap_or(header.len());
            current = Some((
                header[..split].to_vec(),
                header[split..]
                    .iter()
                    .copied()
                    .filter(|b| !b.is_ascii_whitespace())
                    .collect(),
                Vec::new(),
            ));
        } else if !line.is_empty() {
            current
                .as_mut()
                .unwrap_or_else(|| panic!("sequence before header in {}", path.display()))
                .2
                .extend_from_slice(line);
        }
    }
    if let Some(record) = current {
        *records.entry(record).or_insert(0) += 1;
    }
    records
}

fn assert_intermediate_identity(first: &Path, second: &Path) {
    let first_dir = first.join("intermediate_contigs");
    let second_dir = second.join("intermediate_contigs");
    let mut names = fs::read_dir(&first_dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name())
        .collect::<Vec<_>>();
    names.sort();
    let mut second_names = fs::read_dir(&second_dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name())
        .collect::<Vec<_>>();
    second_names.sort();
    assert_eq!(names, second_names);

    for name in names {
        let name = name.to_string_lossy();
        let first_path = first_dir.join(name.as_ref());
        let second_path = second_dir.join(name.as_ref());
        if name.ends_with(".local.fa") || name.ends_with(".bubble_seq.fa") {
            assert_eq!(
                fasta_multiset(&first_path),
                fasta_multiset(&second_path),
                "record multiset differs for {name}"
            );
        } else {
            assert_eq!(
                fs::read(&first_path).unwrap(),
                fs::read(&second_path).unwrap(),
                "stable artifact differs for {name}"
            );
        }
    }
}

#[test]
fn native_core_log_describes_compile_time_cpu_targeting() {
    let scratch = TestDir::new("native-cpu-mode");
    let output = scratch.0.join("out");
    assert_success(&run_megahit(&[
        "--test",
        "--keep-tmp-files",
        "-t",
        "4",
        "-o",
        &output.to_string_lossy(),
    ]));
    let log = fs::read_to_string(output.join("log")).unwrap();
    assert!(log.contains("compile-time CPU targeting"), "{log}");
    assert!(!log.contains("run-time CPU feature detection"), "{log}");
}

#[test]
fn bundled_test_is_repeatable_and_resumable() {
    let scratch = TestDir::new("bundled");
    let first = scratch.0.join("first");
    let second = scratch.0.join("second");
    for output in [&first, &second] {
        let output = output.to_string_lossy().into_owned();
        assert_success(&run_megahit(&[
            "--test",
            "--keep-tmp-files",
            "-t",
            "4",
            "-o",
            &output,
        ]));
    }

    let first_final = fs::read(first.join("final.contigs.fa")).unwrap();
    assert_eq!(
        first_final,
        fs::read(second.join("final.contigs.fa")).unwrap()
    );
    assert!(first_final.starts_with(b">k"));
    assert_intermediate_identity(&first, &second);

    fs::remove_dir_all(first.join("tmp/k21")).unwrap();
    fs::remove_file(first.join("done")).unwrap();
    let first_arg = first.to_string_lossy().into_owned();
    assert_success(&run_megahit(&["--continue", "-o", &first_arg]));
    assert!(first.join("done").is_file());
    assert_eq!(
        first_final,
        fs::read(first.join("final.contigs.fa")).unwrap()
    );
}

#[test]
fn one_pass_kmin_builds_the_bundled_contigs() {
    let scratch = TestDir::new("one-pass");
    let output = scratch.0.join("out");
    let output_arg = output.to_string_lossy().into_owned();
    assert_success(&run_megahit(&[
        "--test",
        "--kmin-1pass",
        "--k-list",
        "21",
        "--keep-tmp-files",
        "-t",
        "4",
        "-o",
        &output_arg,
    ]));
    let final_contigs = fs::read(output.join("final.contigs.fa")).unwrap();
    assert!(final_contigs.starts_with(b">k"));
    assert!(output.join("tmp/k21/21.sdbg.0").is_file());
}

#[test]
fn continue_without_checkpoint_file_restarts_instead_of_skipping_everything() {
    let scratch = TestDir::new("missing-checkpoints");
    let output = scratch.0.join("out");
    let output_arg = output.to_string_lossy().into_owned();
    let args = [
        "--test",
        "--k-list",
        "21",
        "--keep-tmp-files",
        "-t",
        "4",
        "-o",
        &output_arg,
    ];
    assert_success(&run_megahit(&args));
    let expected = fs::read(output.join("final.contigs.fa")).unwrap();
    fs::remove_file(output.join("checkpoints.txt")).unwrap();
    fs::remove_file(output.join("final.contigs.fa")).unwrap();
    fs::remove_file(output.join("done")).unwrap();
    fs::remove_dir_all(output.join("tmp/k21")).unwrap();

    assert_success(&run_megahit(&["--continue", "-o", &output_arg]));
    assert_eq!(expected, fs::read(output.join("final.contigs.fa")).unwrap());
}

#[test]
#[ignore = "requires three fresh native benchmark runs and Docker QUAST"]
fn real_datasets_match_accepted_cpp_baseline_and_speed_gate() {
    let run_set = env::var("MEGAHIT_RUST_RUN_SET").expect(
        "set MEGAHIT_RUST_RUN_SET after `python3 benchmark/rust_benchmark.py execute --run-set NAME`",
    );
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let output = Command::new("python3")
        .arg(root.join("benchmark/rust_benchmark.py"))
        .args(["verify", "--run-set", &run_set])
        .current_dir(root)
        .output()
        .unwrap();
    assert_success(&output);
}
