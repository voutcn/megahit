use megahit::contig_output::output_contigs;
use megahit::pruning::{remove_sdbg_tips, remove_sdbg_tips_with_pool};
use megahit::read_lib::SequenceLibCollection;
use megahit::read_to_sdbg::{Read2SdbgOptions, run as run_read2sdbg};
use megahit::sdbg::Sdbg;
use megahit::sequence::parse_fastx;
use megahit::unitig_graph::{AdapterList, UnitigGraph, VertexAdapter, validate_vertex_count};
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

const TOY_RECORDS: &str = "64080 0 0 2 1 0
59715 0 8 1 0 0
58618 0 10 1 0 0
42254 0 12 1 0 0
37945 0 14 1 0 0
37865 0 16 1 0 0
20708 0 18 1 0 0
20389 0 20 1 0 0
17299 0 22 1 0 0
16020 0 24 1 0 0
14654 0 26 1 0 0
3663 0 28 1 0 0";
const TOY_DATA: &str = "2104000050fa100414041104140413041404130413041204120411041202";
const LOOP_RECORDS: &str = "58569 0 0 1 0 0
58476 0 2 1 0 0
52806 0 4 1 0 0
51662 0 6 1 0 0
51654 0 8 1 0 0
50916 0 10 1 0 0
47410 0 12 1 0 0
45683 0 14 1 0 0
40164 0 16 1 0 0
40046 0 18 1 0 0
37671 0 20 1 0 0
37298 0 22 1 0 0
29585 0 24 1 0 0
29113 0 26 1 0 0
28236 0 28 1 0 0
27804 0 30 1 0 0
19612 0 32 1 0 0
18121 0 34 1 0 0
14619 0 36 1 0 0
12913 0 38 1 0 0
10041 0 40 1 0 0
10011 0 42 1 0 0
7059 0 44 1 0 0
6951 0 46 1 0 0";
const LOOP_DATA: &str = "130111011201130111011201120112011101110114011401130113011101110113011301140112011401140114011201";
const TOY_FOLDED: &str = ">k9_0 flag=1 multi=3.8182 len=15
AACCGGTTACGTAAC
";
const LOOP_CONTIG: &str = ">k9_0 flag=3 multi=1.0000 len=21
GTGCATCGATACGTGCATCGA
";
const BRANCH_UNPRUNED: &str = ">k9_0 flag=0 multi=11.0000 len=15
TTGACCGTAGCTGAC
>k9_1 flag=0 multi=10.0000 len=19
GTAGCTGACAGCTATGGAC
>k9_2 flag=0 multi=1.0000 len=19
GTAGCTGACGGCTATGGAC
>k9_3 flag=0 multi=11.0000 len=15
GCTATGGACCATGCA
";
const BRANCH_PRUNED: &str = ">k9_0 flag=1 multi=10.5455 len=31
TTGACCGTAGCTGACAGCTATGGACCATGCA
";
const BRANCH_ADDITIONAL: &str = ">k9_0 flag=1 multi=1.0000 len=31
TTGACCGTAGCTGACAGCTATGGACCATGCA
";
const BRANCH_WEAK_LINKS: &str = ">k9_0 flag=1 multi=10.5455 len=31
TTGACCGTAGCTGACAGCTATGGACCATGCA
>k9_1 flag=1 multi=1.0000 len=17
TCCATAGCCGTCAGCTA
";
const CAREFUL_BUBBLES: &str = ">k9_0 flag=0 multi=3.0000 len=15
TTGACCGTAGCTGAC
>k9_0 flag=0 multi=1.0000 len=19
GTAGCTGACGGCTATGGAC
>k9_0 flag=0 multi=3.0000 len=15
GCTATGGACCATGCA
";
const CAREFUL_PRUNED: &str = ">k9_0 flag=1 multi=2.5455 len=31
TTGACCGTAGCTGACAGCTATGGACCATGCA
";
const K255_CONTIG: &str = ">k255_0 flag=1 multi=1.0000 len=300
AGACGTGCTCTGCTATAGACGAGCCCGAGGTAAGTGAGATACCGTGAATTGCGAGTGTGCGTTGAGTAGGAGACATGGTCCTACTAATATCTAGCAGGTTCTTGAGGTGCGCGCGTTACATCAGGAAGCCCCCACGGTGCAGGGGACGTGTCCGGACCCAATGACTACGTGAGACCCATCAAGCAGGGCGCCCAGACCTGCAGACCAAAACGATGGGCTGTAAATGTGCCCGCGGTCAAGCACGTTTCTCAGACAATGCGTATACACTGTTACTCAACTAGTCGCAATCGGGATTAATGA
";

static NEXT_TEMP_DIR: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "megahit-assembly-{}-{}",
            std::process::id(),
            NEXT_TEMP_DIR.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn hex_bytes(hex: &str) -> Vec<u8> {
    assert_eq!(hex.len() % 2, 0);
    hex.as_bytes()
        .chunks_exact(2)
        .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
        .collect()
}

fn suffixed(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = prefix.as_os_str().to_os_string();
    path.push(suffix);
    path.into()
}

fn write_sdbg(prefix: &Path, records: &str, data_hex: &str) {
    let mut metadata = String::from("k 9\nwords_per_tip_label 1\nnum_buckets 65536\nnum_files 1\n");
    for line in records.lines() {
        metadata.push_str(line);
        metadata.push('\n');
    }
    let null = usize::MAX.to_string();
    for _ in records.lines().count()..65536 {
        writeln!(metadata, "{null} {null} 0 0 0 0").unwrap();
    }
    fs::write(suffixed(prefix, ".sdbg_info"), metadata).unwrap();
    fs::write(suffixed(prefix, ".sdbg.0"), hex_bytes(data_hex)).unwrap();
}

fn build_library(path: &Path, reads: &[Vec<u8>]) {
    let fasta = path.with_extension("fa");
    let mut input = Vec::new();
    for (index, read) in reads.iter().enumerate() {
        writeln!(input, ">read{index}").unwrap();
        input.extend_from_slice(read);
        input.push(b'\n');
    }
    fs::write(&fasta, input).unwrap();
    let config = path.with_extension("lib");
    fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
    SequenceLibCollection::build(&config, path).unwrap();
}

fn build_graph(library: &Path, output: &Path, reads: &[Vec<u8>], k: usize) {
    build_library(library, reads);
    run_read2sdbg(&Read2SdbgOptions {
        k,
        solid_threshold: 1,
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        read_lib_file: library.to_path_buf(),
        output_prefix: output.to_path_buf(),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();
}

fn branch_reads() -> Vec<Vec<u8>> {
    let mut reads = vec![b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec(); 10];
    reads.push(b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec());
    reads
}

fn core(command: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg(command)
        .args(args)
        .output()
        .unwrap()
}

fn assemble(graph: &Path, output: &Path, threads: usize, extra: &[&str]) -> Output {
    let graph = graph.to_str().unwrap();
    let output_prefix = output.to_str().unwrap();
    let threads = threads.to_string();
    let mut args = vec!["-s", graph, "-o", output_prefix, "-t", &threads];
    args.extend_from_slice(extra);
    core("assemble", &args)
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "stdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn assert_file(prefix: &Path, suffix: &str, expected: &str) {
    assert_eq!(
        fs::read_to_string(suffixed(prefix, suffix)).unwrap(),
        expected,
        "{suffix}"
    );
}

fn decoded_fasta_multiset(input: &[u8]) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    let mut records = parse_fastx(input)
        .unwrap()
        .into_iter()
        .map(|record| (record.name, record.comment, record.sequence))
        .collect::<Vec<_>>();
    records.sort();
    records
}

fn assert_bubble_file(prefix: &Path, expected: &str) {
    let actual = fs::read(suffixed(prefix, ".bubble_seq.fa")).unwrap();
    assert_eq!(
        decoded_fasta_multiset(&actual),
        decoded_fasta_multiset(expected.as_bytes())
    );
}

#[test]
fn bubble_multiset_accepts_reordering_and_rejects_record_changes() {
    const A: &str = ">k9_0 flag=0 multi=1.0000 len=3\nAAA\n";
    const B: &str = ">k9_1 flag=0 multi=2.0000 len=3\nCCC\n";
    const CHANGED_A: &str = ">k9_0 flag=0 multi=1.0000 len=3\nAAC\n";
    let expected = decoded_fasta_multiset(format!("{A}{B}{A}").as_bytes());
    assert_eq!(
        expected,
        decoded_fasta_multiset(format!("{A}{A}{B}").as_bytes())
    );
    assert_ne!(
        expected,
        decoded_fasta_multiset(format!("{CHANGED_A}{B}{A}").as_bytes())
    );
    assert_ne!(
        expected,
        decoded_fasta_multiset(format!("{A}{B}{B}").as_bytes())
    );
}

#[test]
fn read_to_sdbg_and_assemble_k1_support_short_and_empty_inputs() {
    let temp = TempDir::new();
    let library = temp.path("k1-library");
    let graph = temp.path("k1-graph");
    let mut reads = vec![b"ACGA".to_vec(); 4];
    reads.push(b"A".to_vec());
    reads.push(b"AC".to_vec());
    build_graph(&library, &graph, &reads, 1);
    let first = temp.path("k1-assembly-first");
    let second = temp.path("k1-assembly-second");
    for output in [&first, &second] {
        assert_success(&assemble(
            &graph,
            output,
            2,
            &["--min_standalone", "1", "--prune_level", "0"],
        ));
    }
    let first_bytes = fs::read(suffixed(&first, ".contigs.fa")).unwrap();
    let second_bytes = fs::read(suffixed(&second, ".contigs.fa")).unwrap();
    assert_eq!(first_bytes, second_bytes);
    let records = parse_fastx(&first_bytes).unwrap();
    assert_eq!(records.len(), 2);
    let mut canonical = records
        .iter()
        .map(|record| {
            let mut reverse = record.sequence.clone();
            reverse.reverse();
            for base in &mut reverse {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => panic!("invalid base {other}"),
                };
            }
            if reverse < record.sequence {
                reverse
            } else {
                record.sequence.clone()
            }
        })
        .collect::<Vec<_>>();
    canonical.sort();
    assert_eq!(
        canonical,
        vec![b"CG".to_vec(), b"GAC".to_vec()],
        "AC and TC converge on CG, so CG is isolated while GA and AC form GAC"
    );

    let mut edges = records
        .iter()
        .flat_map(|record| {
            let forward = record.sequence.windows(2).collect::<Vec<_>>();
            let mut reverse = record.sequence.clone();
            reverse.reverse();
            for base in &mut reverse {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => panic!("invalid base {other}"),
                };
            }
            let mut edges = forward
                .into_iter()
                .map(|edge| edge.to_vec())
                .collect::<Vec<_>>();
            edges.extend(reverse.windows(2).map(|edge| edge.to_vec()));
            edges
        })
        .collect::<Vec<_>>();
    edges.sort();
    edges.dedup();
    assert_eq!(
        edges,
        [b"AC", b"CG", b"GA", b"GT", b"TC"].map(|edge| edge.to_vec())
    );

    let empty_library = temp.path("k1-empty-library");
    let empty_graph = temp.path("k1-empty-graph");
    build_graph(&empty_library, &empty_graph, &[], 1);
    let empty_output = temp.path("k1-empty-assembly");
    assert_success(&assemble(
        &empty_graph,
        &empty_output,
        2,
        &["--min_standalone", "1", "--prune_level", "0"],
    ));
    assert!(
        fs::read(suffixed(&empty_output, ".contigs.fa"))
            .unwrap()
            .is_empty()
    );
}

#[test]
fn k1_branched_reads_preserve_unitig_boundaries_and_repeatability() {
    let temp = TempDir::new();
    let library = temp.path("k1-branched-library");
    let graph = temp.path("k1-branched-graph");
    build_library(
        &library,
        &[
            b"ACGA".to_vec(),
            b"ACGA".to_vec(),
            b"ACTA".to_vec(),
            b"ACTA".to_vec(),
        ],
    );
    run_read2sdbg(&Read2SdbgOptions {
        k: 1,
        solid_threshold: 1,
        host_mem: 1_000_000_000.0,
        n_threads: 2,
        read_lib_file: library,
        output_prefix: graph.clone(),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();

    let first = temp.path("k1-branched-first");
    let second = temp.path("k1-branched-second");
    for output in [&first, &second] {
        assert_success(&assemble(
            &graph,
            output,
            2,
            &["--min_standalone", "1", "--prune_level", "0"],
        ));
    }
    let first_bytes = fs::read(suffixed(&first, ".contigs.fa")).unwrap();
    let second_bytes = fs::read(suffixed(&second, ".contigs.fa")).unwrap();
    assert_eq!(first_bytes, second_bytes);
    let records = parse_fastx(&first_bytes).unwrap();
    assert_eq!(records.len(), 5);
    assert!(records.iter().all(|record| record.sequence.len() == 2));
    let mut canonical = records
        .into_iter()
        .map(|record| {
            let mut reverse = record.sequence.clone();
            reverse.reverse();
            for base in &mut reverse {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => panic!("invalid base {other}"),
                };
            }
            if reverse < record.sequence {
                reverse
            } else {
                record.sequence
            }
        })
        .collect::<Vec<_>>();
    canonical.sort();
    assert_eq!(
        canonical,
        [b"AC", b"AG", b"CG", b"GA", b"TA"].map(|sequence| sequence.to_vec())
    );
}

#[test]
fn k1_convergent_reads_preserve_alternative_paths_and_repeatability() {
    let temp = TempDir::new();
    let library = temp.path("k1-convergent-library");
    let graph = temp.path("k1-convergent-graph");
    build_library(
        &library,
        &[
            b"ACGA".to_vec(),
            b"ACGA".to_vec(),
            b"TCGA".to_vec(),
            b"TCGA".to_vec(),
        ],
    );
    run_read2sdbg(&Read2SdbgOptions {
        k: 1,
        solid_threshold: 1,
        host_mem: 1_000_000_000.0,
        n_threads: 2,
        read_lib_file: library,
        output_prefix: graph.clone(),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();

    let first = temp.path("k1-convergent-first");
    let second = temp.path("k1-convergent-second");
    for output in [&first, &second] {
        assert_success(&assemble(
            &graph,
            output,
            2,
            &["--min_standalone", "1", "--prune_level", "0"],
        ));
    }
    let first_bytes = fs::read(suffixed(&first, ".contigs.fa")).unwrap();
    let second_bytes = fs::read(suffixed(&second, ".contigs.fa")).unwrap();
    assert_eq!(first_bytes, second_bytes);
    let records = parse_fastx(&first_bytes).unwrap();
    assert_eq!(records.len(), 2);
    let mut canonical = records
        .iter()
        .map(|record| {
            let mut reverse = record.sequence.clone();
            reverse.reverse();
            for base in &mut reverse {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => panic!("invalid base {other}"),
                };
            }
            if reverse < record.sequence {
                reverse
            } else {
                record.sequence.clone()
            }
        })
        .collect::<Vec<_>>();
    canonical.sort();
    assert_eq!(canonical, vec![b"CG".to_vec(), b"GAC".to_vec()]);

    let mut edges = records
        .iter()
        .flat_map(|record| {
            let forward = record.sequence.windows(2).collect::<Vec<_>>();
            let mut reverse = record.sequence.clone();
            reverse.reverse();
            for base in &mut reverse {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => panic!("invalid base {other}"),
                };
            }
            let mut edges = forward
                .into_iter()
                .map(|edge| edge.to_vec())
                .collect::<Vec<_>>();
            edges.extend(reverse.windows(2).map(|edge| edge.to_vec()));
            edges
        })
        .collect::<Vec<_>>();
    edges.sort();
    edges.dedup();
    assert_eq!(
        edges,
        [b"AC", b"CG", b"GA", b"GT", b"TC"].map(|edge| edge.to_vec())
    );
}

#[test]
fn unitig_vertex_limit_matches_cpp_without_allocating_graph() {
    const MAX_VERTICES: usize = (u32::MAX - 1) as usize;
    validate_vertex_count(MAX_VERTICES - 1).unwrap();
    assert_eq!(
        validate_vertex_count(MAX_VERTICES).unwrap_err(),
        format!("too many unitig vertices ({MAX_VERTICES} >= {MAX_VERTICES})")
    );
    assert!(validate_vertex_count(MAX_VERTICES + 1).is_err());
}

#[test]
fn unitig_graph_and_output_match_cpp_palindrome_and_loop() {
    let temp = TempDir::new();
    for (name, records, data, raw_sequence, folded, is_loop, is_palindrome) in [
        (
            "toy",
            TOY_RECORDS,
            TOY_DATA,
            "AACCGGTTACGTAACCGGTT",
            TOY_FOLDED,
            false,
            true,
        ),
        (
            "loop",
            LOOP_RECORDS,
            LOOP_DATA,
            "GTGCATCGATACGTGCATCGA",
            LOOP_CONTIG,
            true,
            false,
        ),
    ] {
        let prefix = temp.path(name);
        write_sdbg(&prefix, records, data);
        let graph = UnitigGraph::new(Sdbg::load_from_file(&prefix).unwrap()).unwrap();
        assert_eq!(graph.size(), 1);
        let adapter = graph.make_vertex_adapter(0, 0);
        assert_eq!(graph.is_loop(adapter), is_loop);
        assert_eq!(graph.is_palindrome(adapter), is_palindrome);
        assert_eq!(graph.vertex_to_dna_string(adapter).unwrap(), raw_sequence);
        let mut contigs = Vec::new();
        let mut standalone = Vec::new();
        let stats = output_contigs(&graph, &mut contigs, Some(&mut standalone), false, 0).unwrap();
        assert_eq!(stats.blocks, 1);
        assert_eq!(stats.max_block_vertices, 1);
        assert!(contigs.is_empty());
        assert_eq!(String::from_utf8(standalone).unwrap(), folded);
    }
}

#[test]
fn assemble_no_local_short_standalone_filter_matches_cpp() {
    let temp = TempDir::new();
    let graph = temp.path("toy");
    write_sdbg(&graph, TOY_RECORDS, TOY_DATA);
    for (min_standalone, expected) in [(16, ""), (15, TOY_FOLDED)] {
        let output = temp.path(&format!("filtered-{min_standalone}"));
        let threshold = min_standalone.to_string();
        let result = assemble(
            &graph,
            &output,
            1,
            &[
                "--max_tip_len",
                "0",
                "--min_depth",
                "1",
                "--min_standalone",
                &threshold,
                "--bubble_level",
                "0",
                "--prune_level",
                "0",
                "--cleaning_rounds",
                "1",
                "--no-local",
            ],
        );
        assert_success(&result);
        assert_file(&output, ".contigs.fa", "");
        assert_file(&output, ".final.contigs.fa", expected);
    }
}

#[test]
fn parallel_sdbg_tip_pruning_matches_serial_oracle() {
    let temp = TempDir::new();
    let toy = temp.path("toy-tips");
    write_sdbg(&toy, TOY_RECORDS, TOY_DATA);
    let branch = temp.path("branch-tips");
    let library = temp.path("branch-tips-library");
    build_graph(&library, &branch, &branch_reads(), 9);
    for graph in [toy, branch] {
        let mut serial = Sdbg::load_from_file(&graph).unwrap();
        let mut parallel = Sdbg::load_from_file(&graph).unwrap();
        let expected = remove_sdbg_tips(&mut serial, 18);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let actual = remove_sdbg_tips_with_pool(&mut parallel, 18, Some(&pool)).unwrap();
        assert_eq!(actual, expected);
        for edge in 0..serial.size() {
            assert_eq!(
                parallel.is_valid_edge(edge),
                serial.is_valid_edge(edge),
                "edge={edge} graph={}",
                graph.display()
            );
        }
    }
}

#[test]
fn assemble_default_sdbg_tip_pruning_matches_cpp() {
    let temp = TempDir::new();
    let graph = temp.path("toy");
    write_sdbg(&graph, TOY_RECORDS, TOY_DATA);
    let output = temp.path("tips");
    let result = assemble(
        &graph,
        &output,
        1,
        &[
            "--min_depth",
            "1",
            "--min_standalone",
            "0",
            "--bubble_level",
            "0",
            "--prune_level",
            "0",
            "--cleaning_rounds",
            "2",
            "--output_standalone",
        ],
    );
    assert_success(&result);
    assert_file(&output, ".contigs.fa", "");
    assert_file(&output, ".final.contigs.fa", "");
}

#[test]
fn assemble_bubble_removal_matches_cpp() {
    let temp = TempDir::new();
    let library = temp.path("branch-library");
    let graph = temp.path("branch-graph");
    build_graph(&library, &graph, &branch_reads(), 9);
    let output = temp.path("bubble");
    let result = assemble(
        &graph,
        &output,
        1,
        &[
            "--max_tip_len",
            "0",
            "--min_depth",
            "2",
            "--min_standalone",
            "0",
            "--bubble_level",
            "2",
            "--merge_len",
            "20",
            "--merge_similar",
            "0.98",
            "--prune_level",
            "0",
            "--cleaning_rounds",
            "2",
        ],
    );
    assert_success(&result);
    assert_file(&output, ".contigs.fa", BRANCH_PRUNED);
}

#[test]
fn assemble_pruning_levels_zero_through_three_match_cpp() {
    let temp = TempDir::new();
    let library = temp.path("branch-library");
    let graph = temp.path("branch-graph");
    build_graph(&library, &graph, &branch_reads(), 9);
    for level in 0..=3 {
        let output = temp.path(&format!("prune-{level}"));
        let level_string = level.to_string();
        let result = assemble(
            &graph,
            &output,
            1,
            &[
                "--max_tip_len",
                "-2",
                "--min_depth",
                "2",
                "--min_standalone",
                "0",
                "--bubble_level",
                "0",
                "--disconnect_ratio",
                "0",
                "--prune_level",
                &level_string,
                "--cleaning_rounds",
                "1",
            ],
        );
        assert_success(&result);
        let expected_contigs = if level <= 1 {
            BRANCH_UNPRUNED
        } else {
            BRANCH_PRUNED
        };
        let expected_additional = if level == 1 { BRANCH_ADDITIONAL } else { "" };
        assert_file(&output, ".contigs.fa", expected_contigs);
        if level >= 1 {
            assert_file(&output, ".addi.fa", expected_additional);
        } else {
            assert!(!suffixed(&output, ".addi.fa").exists());
        }
    }
}

#[test]
fn assemble_weak_link_disconnection_matches_cpp() {
    let temp = TempDir::new();
    let library = temp.path("branch-library");
    let graph = temp.path("branch-graph");
    build_graph(&library, &graph, &branch_reads(), 9);
    let output = temp.path("weak");
    let result = assemble(
        &graph,
        &output,
        1,
        &[
            "--max_tip_len",
            "0",
            "--min_depth",
            "1",
            "--min_standalone",
            "0",
            "--bubble_level",
            "0",
            "--disconnect_ratio",
            "0.1",
            "--prune_level",
            "0",
            "--cleaning_rounds",
            "1",
        ],
    );
    assert_success(&result);
    assert_file(&output, ".contigs.fa", BRANCH_WEAK_LINKS);
}

#[test]
fn excessive_pruning_preserves_careful_bubble_records() {
    let temp = TempDir::new();
    let library = temp.path("careful-library");
    let graph = temp.path("careful-graph");
    let reads = [
        b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec(),
        b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec(),
        b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec(),
    ];
    build_graph(&library, &graph, &reads, 9);
    let output = temp.path("careful");
    let result = assemble(
        &graph,
        &output,
        1,
        &[
            "--max_tip_len",
            "0",
            "--min_depth",
            "0.5",
            "--min_standalone",
            "0",
            "--bubble_level",
            "0",
            "--disconnect_ratio",
            "0",
            "--prune_level",
            "3",
            "--cleaning_rounds",
            "1",
            "--careful_bubble",
        ],
    );
    assert_success(&result);
    assert_file(&output, ".contigs.fa", CAREFUL_PRUNED);
    assert_bubble_file(&output, CAREFUL_BUBBLES);
    assert_file(&output, ".bubble_seq.fa.info", "3 84\n");
}

#[test]
fn assemble_k255_matches_cpp() {
    let temp = TempDir::new();
    let source = parse_fastx(
        &fs::read(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/loop.fa")).unwrap(),
    )
    .unwrap()[0]
        .sequence[..300]
        .to_vec();
    let library = temp.path("k255-library");
    let graph = temp.path("k255-graph");
    build_graph(&library, &graph, &[source], 255);
    let output = temp.path("k255-assembly");
    let result = assemble(
        &graph,
        &output,
        1,
        &[
            "--max_tip_len",
            "0",
            "--min_standalone",
            "0",
            "--bubble_level",
            "0",
            "--prune_level",
            "0",
            "--cleaning_rounds",
            "1",
            "--output_standalone",
        ],
    );
    assert_success(&result);
    assert_file(&output, ".contigs.fa", "");
    assert_file(&output, ".final.contigs.fa", K255_CONTIG);
}

#[test]
fn neighbor_queries_do_not_allocate() {
    const CHILD: &str = "MEGAHIT_ASSEMBLY_NEIGHBOR_ALLOCATION_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "neighbor_queries_do_not_allocate",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(output.status.success(), "{output:?}");
        return;
    }

    let temp = TempDir::new();
    let library = temp.path("neighbor-library");
    let graph_prefix = temp.path("neighbor-graph");
    build_graph(&library, &graph_prefix, &branch_reads(), 9);
    let graph = UnitigGraph::new(Sdbg::load_from_file(&graph_prefix).unwrap()).unwrap();
    let adapter = (0..graph.size())
        .flat_map(|id| {
            [
                graph.make_vertex_adapter(id, 0),
                graph.make_vertex_adapter(id, 1),
            ]
        })
        .find(|&adapter| {
            !graph.next_adapters(adapter).unwrap().is_empty()
                && !graph.previous_adapters(adapter).unwrap().is_empty()
        })
        .expect("a vertex with both incoming and outgoing neighbors");

    assert_eq!(
        size_of::<AdapterList>(),
        size_of::<[VertexAdapter; 4]>() + size_of::<usize>()
    );
    assert!(!std::mem::needs_drop::<AdapterList>());
    for _ in 0..128 {
        assert!(!graph.next_adapters(adapter).unwrap().is_empty());
        assert!(!graph.previous_adapters(adapter).unwrap().is_empty());
    }
}

#[test]
fn output_blocks_are_bounded_and_32_thread_runs_are_identical() {
    let temp = TempDir::new();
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
    let library = temp.path("many-library");
    let graph_prefix = temp.path("many-graph");
    build_graph(&library, &graph_prefix, &reads, 9);
    let graph = UnitigGraph::new(Sdbg::load_from_file(&graph_prefix).unwrap()).unwrap();
    assert!(graph.size() > 1024, "graph has {} vertices", graph.size());
    let mut direct = Vec::new();
    let stats = output_contigs(&graph, &mut direct, None, false, 0).unwrap();
    assert!(stats.blocks >= 2);
    assert_eq!(stats.max_block_vertices, 1024);
    drop(graph);

    let first = temp.path("many-first");
    let second = temp.path("many-second");
    let common = [
        "--max_tip_len",
        "0",
        "--min_depth",
        "1",
        "--min_standalone",
        "0",
        "--bubble_level",
        "0",
        "--disconnect_ratio",
        "0",
        "--prune_level",
        "0",
        "--cleaning_rounds",
        "1",
    ];
    assert_success(&assemble(&graph_prefix, &first, 32, &common));
    assert_success(&assemble(&graph_prefix, &second, 32, &common));
    let first_bytes = fs::read(suffixed(&first, ".contigs.fa")).unwrap();
    assert_eq!(first_bytes, direct);
    assert_eq!(
        first_bytes,
        fs::read(suffixed(&second, ".contigs.fa")).unwrap()
    );
}
