use megahit::read_lib::{SequenceLibCollection, SequencePackage};
use megahit::sequence::parse_fastx;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

const R1: &[&[u8]] = &[
    b"GTCCGTCCAAATCTCGCAACAATCGGCGCGTAAACAGGCAGCCAGCACCGCAGCAGAGTAGTCGGAACCGTTGCGTCCAAGCACCACCAGTTCGCCTTAT",
    b"AACATCCATGAAACGCATTAGCACCACCATTACGACCACCAACACCATTACCACAGGTAACGGTGCGGGCTGACGCGTACAGGAAACACAGAAAAAAGCC",
];
const R2: &[&[u8]] = &[
    b"CCCGCCAAAATCACCAACCACCTGGTGGCGATGATTGAAAAAACCATTAGCGGCCAGGATGCTTAAGCCAATATCAGCGATGCCGAACGTATTTTTGCCG",
    b"ACGGCAAATCAGCGCAGCGTTGATGCTATCCGGGCACTGCCCGAACAAACTAATGGCATGCAGGACATGTTTTATTTGGGCAAATTCCTGATCGACGAAA",
];
const VARIABLE_SEQUENCE: &[u8] =
    b"GGTTTTTTCAATCATCGCCACCAGGTGGTTGGTGATTTTGGGGGGGGCAGAGATGACGGTGGCCACCTGCCCCTGCCTGGCATTGCTTTCCAGAATATCG";

const PAIRED_BIN: &str = "640000007603b5b56ca60d419194a404b62c9264509b6f81652f4591000000f364000000140d505663ba5e144f01808f9fa3942698344309ffb381e5000000966400000019e0d4043c45913c530445616bb012c5b1199e9a00480428000000256400000064d2401ad69ce39b105879a44a4e3a1ceacfbf1361e3f54000000080";
const GZIP_BIN: &str = "640000007603b5b56ca60d419194a404b62c9264509b6f81652f4591000000f3";
const BZIP2_BIN: &str = "64000000140d505663ba5e144f01808f9fa3942698344309ffb381e500000096";
const VARIABLE_BIN: &str =
    "640000004d43ffaffaba5294a9aafee3a56b38227a79951783d49f4f000000360100000000000000";

static NEXT_TEMP_DIR: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "megahit-read-lib-{}-{}",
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
        .map(|pair| {
            let text = std::str::from_utf8(pair).unwrap();
            u8::from_str_radix(text, 16).unwrap()
        })
        .collect()
}

fn fasta(records: &[&[u8]]) -> Vec<u8> {
    let mut result = Vec::new();
    for (index, sequence) in records.iter().enumerate() {
        writeln!(result, ">read{index}").unwrap();
        result.extend_from_slice(sequence);
        result.push(b'\n');
    }
    result
}

fn write_config(path: &Path, description: &str, kind: &str, inputs: &[PathBuf]) {
    let inputs = inputs
        .iter()
        .map(|path| path.to_str().unwrap())
        .collect::<Vec<_>>()
        .join(" ");
    fs::write(path, format!("{description}\n{kind} {inputs}\n")).unwrap();
}

fn decoded_sequence(package: &SequencePackage, sequence_id: usize) -> Vec<u8> {
    let words = package.fetch_sequence(sequence_id);
    (0..package.sequence_length(sequence_id))
        .map(|index| {
            let shift = 2 * (15 - index % 16);
            b"ACGT"[((words[index / 16] >> shift) & 3) as usize]
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn assert_cpp_fixture(
    prefix: &Path,
    config: &Path,
    expected_bin: &str,
    expected_info: &str,
    expected_size: (i64, i64),
    expected_sequences: &[&[u8]],
    expected_max_length: usize,
    expected_paired: bool,
    expected_description: &str,
) {
    SequenceLibCollection::build(config, prefix).unwrap();
    assert_eq!(
        fs::read(prefix.with_extension("bin")).unwrap(),
        hex_bytes(expected_bin)
    );
    assert_eq!(
        fs::read_to_string(prefix.with_extension("lib_info")).unwrap(),
        expected_info
    );
    assert_eq!(
        SequenceLibCollection::get_size(prefix).unwrap(),
        expected_size
    );

    let collection = SequenceLibCollection::read(prefix).unwrap();
    assert_eq!(collection.package.seq_count(), expected_sequences.len());
    assert_eq!(collection.package.base_count(), expected_size.0 as usize);
    assert_eq!(collection.package.max_length(), expected_max_length);
    assert_eq!(collection.libraries.len(), 1);
    let library = &collection.libraries[0];
    assert_eq!(library.begin, 0);
    assert_eq!(library.end, expected_size.1);
    assert_eq!(library.max_length, expected_max_length);
    assert_eq!(library.is_paired, expected_paired);
    assert_eq!(library.description, expected_description);
    for (index, expected) in expected_sequences.iter().enumerate() {
        assert_eq!(decoded_sequence(&collection.package, index), *expected);
    }
}

#[test]
fn sequence_package_writes_literal_fixed_length_records_and_indexes_offsets() {
    let mut package = SequencePackage::new();
    package.reserve_bases(12);
    package.reserve_sequences(3);
    package.append_string_sequence(b"ACGT");
    package.append_string_sequence(b"TGCA");
    package.append_string_sequence(b"NNNN");

    assert_eq!(package.seq_count(), 3);
    assert_eq!(package.base_count(), 12);
    assert_eq!(package.max_length(), 4);
    assert_eq!(package.sequence_length(1), 4);
    assert_eq!(package.fetch_sequence(0), [0x1b00_0000]);
    assert_eq!(package.fetch_sequence(1), [0xe400_0000]);
    assert_eq!(package.fetch_sequence(2), [0xaa00_0000]);
    package.build_index();
    for (offset, expected_id) in [(0, 0), (3, 0), (4, 1), (7, 1), (8, 2), (11, 2)] {
        assert_eq!(package.get_seq_id(offset), expected_id);
    }

    let mut binary = Vec::new();
    package.write_sequences(&mut binary).unwrap();
    assert_eq!(
        binary,
        hex_bytes("040000000000001b04000000000000e404000000000000aa")
    );

    package.clear();
    assert_eq!(package.seq_count(), 0);
    assert_eq!(package.base_count(), 0);
    assert_eq!(package.max_length(), 0);
}

#[test]
fn sequence_package_compacts_reverses_cleans_tails_and_indexes_large_packages() {
    let mut package = SequencePackage::new();
    package.append_string_sequence(b"C");
    package.append_compact_sequence(&[0x1b1b_1b1b, 0x3fff_ffff], 17);
    package.append_reversed_compact_sequence(&[0x1b1b_1b1b, 0x3fff_ffff], 17);
    package.append_string_sequence(b"");
    package.append_compact_sequence(&[], 0);

    assert_eq!(package.seq_count(), 5);
    assert_eq!(package.base_count(), 37);
    assert_eq!(package.max_length(), 17);
    assert_eq!(package.fetch_sequence(0), [0x4000_0000]);
    assert_eq!(package.fetch_sequence(1), [0x1b1b_1b1b, 0]);
    assert_eq!(package.fetch_sequence(2), [0x3939_3939, 0]);
    assert_eq!(package.fetch_sequence(3), [0]);
    assert_eq!(package.fetch_sequence(4), [0]);

    let mut large = SequencePackage::new();
    large.append_string_sequence(b"A");
    large.append_string_sequence(b"AC");
    for _ in 0..1025 {
        large.append_string_sequence(b"T");
    }
    large.build_index();
    assert_eq!(large.base_count(), 1028);
    for (offset, expected_id) in [
        (0, 0),
        (1, 1),
        (2, 1),
        (3, 2),
        (1023, 1022),
        (1024, 1023),
        (1025, 1024),
        (1027, 1026),
    ] {
        assert_eq!(large.get_seq_id(offset), expected_id);
    }
}

#[test]
fn paired_and_interleaved_builds_match_cpp_fixtures() {
    let temp = TempDir::new();
    let r1 = temp.path("r1.fa");
    let r2 = temp.path("r2.fa");
    let interleaved = temp.path("interleaved.fa");
    fs::write(&r1, fasta(R1)).unwrap();
    fs::write(&r2, fasta(R2)).unwrap();
    fs::write(&interleaved, fasta(&[R1[0], R2[0], R1[1], R2[1]])).unwrap();
    let expected = [R1[0], R2[0], R1[1], R2[1]];

    let paired_prefix = temp.path("paired");
    let paired_config = temp.path("paired.lib");
    write_config(&paired_config, "paired", "pe", &[r1.clone(), r2.clone()]);
    assert_cpp_fixture(
        &paired_prefix,
        &paired_config,
        PAIRED_BIN,
        "400 4\npaired\n0 4 100 1\n",
        (400, 4),
        &expected,
        100,
        true,
        "paired",
    );

    let interleaved_prefix = temp.path("interleaved");
    let interleaved_config = temp.path("interleaved.lib");
    write_config(
        &interleaved_config,
        "interleaved",
        "interleaved",
        &[interleaved],
    );
    assert_cpp_fixture(
        &interleaved_prefix,
        &interleaved_config,
        PAIRED_BIN,
        "400 4\ninterleaved\n0 4 100 1\n",
        (400, 4),
        &expected,
        100,
        true,
        "interleaved",
    );
}

fn compress(program: &str, input: &[u8]) -> Vec<u8> {
    let mut child = Command::new(program)
        .arg("-c")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "{program}: {:?}", output.stderr);
    output.stdout
}

#[test]
fn gzip_bzip2_and_empty_builds_match_cpp_fixtures() {
    let temp = TempDir::new();
    for (name, program, sequence, expected_bin) in [
        ("gzip", "gzip", R1[0], GZIP_BIN),
        ("bzip2", "bzip2", R2[0], BZIP2_BIN),
    ] {
        let input = temp.path(name);
        fs::write(&input, compress(program, &fasta(&[sequence]))).unwrap();
        let prefix = temp.path(&format!("{name}-out"));
        let config = temp.path(&format!("{name}.lib"));
        write_config(&config, name, "se", &[input]);
        assert_cpp_fixture(
            &prefix,
            &config,
            expected_bin,
            &format!("100 1\n{name}\n0 1 100 0\n"),
            (100, 1),
            &[sequence],
            100,
            false,
            name,
        );
    }

    let input = temp.path("empty.fa");
    fs::write(&input, []).unwrap();
    let prefix = temp.path("empty-out");
    let config = temp.path("empty.lib");
    write_config(&config, "empty", "se", &[input]);
    assert_cpp_fixture(
        &prefix,
        &config,
        "",
        "0 0\nempty\n0 0 0 0\n",
        (0, 0),
        &[],
        0,
        false,
        "empty",
    );
}

#[test]
fn variable_length_build_trims_n_and_matches_cpp_fixture() {
    let temp = TempDir::new();
    let input = temp.path("variable.fa");
    fs::write(&input, include_bytes!("../../test_data/r4.fa")).unwrap();
    let prefix = temp.path("variable-out");
    let config = temp.path("variable.lib");
    write_config(&config, "variable", "se", &[input]);
    assert_cpp_fixture(
        &prefix,
        &config,
        VARIABLE_BIN,
        "101 2\nvariable\n0 2 100 0\n",
        (101, 2),
        &[VARIABLE_SEQUENCE, b"A"],
        100,
        false,
        "variable",
    );
}

#[test]
fn multiple_libraries_accumulate_metadata_ranges() {
    let temp = TempDir::new();
    let r1 = temp.path("r1.fa");
    let r2 = temp.path("r2.fa");
    fs::write(&r1, fasta(&R1[..1])).unwrap();
    fs::write(&r2, fasta(&R2[..1])).unwrap();
    let config = temp.path("multiple.lib");
    fs::write(
        &config,
        format!("first\nse {}\nsecond\nse {}\n", r1.display(), r2.display()),
    )
    .unwrap();
    let prefix = temp.path("multiple");
    SequenceLibCollection::build(&config, &prefix).unwrap();
    assert_eq!(
        fs::read_to_string(prefix.with_extension("lib_info")).unwrap(),
        "200 2\nfirst\n0 1 100 0\nsecond\n1 2 100 0\n"
    );
    assert_eq!(
        fs::read(prefix.with_extension("bin")).unwrap(),
        hex_bytes(&format!("{GZIP_BIN}{BZIP2_BIN}"))
    );
    let collection = SequenceLibCollection::read(&prefix).unwrap();
    assert_eq!(collection.libraries.len(), 2);
    assert_eq!(
        (collection.libraries[0].begin, collection.libraries[0].end),
        (0, 1)
    );
    assert_eq!(
        (collection.libraries[1].begin, collection.libraries[1].end),
        (1, 2)
    );
    assert_eq!(collection.libraries[1].description, "second");
}

#[test]
fn sequence_metadata_matches_existing_accessors() {
    let mut package = SequencePackage::new();
    for sequence in [
        &b"A"[..],
        &b"ACGTACGTACGTACGTA"[..],
        &b"TTGCA"[..],
        &b"CCCCCCCCCCCCCCCC"[..],
        &b"GGTTTTTTCAATCATCGCCACCAGGTGG"[..],
    ] {
        package.append_string_sequence(sequence);
    }
    package.build_index();
    for id in 0..package.seq_count() {
        let (start, length, words, offset) = package.sequence_metadata(id);
        let (expected_words, expected_offset) = package.sequence_words(id);
        assert_eq!(start, package.sequence_start(id));
        assert_eq!(length, package.sequence_length(id));
        assert_eq!(words, expected_words);
        assert_eq!(offset, expected_offset);
    }
}

#[test]
fn fetch_sequence_matches_base_oracle_at_all_alignments() {
    let mut package = SequencePackage::new();
    for len in 1..=96_usize {
        let sequence = (0..len)
            .map(|index| b"ACGT"[(index * 5 + len) % 4])
            .collect::<Vec<_>>();
        package.append_string_sequence(&sequence);
    }
    package.build_index();
    for sequence_id in 0..package.seq_count() {
        let length = package.sequence_length(sequence_id);
        let mut expected = vec![0_u32; length.div_ceil(16)];
        for index in 0..length {
            expected[index / 16] |=
                u32::from(package.packed_base_at(sequence_id, index)) << (2 * (15 - index % 16));
        }
        assert_eq!(
            package.fetch_sequence(sequence_id),
            expected,
            "sequence={sequence_id} len={length}"
        );
    }
}

#[test]
fn fastq_requires_a_physical_quality_line() {
    let records = parse_fastx(b"@empty\n\n+\n\n@next\nAC\n+\nII\n").unwrap();
    assert_eq!(records.len(), 2);
    assert!(records[0].sequence.is_empty());
    assert_eq!(records[1].sequence, b"AC");

    let error = parse_fastx(b"@empty\n\n+").unwrap_err();
    assert!(error.contains("truncated quality"), "{error}");

    let error = parse_fastx(b"@empty\n\n+@next\nAC\n+\nII\n").unwrap_err();
    assert!(error.contains("truncated quality"), "{error}");
}

#[test]
fn invalid_odd_and_truncated_libraries_return_errors() {
    let temp = TempDir::new();
    let odd = temp.path("odd.fa");
    fs::write(&odd, b">unpaired\nACGT\n").unwrap();
    let config = temp.path("odd.lib");
    write_config(&config, "odd", "interleaved", &[odd]);
    let error = SequenceLibCollection::build(&config, temp.path("odd-out")).unwrap_err();
    assert!(error.contains("odd"), "{error}");

    let config = temp.path("invalid.lib");
    fs::write(&config, "invalid\nunknown reads.fa\n").unwrap();
    let error = SequenceLibCollection::build(&config, temp.path("invalid-out")).unwrap_err();
    assert!(
        error.contains("Valid types: pe, se, interleaved"),
        "{error}"
    );

    for (name, malformed) in [
        ("gzip", &b"\x1f\x8b\x08\x00broken"[..]),
        ("bzip2", &b"BZh9broken"[..]),
    ] {
        let input = temp.path(name);
        fs::write(&input, malformed).unwrap();
        let config = temp.path(&format!("malformed-{name}.lib"));
        write_config(&config, "malformed", "se", &[input]);
        let error = SequenceLibCollection::build(&config, temp.path("malformed-out")).unwrap_err();
        assert!(error.contains("decompression failed"), "{error}");
    }

    let prefix = temp.path("truncated");
    fs::write(
        prefix.with_extension("lib_info"),
        "4 1\ntruncated\n0 1 4 0\n",
    )
    .unwrap();
    fs::write(prefix.with_extension("bin"), hex_bytes("04000000")).unwrap();
    assert!(SequenceLibCollection::read(&prefix).is_err());
}

#[test]
fn buildlib_command_matches_cpp_empty_fixture_and_usage() {
    let temp = TempDir::new();
    let input = temp.path("empty.fa");
    fs::write(&input, []).unwrap();
    let config = temp.path("empty.lib");
    write_config(&config, "empty", "se", &[input]);
    let prefix = temp.path("cli-out");
    let output = Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg("buildlib")
        .arg(&config)
        .arg(&prefix)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert!(output.stdout.is_empty());
    assert!(output.stderr.is_empty());
    assert!(fs::read(prefix.with_extension("bin")).unwrap().is_empty());
    assert_eq!(
        fs::read_to_string(prefix.with_extension("lib_info")).unwrap(),
        "0 0\nempty\n0 0 0 0\n"
    );

    let output = Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg("buildlib")
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "Usage buildlib <read_lib_file> <out_prefix>\n"
    );
}

#[test]
fn buildlib_command_reads_compressed_standard_input_for_dash() {
    let temp = TempDir::new();
    let config = temp.path("stdin.lib");
    fs::write(&config, "stdin\nse -\n").unwrap();
    let prefix = temp.path("stdin-out");
    let mut child = Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg("buildlib")
        .arg(&config)
        .arg(&prefix)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(&compress("gzip", &fasta(&R1[..1])))
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success(), "{output:?}");
    assert!(output.stdout.is_empty());
    assert!(output.stderr.is_empty());
    assert_eq!(
        fs::read(prefix.with_extension("bin")).unwrap(),
        hex_bytes(GZIP_BIN)
    );
    assert_eq!(
        fs::read_to_string(prefix.with_extension("lib_info")).unwrap(),
        "100 1\nstdin\n0 1 100 0\n"
    );
}
