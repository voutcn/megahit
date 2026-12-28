use megahit::{Kmer, MAX_K, PackedSequence};
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

struct KmerCase {
    k: usize,
    sequence: &'static [u8],
    reverse_complement: &'static [u8],
    after_append_c: &'static [u8],
    after_preappend_t: &'static [u8],
    canonical: &'static [u8],
    words: &'static [u64],
    dirty_words: &'static [u64],
    offset_words: &'static [u64],
}

const CASES: &[KmerCase] = &[
    KmerCase {
        k: 1,
        sequence: b"T",
        reverse_complement: b"A",
        after_append_c: b"C",
        after_preappend_t: b"T",
        canonical: b"A",
        words: &[0xc000000000000000],
        dirty_words: &[0xffffffffffffffff],
        offset_words: &[0xffffffffffffffff],
    },
    KmerCase {
        k: 21,
        sequence: b"TGCATGCATGCATGCATGCAT",
        reverse_complement: b"ATGCATGCATGCATGCATGCA",
        after_append_c: b"GCATGCATGCATGCATGCATC",
        after_preappend_t: b"TTGCATGCATGCATGCATGCA",
        canonical: b"ATGCATGCATGCATGCATGCA",
        words: &[0xe4e4e4e4e4c00000],
        dirty_words: &[0xe4e4e4e4e4ffffff],
        offset_words: &[0xfff9393939393fff],
    },
    KmerCase {
        k: 31,
        sequence: b"ACGTACGTACGTACGTACGTACGTACGTACG",
        reverse_complement: b"CGTACGTACGTACGTACGTACGTACGTACGT",
        after_append_c: b"CGTACGTACGTACGTACGTACGTACGTACGC",
        after_preappend_t: b"TACGTACGTACGTACGTACGTACGTACGTAC",
        canonical: b"ACGTACGTACGTACGTACGTACGTACGTACG",
        words: &[0x1b1b1b1b1b1b1b18],
        dirty_words: &[0x1b1b1b1b1b1b1b1b],
        offset_words: &[0xffc6c6c6c6c6c6c6, 0xc6ffffffffffffff],
    },
    KmerCase {
        k: 32,
        sequence: b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        reverse_complement: b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        after_append_c: b"CGTACGTACGTACGTACGTACGTACGTACGTC",
        after_preappend_t: b"TACGTACGTACGTACGTACGTACGTACGTACG",
        canonical: b"ACGTACGTACGTACGTACGTACGTACGTACGT",
        words: &[0x1b1b1b1b1b1b1b1b],
        dirty_words: &[0x1b1b1b1b1b1b1b1b],
        offset_words: &[0xffc6c6c6c6c6c6c6, 0xc6ffffffffffffff],
    },
    KmerCase {
        k: 33,
        sequence: b"CGTACGTACGTACGTACGTACGTACGTACGTAC",
        reverse_complement: b"GTACGTACGTACGTACGTACGTACGTACGTACG",
        after_append_c: b"GTACGTACGTACGTACGTACGTACGTACGTACC",
        after_preappend_t: b"TCGTACGTACGTACGTACGTACGTACGTACGTA",
        canonical: b"CGTACGTACGTACGTACGTACGTACGTACGTAC",
        words: &[0x6c6c6c6c6c6c6c6c, 0x4000000000000000],
        dirty_words: &[0x6c6c6c6c6c6c6c6c, 0x7fffffffffffffff],
        offset_words: &[0xffdb1b1b1b1b1b1b, 0x1b1fffffffffffff],
    },
    KmerCase {
        k: 63,
        sequence: b"GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACA",
        reverse_complement: b"TGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATC",
        after_append_c: b"ATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAC",
        after_preappend_t: b"TGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTAC",
        canonical: b"GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACA",
        words: &[0x8f123c48f123c48f, 0x123c48f123c48f10],
        dirty_words: &[0x8f123c48f123c48f, 0x123c48f123c48f13],
        offset_words: &[0xffe3c48f123c48f1, 0x23c48f123c48f123, 0xc4ffffffffffffff],
    },
    KmerCase {
        k: 64,
        sequence: b"GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAG",
        reverse_complement: b"CTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATC",
        after_append_c: b"ATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGC",
        after_preappend_t: b"TGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACA",
        canonical: b"CTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATCTGTAATC",
        words: &[0x8f123c48f123c48f, 0x123c48f123c48f12],
        dirty_words: &[0x8f123c48f123c48f, 0x123c48f123c48f12],
        offset_words: &[0xffe3c48f123c48f1, 0x23c48f123c48f123, 0xc4bfffffffffffff],
    },
    KmerCase {
        k: 65,
        sequence: b"AACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGA",
        reverse_complement: b"TCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTTCGTT",
        after_append_c: b"ACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAC",
        after_preappend_t: b"TAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACG",
        canonical: b"AACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGAACGA",
        words: &[0x0606060606060606, 0x0606060606060606, 0x0000000000000000],
        dirty_words: &[0x0606060606060606, 0x0606060606060606, 0x3fffffffffffffff],
        offset_words: &[0xffc1818181818181, 0x8181818181818181, 0x818fffffffffffff],
    },
    KmerCase {
        k: 127,
        sequence: b"TTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATT",
        reverse_complement: b"AATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAA",
        after_append_c: b"TGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTC",
        after_preappend_t: b"TTTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCAT",
        canonical: b"AATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAATGCAA",
        words: &[0xf93e4f93e4f93e4f, 0x93e4f93e4f93e4f9, 0x3e4f93e4f93e4f93, 0xe4f93e4f93e4f93c],
        dirty_words: &[0xf93e4f93e4f93e4f, 0x93e4f93e4f93e4f9, 0x3e4f93e4f93e4f93, 0xe4f93e4f93e4f93f],
        offset_words: &[0xfffe4f93e4f93e4f, 0x93e4f93e4f93e4f9, 0x3e4f93e4f93e4f93, 0xe4f93e4f93e4f93e, 0x4fffffffffffffff],
    },
    KmerCase {
        k: 141,
        sequence: b"CCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCC",
        reverse_complement: b"GGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGGCCTGGG",
        after_append_c: b"CCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCC",
        after_preappend_t: b"TCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCC",
        canonical: b"CCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCCAGGCCC",
        words: &[0x54a54a54a54a54a5, 0x4a54a54a54a54a54, 0xa54a54a54a54a54a, 0x54a54a54a54a54a5, 0x4a54a54000000000],
        dirty_words: &[0x54a54a54a54a54a5, 0x4a54a54a54a54a54, 0xa54a54a54a54a54a, 0x54a54a54a54a54a5, 0x4a54a57fffffffff],
        offset_words: &[0xffd5295295295295, 0x2952952952952952, 0x9529529529529529, 0x5295295295295295, 0x295295295fffffff],
    },
    KmerCase {
        k: 255,
        sequence: b"GTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA",
        reverse_complement: b"TACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC",
        after_append_c: b"TACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC",
        after_preappend_t: b"TGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
        canonical: b"GTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA",
        words: &[0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b0],
        dirty_words: &[0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b1, 0xb1b1b1b1b1b1b1b3],
        offset_words: &[0xffec6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6c6c6c6c6c6c6c6c, 0x6cffffffffffffff],
    },
];

fn base_code(base: u8) -> u8 {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => panic!("unexpected fixture base"),
    }
}

fn kmer_ascii<const WORDS: usize>(kmer: &Kmer<WORDS>, k: usize) -> Vec<u8> {
    (0..k)
        .map(|index| b"ACGT"[kmer.base_at(index) as usize])
        .collect()
}

fn load_kmer(case: &KmerCase) -> Kmer<8> {
    Kmer::from_packed(case.dirty_words, 0, case.k)
}

fn assert_tail_is_clean<const WORDS: usize>(kmer: &Kmer<WORDS>, k: usize) {
    if k % 32 != 0 {
        let unused_bits = 2 * (32 - k % 32);
        let mask = (1_u64 << unused_bits) - 1;
        assert_eq!(kmer.words()[(k - 1) / 32] & mask, 0, "k={k}");
    }
}

fn check_minimal_width<const WORDS: usize>() {
    for case in CASES {
        if case.words.len() == WORDS {
            let kmer = Kmer::<WORDS>::from_packed(case.dirty_words, 0, case.k);
            assert_eq!(kmer.words(), case.words, "k={}", case.k);
        }
    }
}

#[test]
fn packed_sequence_round_trips_and_reverse_complements_at_every_boundary() {
    assert_eq!(MAX_K, 255);
    for case in CASES {
        let packed = PackedSequence::from_ascii(case.sequence);
        assert_eq!(packed.words(), case.words, "k={}", case.k);
        assert_eq!(packed.to_ascii(), case.sequence, "k={}", case.k);
        for (index, base) in case.sequence.iter().enumerate() {
            assert_eq!(packed.base_at(index), base_code(*base), "k={}", case.k);
        }
        let reverse = packed.reverse_complement();
        assert_eq!(reverse.to_ascii(), case.reverse_complement, "k={}", case.k);
        assert_eq!(reverse.reverse_complement().to_ascii(), case.sequence);
    }
}

#[test]
fn packed_sequence_uses_sequence_package_dna_mapping_and_big_endian_words() {
    let packed = PackedSequence::from_ascii(b"AACGTN");
    assert_eq!(packed.words(), &[0x06e0000000000000]);
    assert_eq!(packed.to_ascii(), b"AACGTG");
    assert_eq!(
        (0..6).map(|i| packed.base_at(i)).collect::<Vec<_>>(),
        [0, 0, 1, 2, 3, 2]
    );
    let reverse = packed.reverse_complement();
    assert_eq!(reverse.words(), &[0x46f0000000000000]);
    assert_eq!(reverse.to_ascii(), b"CACGTT");
}

#[test]
fn kmer_from_packed_cleans_tails_and_handles_unaligned_sources() {
    for case in CASES {
        let aligned = load_kmer(case);
        assert_eq!(
            &aligned.words()[..case.words.len()],
            case.words,
            "k={}",
            case.k
        );
        assert!(
            aligned.words()[case.words.len()..]
                .iter()
                .all(|word| *word == 0)
        );
        let unaligned = Kmer::<8>::from_packed(case.offset_words, 5, case.k);
        assert_eq!(unaligned.words(), aligned.words(), "k={}", case.k);
        assert_tail_is_clean(&unaligned, case.k);
    }
    check_minimal_width::<1>();
    check_minimal_width::<2>();
    check_minimal_width::<3>();
    check_minimal_width::<4>();
    check_minimal_width::<5>();
    check_minimal_width::<8>();
}

#[test]
fn kmer_from_packed_u32_matches_decoded_keys_at_every_length() {
    fn check<const WORDS: usize>() {
        let max_len = WORDS * 32;
        let sequence = (0..max_len + 7)
            .map(|index| ((index * 5 + index / 3 + 1) % 4) as u8)
            .collect::<Vec<_>>();
        let mut packed = vec![0_u32; sequence.len().div_ceil(16)];
        for (index, base) in sequence.iter().enumerate() {
            packed[index / 16] |= u32::from(*base) << (2 * (15 - index % 16));
        }
        for len in 1..=max_len {
            assert_eq!(
                Kmer::<WORDS>::from_packed_u32(&packed, 7, len),
                Kmer::<WORDS>::from_ascii(&sequence[7..7 + len]),
                "words={WORDS} len={len}"
            );
        }
    }
    check::<1>();
    check::<2>();
    check::<3>();
    check::<4>();
    check::<5>();
    check::<6>();
    check::<7>();
    check::<8>();
}

#[test]
fn kmer_reverse_complements_match_literal_words_and_sequences() {
    for case in CASES {
        let mut kmer = load_kmer(case);
        kmer.reverse_complement(case.k);
        assert_eq!(
            kmer_ascii(&kmer, case.k),
            case.reverse_complement,
            "k={}",
            case.k
        );
        assert_tail_is_clean(&kmer, case.k);
        kmer.reverse_complement(case.k);
        assert_eq!(kmer.words(), load_kmer(case).words(), "k={}", case.k);
    }
}

#[test]
fn kmer_shifts_match_literal_successors_and_predecessors() {
    for case in CASES {
        let original = load_kmer(case);
        let mut appended = original;
        appended.shift_append(1, case.k);
        assert_eq!(
            kmer_ascii(&appended, case.k),
            case.after_append_c,
            "k={}",
            case.k
        );
        assert_tail_is_clean(&appended, case.k);
        let mut preappended = original;
        preappended.shift_preappend(3, case.k);
        assert_eq!(
            kmer_ascii(&preappended, case.k),
            case.after_preappend_t,
            "k={}",
            case.k
        );
        assert_tail_is_clean(&preappended, case.k);
    }
}

#[test]
fn kmer_unique_format_selects_the_lexicographically_smaller_strand() {
    for case in CASES {
        let canonical = load_kmer(case).unique_format(case.k);
        assert_eq!(
            kmer_ascii(&canonical, case.k),
            case.canonical,
            "k={}",
            case.k
        );
        assert_tail_is_clean(&canonical, case.k);
    }
}

#[test]
fn kmer_base_access_and_mutation_use_high_aligned_two_bit_positions() {
    let mut kmer = Kmer::<1>::from_packed(&[0x1800000000000000], 0, 3);
    assert_eq!(kmer_ascii(&kmer, 3), b"ACG");
    kmer.set_base(0, 3);
    assert_eq!(kmer_ascii(&kmer, 3), b"TCG");
    kmer.set_base(2, 0);
    assert_eq!(kmer_ascii(&kmer, 3), b"TCA");
    kmer.set_base(1, 7);
    assert_eq!(kmer.base_at(1), 3);
    assert_eq!(kmer_ascii(&kmer, 3), b"TTA");
}

#[test]
fn empty_kmer_is_an_all_zero_zero_length_key() {
    let key = Kmer::<1>::from_ascii(&[]);
    assert_eq!(key.words(), &[0]);
}

fn run_core(args: &[&str], input: &[u8]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn megahit_core");
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().expect("wait for megahit_core")
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn core_reports_version_kmax_and_runtime_cpu_features() {
    let version = run_core(&["dumpversion"], b"");
    assert_success(&version);
    assert_eq!(version.stdout, b"r20261126\n");
    assert!(version.stderr.is_empty());
    let kmax = run_core(&["kmax"], b"");
    assert_success(&kmax);
    assert_eq!(kmax.stdout, b"255\n");
    assert!(kmax.stderr.is_empty());

    #[cfg(target_arch = "x86_64")]
    let (popcnt, bmi2) = (
        std::arch::is_x86_feature_detected!("popcnt"),
        std::arch::is_x86_feature_detected!("bmi2"),
    );
    #[cfg(not(target_arch = "x86_64"))]
    let (popcnt, bmi2) = (false, false);

    for (command, expected) in [
        ("checkpopcnt", popcnt),
        ("checkbmi2", bmi2),
        ("checkcpu", popcnt && bmi2),
    ] {
        let output = run_core(&[command], b"");
        assert_success(&output);
        assert_eq!(
            output.stdout,
            if expected { b"1\n" } else { b"0\n" },
            "{command}"
        );
        assert!(output.stderr.is_empty());
    }
}

#[test]
fn readstat_parses_multiline_fasta_and_fastq() {
    let input = b">alpha description\nACG\nTN\n@beta comment\nAC\nGT\n+\nII\nII\n>gamma\nA\n";
    let output = run_core(&["readstat"], input);
    assert_success(&output);
    assert_eq!(
        output.stdout,
        b"number reads: 3\ntotal size: 10\nlongest: 5\nshortest: 1\navg: 3.333333\n"
    );
    assert!(output.stderr.is_empty());
}

#[test]
fn readstat_empty_input_matches_c_nan_format() {
    let output = run_core(&["readstat"], b"");
    assert_success(&output);
    assert_eq!(
        output.stdout,
        b"number reads: 0\ntotal size: 0\nlongest: 0\nshortest: 999999999\navg: nan\n"
    );
    assert!(output.stderr.is_empty());
}

#[test]
fn filterbylen_preserves_headers_and_matches_histogram_text() {
    let input = b">short\nACGT\n>exact comment words\nACG\nTN\n>long\nACGTAC\n";
    let output = run_core(&["filterbylen", "5"], input);
    assert_success(&output);
    assert_eq!(
        output.stdout,
        b">exact comment words\nACGTN\n>long \nACGTAC\n"
    );
    assert_eq!(
        output.stderr,
        b"2 contigs, total 11 bp, min 5 bp, max 6 bp, avg 5 bp, N50 6 bp\n"
    );
}

struct TempFasta(PathBuf);

impl Drop for TempFasta {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

const CONTIGS_FASTA: &[u8] = b">one flag=0 multi=2.5 len=4\nAAAC\n>two flag=0 multi=3.0 len=4\nAACG\n>short flag=0 multi=9.0 len=2\nAA\n";
const FASTG_OUTPUT: &[u8] = concat!(
    ">NODE_1_length_4_cov_2.5000_ID_1:NODE_2_length_4_cov_3.0000_ID_3;\n",
    "AAAC\n",
    ">NODE_1_length_4_cov_2.5000_ID_1';\n",
    "GTTT\n",
    ">NODE_2_length_4_cov_3.0000_ID_3;\n",
    "AACG\n",
    ">NODE_2_length_4_cov_3.0000_ID_3':NODE_1_length_4_cov_2.5000_ID_1';\n",
    "CGTT\n",
)
.as_bytes();

#[test]
fn contig2fastg_emits_literal_forward_reverse_and_edge_records() {
    let path = std::env::temp_dir().join(format!("megahit-primitives-{}.fa", std::process::id()));
    fs::write(&path, CONTIGS_FASTA).unwrap();
    let _guard = TempFasta(path.clone());
    let output = run_core(&["contig2fastg", "3", path.to_str().unwrap()], b"");
    assert_success(&output);
    assert_eq!(output.stdout, FASTG_OUTPUT);
    assert!(output.stderr.is_empty());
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
    assert_success(&output);
    output.stdout
}

#[test]
fn readstat_decompresses_gzip_and_bzip2() {
    let input = b">alpha description\nACG\nTN\n@beta comment\nAC\nGT\n+\nII\nII\n>gamma\nA\n";
    for program in ["gzip", "bzip2"] {
        let output = run_core(&["readstat"], &compress(program, input));
        assert_success(&output);
        assert_eq!(
            output.stdout,
            b"number reads: 3\ntotal size: 10\nlongest: 5\nshortest: 1\navg: 3.333333\n",
            "{program}"
        );
        assert!(output.stderr.is_empty(), "{program}");
    }
}

#[test]
fn filterbylen_decompresses_gzip_and_bzip2() {
    let input = b">short\nACGT\n>exact comment words\nACG\nTN\n>long\nACGTAC\n";
    for program in ["gzip", "bzip2"] {
        let output = run_core(&["filterbylen", "5"], &compress(program, input));
        assert_success(&output);
        assert_eq!(
            output.stdout, b">exact comment words\nACGTN\n>long \nACGTAC\n",
            "{program}"
        );
        assert_eq!(
            output.stderr, b"2 contigs, total 11 bp, min 5 bp, max 6 bp, avg 5 bp, N50 6 bp\n",
            "{program}"
        );
    }
}

#[test]
fn contig2fastg_decompresses_gzip_and_bzip2() {
    for program in ["gzip", "bzip2"] {
        let path = std::env::temp_dir().join(format!(
            "megahit-primitives-{}-{program}.fa",
            std::process::id()
        ));
        fs::write(&path, compress(program, CONTIGS_FASTA)).unwrap();
        let _guard = TempFasta(path.clone());
        let output = run_core(&["contig2fastg", "3", path.to_str().unwrap()], b"");
        assert_success(&output);
        assert_eq!(output.stdout, FASTG_OUTPUT, "{program}");
        assert!(output.stderr.is_empty(), "{program}");
    }
}

#[test]
fn compressed_commands_report_compressor_failures() {
    for (program, malformed) in [
        ("gzip", &b"\x1f\x8b\x08\x00broken"[..]),
        ("bzip2", &b"BZh9broken"[..]),
    ] {
        for args in [&["readstat"][..], &["filterbylen", "5"][..]] {
            let output = run_core(args, malformed);
            assert!(!output.status.success(), "{program} {args:?}");
            assert!(
                String::from_utf8_lossy(&output.stderr)
                    .contains(&format!("{program} decompression failed")),
                "{program} {args:?}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
        }

        let path = std::env::temp_dir().join(format!(
            "megahit-malformed-{}-{program}.fa",
            std::process::id()
        ));
        fs::write(&path, malformed).unwrap();
        let _guard = TempFasta(path.clone());
        let output = run_core(&["contig2fastg", "3", path.to_str().unwrap()], b"");
        assert!(!output.status.success(), "{program}");
        assert!(
            String::from_utf8_lossy(&output.stderr)
                .contains(&format!("{program} decompression failed")),
            "{program}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
