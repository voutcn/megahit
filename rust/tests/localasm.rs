use megahit::idba::launch_idba;
use megahit::localasm::{
    CollectedMapping, HashMapper, InsertSize, MappingRecord, MappingResultCollector,
};
use megahit::read_lib::SequenceLibCollection;
use megahit::sequence::parse_fastx;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

const COMBINED_LOCAL: &str = ">lc_0_strand_0_id_0 flag=0 multi=1\n\
CGGCGCACACAAGAGGATAGATTACAGGAGAGACGGAACGGTGGGACGGTAGTATATTGGCGAGCGAAAGATGTTAAACTTCGTATGGACGTGTACTGCCGTTCATTTAACGAACTGCC\n\
>lc_0_strand_1_id_0 flag=0 multi=1\n\
AACACGTTGCTCGGGAGATGACTTGAGATATAAAATTCCTCGCTCTATCAAGAAGGGTATTCTCGTTTGTGGTAGGCCTTTTTCAATCGTATTTTGCTTTTAACGTAGCTGCGTACCCC\n";

static NEXT_TEMP_DIR: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "megahit-localasm-{}-{}",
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

fn dna(len: usize, seed: u64) -> Vec<u8> {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn write_contigs(path: &Path, records: &[(String, u8, Vec<u8>)]) {
    let mut fasta = Vec::new();
    let mut bases = 0;
    for (name, flag, sequence) in records {
        writeln!(
            fasta,
            ">{name} flag={flag} multi=1.0000 len={}",
            sequence.len()
        )
        .unwrap();
        fasta.extend_from_slice(sequence);
        fasta.push(b'\n');
        bases += sequence.len();
    }
    fs::write(path, fasta).unwrap();
    fs::write(
        path.with_file_name(format!(
            "{}.info",
            path.file_name().unwrap().to_string_lossy()
        )),
        format!("{} {bases}\n", records.len()),
    )
    .unwrap();
}

fn build_library(prefix: &Path, reads: &[Vec<u8>], paired: bool) {
    let first = prefix.with_extension("first.fa");
    let second = prefix.with_extension("second.fa");
    let config = prefix.with_extension("lib");
    if paired {
        let mut first_data = Vec::new();
        let mut second_data = Vec::new();
        for (index, pair) in reads.chunks_exact(2).enumerate() {
            writeln!(first_data, ">read{index}_1").unwrap();
            first_data.extend_from_slice(&pair[0]);
            first_data.push(b'\n');
            writeln!(second_data, ">read{index}_2").unwrap();
            second_data.extend_from_slice(&pair[1]);
            second_data.push(b'\n');
        }
        fs::write(&first, first_data).unwrap();
        fs::write(&second, second_data).unwrap();
        fs::write(
            &config,
            format!("paired\npe {} {}\n", first.display(), second.display()),
        )
        .unwrap();
    } else {
        let mut data = Vec::new();
        for (index, read) in reads.iter().enumerate() {
            writeln!(data, ">read{index}").unwrap();
            data.extend_from_slice(read);
            data.push(b'\n');
        }
        fs::write(&first, data).unwrap();
        fs::write(&config, format!("single\nse {}\n", first.display())).unwrap();
    }
    SequenceLibCollection::build(&config, prefix).unwrap();
}

fn combined_fixture(temp: &TempDir) -> (PathBuf, PathBuf, Vec<Vec<u8>>) {
    let source = dna(320, 0x0123_4567_89ab_cdef);
    let half = dna(100, 0xfedc_ba98_7654_321);
    let mut palindrome_source = dna(60, 0x111111111111111);
    palindrome_source.extend_from_slice(&half);
    palindrome_source.extend_from_slice(&reverse_complement(&half));
    palindrome_source.extend_from_slice(&dna(60, 0x222222222222222));
    let mut reads = Vec::new();
    for sequence in [&source, &palindrome_source] {
        for start in (0..=220).step_by(10) {
            reads.push(sequence[start..start + 100].to_vec());
        }
    }
    let contigs = temp.path("combined-contigs.fa");
    write_contigs(
        &contigs,
        &[
            ("k9_0".to_string(), 1, source[60..260].to_vec()),
            ("k9_1".to_string(), 1, palindrome_source[60..260].to_vec()),
            ("k9_short".to_string(), 1, dna(99, 0x333333333333333)),
            ("k9_loop".to_string(), 3, dna(220, 0x444444444444444)),
        ],
    );
    let library = temp.path("combined-library");
    build_library(&library, &reads, false);
    (contigs, library, reads)
}

fn paired_fixture(temp: &TempDir) -> (PathBuf, PathBuf, Vec<u8>, Vec<Vec<u8>>) {
    let contig = dna(600, 0x555555555555555);
    let reads = vec![
        contig[100..200].to_vec(),
        reverse_complement(&contig[300..400]),
        contig[100..200].to_vec(),
        reverse_complement(&contig[300..400]),
        reverse_complement(&contig[0..100]),
        dna(100, 0xabab_abab_abab_abab),
    ];
    let contigs = temp.path("paired-contigs.fa");
    write_contigs(&contigs, &[("k9_0".to_string(), 1, contig.clone())]);
    let library = temp.path("paired-library");
    build_library(&library, &reads, true);
    (contigs, library, contig, reads)
}

fn local_command(
    contigs: &Path,
    library: &Path,
    output: &Path,
    threads: usize,
    min_contig_len: u32,
    kmin: u32,
    kmax: u32,
) -> Output {
    Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg("local")
        .arg("-c")
        .arg(contigs)
        .arg("-l")
        .arg(library)
        .arg("-o")
        .arg(output)
        .arg("-t")
        .arg(threads.to_string())
        .arg("--min_contig_len")
        .arg(min_contig_len.to_string())
        .arg("--kmin")
        .arg(kmin.to_string())
        .arg("--kmax")
        .arg(kmax.to_string())
        .arg("--step")
        .arg("6")
        .arg("--seed_kmer")
        .arg("31")
        .arg("--min_mapping_len")
        .arg("75")
        .arg("--sparsity")
        .arg("8")
        .arg("--similarity")
        .arg("0.8")
        .output()
        .unwrap()
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "stdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn decoded_multiset(input: &[u8]) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    let mut records = parse_fastx(input)
        .unwrap()
        .into_iter()
        .map(|record| (record.name, record.comment, record.sequence))
        .collect::<Vec<_>>();
    records.sort();
    records
}

fn assert_local_records(output: &Path, expected: &str, expected_info: &str) {
    assert_eq!(
        decoded_multiset(&fs::read(output).unwrap()),
        decoded_multiset(expected.as_bytes())
    );
    let info = PathBuf::from(format!("{}.info", output.display()));
    assert_eq!(fs::read_to_string(info).unwrap(), expected_info);
}

fn mapping(
    contig_from: i32,
    contig_to: i32,
    query_id: u64,
    query_from: i32,
    query_to: i32,
    strand: u8,
) -> MappingRecord {
    MappingRecord {
        contig_id: 0,
        contig_from,
        contig_to,
        query_id,
        query_from,
        query_to,
        mismatch: 0,
        strand,
        valid: true,
    }
}

#[test]
fn mapper_and_local_read_collection_match_cpp() {
    let temp = TempDir::new();
    let (contigs, library, reads) = combined_fixture(&temp);
    let mut mapper = HashMapper::default();
    mapper.load_and_build(&contigs, 100, 31, 8).unwrap();
    mapper.set_mapping_threshold(75, 0.8);
    assert_eq!(mapper.refseq().seq_count(), 2);
    assert_eq!(mapper.try_map(&reads[4], 4), mapping(0, 79, 4, 20, 99, 0));
    assert_eq!(mapper.try_map(&reads[5], 5), mapping(0, 89, 5, 10, 99, 0));
    assert_eq!(
        mapper.try_map(&reads[17], 17),
        mapping(110, 199, 17, 0, 89, 0)
    );
    assert!(!mapper.try_map(&reads[23], 23).valid);

    let libraries = SequenceLibCollection::read(&library).unwrap();
    let insert_sizes = mapper.estimate_insert_size(&libraries);
    assert_eq!(insert_sizes, vec![InsertSize { mean: 0.0, sd: 0.0 }]);
    let mut collector = MappingResultCollector::new(mapper.refseq().seq_count());
    mapper
        .map_to_contigs(&libraries, &insert_sizes, &mut collector)
        .unwrap();
    assert_eq!(
        collector.mappings(),
        vec![
            CollectedMapping {
                contig_id: 0,
                assembly_strand: 0,
                contig_offset: 79,
                is_mate: false,
                mismatch: 0,
                mapping_strand: 0,
                read_id: 4,
            },
            CollectedMapping {
                contig_id: 0,
                assembly_strand: 0,
                contig_offset: 89,
                is_mate: false,
                mismatch: 0,
                mapping_strand: 0,
                read_id: 5,
            },
            CollectedMapping {
                contig_id: 0,
                assembly_strand: 1,
                contig_offset: 79,
                is_mate: false,
                mismatch: 0,
                mapping_strand: 0,
                read_id: 18,
            },
            CollectedMapping {
                contig_id: 0,
                assembly_strand: 1,
                contig_offset: 89,
                is_mate: false,
                mismatch: 0,
                mapping_strand: 0,
                read_id: 17,
            },
        ]
    );
}

#[test]
fn clipped_forward_and_reverse_mapping_coordinates_match_cpp() {
    let temp = TempDir::new();
    let (contigs, _library, reads) = combined_fixture(&temp);
    let mut mapper = HashMapper::default();
    mapper.load_and_build(&contigs, 100, 31, 8).unwrap();
    mapper.set_mapping_threshold(75, 0.8);
    assert_eq!(mapper.try_map(&reads[4], 4), mapping(0, 79, 4, 20, 99, 0));
    assert_eq!(
        mapper.try_map(&reverse_complement(&reads[4]), 4),
        mapping(0, 79, 4, 0, 79, 1)
    );
    assert_eq!(
        mapper.try_map(&reads[17], 17),
        mapping(110, 199, 17, 0, 89, 0)
    );
    assert_eq!(
        mapper.try_map(&reverse_complement(&reads[17]), 17),
        mapping(110, 199, 17, 10, 99, 1)
    );
}

#[test]
fn paired_insert_estimation_and_mate_rescue_match_cpp() {
    let temp = TempDir::new();
    let (contigs, library, _contig, reads) = paired_fixture(&temp);
    let mut mapper = HashMapper::default();
    mapper.load_and_build(&contigs, 200, 31, 8).unwrap();
    mapper.set_mapping_threshold(75, 0.8);
    assert_eq!(mapper.try_map(&reads[0], 0), mapping(100, 199, 0, 0, 99, 0));
    assert_eq!(mapper.try_map(&reads[1], 1), mapping(300, 399, 1, 0, 99, 1));
    assert_eq!(mapper.try_map(&reads[4], 4), mapping(0, 99, 4, 0, 99, 1));
    assert!(!mapper.try_map(&reads[5], 5).valid);

    let libraries = SequenceLibCollection::read(&library).unwrap();
    let insert_sizes = mapper.estimate_insert_size(&libraries);
    assert_eq!(
        insert_sizes,
        vec![InsertSize {
            mean: 300.0,
            sd: 0.0
        }]
    );
    let mut collector = MappingResultCollector::new(mapper.refseq().seq_count());
    mapper
        .map_to_contigs(&libraries, &insert_sizes, &mut collector)
        .unwrap();
    assert_eq!(
        collector.mappings(),
        vec![CollectedMapping {
            contig_id: 0,
            assembly_strand: 0,
            contig_offset: 99,
            is_mate: true,
            mismatch: 0,
            mapping_strand: 1,
            read_id: 5,
        }]
    );
}

#[test]
fn local_records_and_duplicate_runs_match_cpp_multisets() {
    let temp = TempDir::new();
    let (contigs, library, _reads) = combined_fixture(&temp);
    for (index, threads) in [1, 4, 4].into_iter().enumerate() {
        let output = temp.path(&format!("combined-{index}.local.fa"));
        assert_success(&local_command(
            &contigs, &library, &output, threads, 100, 11, 41,
        ));
        assert_local_records(&output, COMBINED_LOCAL, "2 238\n");
    }
}

#[test]
fn sparse_mapping_produces_empty_cpp_compatible_output() {
    let temp = TempDir::new();
    let contigs = temp.path("sparse-contigs.fa");
    write_contigs(
        &contigs,
        &[("k9_0".to_string(), 1, dna(200, 0x666666666666666))],
    );
    let reads = vec![dna(100, 0x777777777777777), dna(100, 0x888888888888888)];
    let library = temp.path("sparse-library");
    build_library(&library, &reads, false);
    let output = temp.path("sparse.local.fa");
    assert_success(&local_command(&contigs, &library, &output, 1, 200, 11, 41));
    assert_local_records(&output, "", "0 0\n");
}

#[test]
fn idba_bubble_palindrome_and_short_cases_match_cpp() {
    let high = b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec();
    let low = b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec();
    let mut reads = vec![high.clone(); 10];
    reads.push(low);
    let assembled = launch_idba(&reads, &high, 3, 9, 2);
    assert_eq!(assembled.len(), 1);
    assert_eq!(assembled[0].sequence, high);
    assert_eq!(assembled[0].info.kmer_size(), 7);
    assert_eq!(assembled[0].info.kmer_count(), 293);
    assert_eq!(assembled[0].info.in_edges(), 0);
    assert_eq!(assembled[0].info.out_edges(), 0);

    let palindrome_reads = vec![b"ATAT".to_vec(), b"ATAT".to_vec()];
    assert!(launch_idba(&palindrome_reads, b"ATAT", 4, 4, 2).is_empty());
    assert!(launch_idba(&[b"ACG".to_vec()], b"ACGT", 5, 5, 2).is_empty());
}

#[test]
fn local_k255_matches_cpp_headers_and_sequences() {
    let temp = TempDir::new();
    let source = dna(1600, 0x999999999999999);
    let reads = vec![source[..800].to_vec(), source[800..].to_vec()];
    let contigs = temp.path("k255-contigs.fa");
    write_contigs(
        &contigs,
        &[("k255_0".to_string(), 1, source[600..1000].to_vec())],
    );
    let library = temp.path("k255-library");
    build_library(&library, &reads, false);
    let output = temp.path("k255.local.fa");
    assert_success(&local_command(
        &contigs, &library, &output, 1, 300, 255, 255,
    ));
    let expected = format!(
        ">lc_0_strand_0_id_0 flag=0 multi=1\n{}\n>lc_0_strand_1_id_0 flag=0 multi=1\n{}\n",
        String::from_utf8(reverse_complement(&source[..800])).unwrap(),
        String::from_utf8(source[800..].to_vec()).unwrap()
    );
    assert_local_records(&output, &expected, "2 1600\n");
}

#[test]
fn mapper_default_similarity_matches_cpp() {
    let temp = TempDir::new();
    let (contigs, _library, _contig, reads) = paired_fixture(&temp);
    let mut mapper = HashMapper::default();
    mapper.load_and_build(&contigs, 200, 31, 8).unwrap();
    let mut mismatched = reads[0].clone();
    for base in &mut mismatched[..6] {
        *base = match *base {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            b'T' => b'A',
            _ => b'N',
        };
    }
    assert!(!mapper.try_map(&mismatched, 100).valid);
}

#[test]
fn local_read_selection_caps_each_mapping_position_at_three() {
    let mut collector = MappingResultCollector::new(1);
    for read_id in 0..4 {
        let record = mapping(0, 10, read_id, 20, 99, 0);
        assert_eq!(collector.add_single(&record, 200, 100, 50), 1);
    }
    assert_eq!(collector.selected_read_ids(0, 0), vec![0, 1, 2]);
}
