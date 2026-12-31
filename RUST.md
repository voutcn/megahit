# MEGAHIT Rust implementation

This document describes the native Rust implementation on the `megahit-rust`
branch. The [README](README.md) covers installation, command-line usage, and the
measured correctness and performance evidence.

## Design and crate layout

The implementation is a native Rust port of MEGAHIT's driver and assembly
algorithms. The C++ implementation is used only as a development and benchmark
oracle; the accepted Rust binaries do not link to it or invoke it during an
assembly.

`rust/` is one Cargo crate using Rust edition 2024 and requiring Rust 1.100 or
newer. It builds two executables that must be deployed together:

- `megahit` is the user-facing driver. `rust/src/bin/megahit.rs` is a thin entry
  point to `driver::main_entry()` in `rust/src/driver.rs`.
- `megahit_core` exposes the stage-level commands in
  `rust/src/bin/megahit_core.rs`: `buildlib`, `count`, `read2sdbg`, `seq2sdbg`,
  `iterate`, `assemble`, `local`, `readstat`, `filterbylen`, `contig2fastg`,
  `dumpversion`, `kmax`, and the CPU feature checks.

The driver resolves `megahit_core` next to its own executable with
`current_exe()`. Copying only the driver into a `bin` directory therefore does
not make a complete installation.

The locked direct dependencies are deliberately small:

- `rayon = 1.11.0` provides explicitly sized thread pools and parallel iterators.
- `serde_json = 1.0.154` supports persisted driver options.

The remaining functionality uses Rust's standard library and the system `gzip`
and `bzip2` executables. Release builds use `opt-level = 3`, thin LTO, and one
code-generation unit. `RUSTFLAGS="-C target-cpu=native"` enables instructions
for the build machine; omitting it produces the portable build for the selected
target architecture. CPU targeting is a compile-time choice, not transparent
run-time dispatch.

## End-to-end assembly pipeline

`Driver::execute` in `rust/src/driver.rs` performs the following sequence:

1. Validate options and inputs, choose the k-list and memory allowance, and save
   the resolved options in `options.json`.
2. Create the read-library description and run `megahit_core buildlib` to produce
   the packed sequence package and metadata.
3. For the first k, run count followed by seq2sdbg by default, or
   read2sdbg directly when --kmin-1pass (or --min-count 1) is set, then run
   assemble on its graph.
4. For each larger k, optionally run `local` assembly, run `iterate` to extract
   next-k edges, run `seq2sdbg` to construct the next graph, and `assemble` it.
5. Merge and length-filter the intermediate contigs into
   `final.contigs.fa`, then write the `done` marker.

Temporary files are removed after successful stages unless `--keep-tmp-files`
is set. `--tmp-dir` selects a different scratch parent. The driver supports
memory-aware early termination and writes the corresponding resolved options.

## Implementation modules

The public module boundaries are declared in `rust/src/lib.rs`.

| Area | Modules and responsibilities |
|---|---|
| Sequence representation | `sequence` reads FASTA/FASTQ, stores packed 2-bit sequences, handles reverse complements, and implements sequence packages. `kmer` provides `Kmer<WORDS>` for one through eight 64-bit words, canonical forms, shifts, and all odd k through `MAX_K = 255`. |
| Input and library format | `io` abstracts plain and compressed streams. `read_lib` builds and reads the C++-compatible `.lib_info` metadata and packed binary read packages, including paired, interleaved, fixed-length, variable-length, and empty inputs. |
| K-mer processing | `kmer_counter` selects solid k-mers and mercy candidates. `read_to_sdbg` and `seq_to_sdbg` construct graphs from reads and previous-k contigs. `kmsort` implements packed k-mer sorting. |
| External-memory sorting | `differential_sort` partitions work into buckets, encodes differential offsets, bounds in-flight output, and consumes results in deterministic bucket/rank order. Its memory accounting includes packed input, per-thread metadata, sort working space, and output objects. |
| Graph storage and traversal | `sdbg` reads and writes SdBG records, multiplicity and tip metadata, and graph navigation. `rank_select` implements packed rank/select primitives. `forward_lookup` provides an optional direct `ForwardLookup` representation with the packed rank/select fallback. |
| Assembly | `unitig_graph` constructs and refreshes unitigs, selects paths deterministically, and handles graph mutations. `pruning` implements tips, bubbles, weak-link handling, and the `assemble` command. |
| Contig output | `contig_output` preserves identifiers, flags, multiplicities, length filtering, and stable vertex order. Parallel preparation is emitted in bounded 1,024-vertex blocks instead of buffering the entire contig set. |
| Iteration and local assembly | `iterate` extracts next-k edges. `localasm` implements mapping, insert-size estimation, and local read selection. `idba` implements the local IDBA graph assembly used by the `local` command. |
| Utilities and orchestration | `flat_hash` supplies compact lookup storage, `driver` implements CLI/options, checkpoints, temporary paths, and stage orchestration, and `contig_output` supplies the final filtering/output behavior. |

### Packed data and binary compatibility

`Kmer<WORDS>` packs two bits per base and 32 bases per 64-bit word, with
one-to-eight-word representations covering k=1 through k=255. Shift, reverse
complement, canonicalization, and unused-tail-bit behavior are pinned by literal
fixtures and C++-derived fixtures.

The read-library and SdBG formats intentionally retain the established binary
layouts. This permits direct comparisons of metadata, packed reads, graph
records, and downstream contigs with the C++ oracle. It also means that bugs in
record layout, multiplicity saturation, or metadata ordering are compatibility
failures rather than cosmetic differences.

`ForwardLookup` stores per-edge ranks and last-symbol positions in `u32`
vectors when the graph supports that index range. Larger or unsupported graphs
retain the packed rank/select path, with fallback behavior covered by tests.

### Local insert-size semantics

Local assembly uses the mapped-read insert-size histogram to choose local read
pools. C++ `Histgram<int>::mean()` performs integer division, while its variance
calculation uses a floating-point sum. `histogram_stats` in `localasm.rs`
reproduces both behaviors: the mean is truncated to an integer, and the standard
deviation retains the untruncated floating mean. This distinction affects local
assembly boundaries and was required for exact Rhodobacter output compatibility.

### Parallelism and deterministic results

Rayon pools are constructed with the requested thread count. Parallelism does
not change the required output contract:

- Loop and simple-path choices in graph construction and refresh use
  deterministic selection.
- Contig records are emitted in stable vertex order with bounded output blocks.
- Stable intermediate files must match bytewise between accepted runs.
- `.local.fa` and `.bubble_seq.fa` can vary in emission order under parallel
  scheduling. Their complete decoded `(header, sequence)` record multisets must
  match, including duplicate records.
- `final.contigs.fa` and `quast/report.tsv` always require raw byte equality;
  contig normalization or aggregate-statistic comparison is not accepted.

Measured active-worker counters represent overlapping activity, not configured
pool capacity. Tests therefore use bounded synchronization to verify actual
parallel execution instead of assuming that short tasks must overlap.

### Memory behavior

The driver accepts an absolute byte budget with `-m` or a fraction of detected
available memory below 1. `--mem-flag` selects the graph builder's memory mode.
Sorting and graph-building stages calculate working-memory requirements from
input packages, bucket metadata, offsets, in-flight outputs, and thread counts;
bounded passes are used when the allowance requires them.

The 64 GiB, `--mem-flag 2` benchmark setting is a test configuration, not a
requirement for every input. Peak resident memory is recorded independently
with the platform's `/usr/bin/time`; estimates and actual RSS are reported as
separate quantities.

## Input handling

The driver supports paired-end (`-1`/`-2`), interleaved paired-end (`--12`),
single-end (`-r`), and mixed comma-separated libraries. Plain, gzip, and bzip2
FASTA/FASTQ inputs are accepted.

`io` recognizes compression from the file signature and starts `gzip -dc` or
`bzip2 -dc`, reading the child's stdout as a stream. The assembler does not
write named pipes or decompress a separate on-disk copy. Compressor failures
and malformed or truncated records are reported as errors. Empty valid inputs
and the zero-length-node boundary at k=1 have explicit regression coverage.

## Options, checkpoints, and continuation

`options.json` stores the resolved input paths, k-list, memory, thread, and
assembly settings. `checkpoints.txt` records completed driver stages. Each
checkpoint is persisted only after its stage succeeds.

`megahit --continue -o out` loads `out/options.json` and resumes after the last
recorded checkpoint. If that options file is missing, the driver starts a
normal run. If options exist but `checkpoints.txt` is absent, the saved options
are loaded with an empty checkpoint log. A clean re-run should use a fresh
output directory or the explicit force option.

## Validation and reproducibility

Prepare the downloaded C++ differential-test oracle, then run the source-level
suites with:

```sh
bash benchmark/prepare_oracle.sh
cargo fmt --manifest-path rust/Cargo.toml -- --check
cargo test --manifest-path rust/Cargo.toml --locked
python3 -m unittest discover -s benchmark -t . -p 'test_*.py' -v
```

Coverage includes primitive and binary-format fixtures, k=1 through k=255,
malformed and compressed input, low-memory batches, local assembly,
deterministic graph/output behavior, and bundled end-to-end assemblies. The C++
oracle is used for comparison fixtures and benchmarks only. It is downloaded
from the pinned upstream revision `e2342251cadbe1f4a20b671a9794a6ec09931e4e`
into Git-ignored `benchmark/tools/megahit-cpp`, with `benchmark/oracle.patch`
applied and verified byte-for-byte. This keeps third-party source out of Git while
retaining deterministic C++ oracle behavior. `bash benchmark/prepare_oracle.sh`
builds its binaries into `release/`; normal Rust assemblies do not use them.

The benchmark harness pins dataset URLs, sizes, MD5 values, and selected-read
SHA256 values. Preparation validates complete FASTQ pairs and reference
packages. Execution records source revisions, binary hashes, compiler flags,
commands, environment, timing, and peak RSS. Datasets, results, scratch files,
and third-party benchmarking source are excluded from Git.

For native Rust versus C++ acceptance:

```sh
bash benchmark/prepare_oracle.sh
python3 benchmark/benchmark.py prepare
python3 benchmark/rust_benchmark.py build
python3 benchmark/rust_benchmark.py execute --run-set NAME
python3 benchmark/rust_benchmark.py verify --run-set NAME
```

For Linux and the two additional GAGE-B datasets:

```sh
bash benchmark/prepare_tools.sh
python3 benchmark/prepare_extended.py
python3 benchmark/linux_check.py --platform linux/arm64
python3 benchmark/linux_benchmark.py --run-set NAME --platform linux/arm64
```

The Docker build uses
`rust:1.100.1-bookworm@sha256:ee8a3230f0354f37138a93947f3e75893448215e160623e125340aa2da114b1d`.
Assembly containers receive a read-only source mount and isolated writable
output directories. The downloaded C++ oracle is mounted separately at
`/oracle`, also read-only. QUAST uses its pinned image on the host; no Docker
socket is mounted into assembly containers.

`bash benchmark/pre_push.sh` runs the host checks. `--full` additionally
requires a clean committed tree and runs dataset validation, Docker Linux
checks, and the five-run extended acceptance. Logs and machine-readable
provenance remain in ignored `build/` and `benchmark/results/` directories.

## Measured status and scope

The native benchmark environment is an Apple M3 Ultra with 32 physical cores
and 512 GiB RAM, using Rust/Cargo 1.100.1 and the release settings above.
Correctness was also exercised on native Linux ARM64 and macOS ARM64. Linux
AMD64 and other architectures have not been validated.

The README records the exact source revision, output FASTA and QUAST SHA256 values,
three-run native timing distributions, and five-run Linux/macOS comparisons.
The requested 2× speed target remains **unmet**. Timing distributions and
explicit median Rust/C++ ratios are reported rather than inferred from selected
individual runs.

### Linux scheduling and CPU targeting

A generic ARM64 build took 30.05s versus 30.27s for the native
`target-cpu=native` build on Staphylococcus. The small difference does not
explain the Linux slowdown. The corresponding C++ run took 17.89s, with 190.42s
of user CPU time and 1.07s of system CPU time; the native Rust run used 98.38s
of user CPU time and 53.23s of system CPU time. Profiling recorded 1,134,342
`sched_yield` calls for Rust versus 47 for C++ and 643,093 versus 65,054 futex
calls. The principal Linux-specific cost is therefore scheduling and
synchronization, not Apple instruction selection.

Worker-pool and spinning-output-credit experiments were rejected: they increased
wall time or CPU consumption without changing the required output semantics.
Future optimization must reduce this overhead while preserving deterministic
outputs and bounded memory. The requested 2× target remains **unmet**; these
are individual measurements, not a stable median. The raw profile is in the Git-ignored
`benchmark/results/linux-perf-candidate-1/report-flat.txt`, with measurements
and source provenance in `benchmark/results/linux-optimization-review-1/summary.json`.

Historical design and milestone details are in
`docs/superpowers/specs/2026-12-27-megahit-rust-design.md` and
`docs/superpowers/plans/2026-12-27-megahit-rust.md`. Dataset, Linux, and
pre-push details are in `benchmark/README.md` and
`docs/superpowers/specs/2026-12-30-linux-testing-design.md`.
