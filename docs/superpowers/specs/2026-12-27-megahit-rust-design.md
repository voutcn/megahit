# Native MEGAHIT Rust Rewrite Design

## Intent and why

Replace MEGAHIT's C++ core and Python driver with a native Rust implementation that can be maintained as a first-class assembler, while preserving the verified deterministic baseline as a regression oracle. The branch is `megahit-rust`; the C++ implementation remains available only for comparison during development.

## Goals

- Implement MEGAHIT's assembly stages and command-line behavior in Rust.
- Preserve existing read-library and SdBG binary formats so intermediate results can be compared directly with the C++ oracle.
- Produce byte-identical `final.contigs.fa` and QUAST TSV results to the accepted native C++ baseline for `ERR008613` and `ERR1938683` under identical inputs and parameters.
- Match or beat accepted native C++ wall time on the Apple M3 Ultra: Rust/C++ median ratio must be `<= 1.00` for each dataset, using three fresh runs and the empirically selected C++ thread settings.
- Keep optimized native compilation and reproducible dependency resolution.
- Commit each working compatibility milestone with detailed design and verification descriptions.

## Non-goals and anti-goals

- Do not link, embed, or invoke the C++ core as part of the accepted Rust implementation. It is a test oracle only.
- Do not substitute a different assembler, simplified graph algorithm, or wrapper and present it as MEGAHIT.
- Do not relax byte identity to approximate sequence statistics, canonicalized contigs, or aggregate-only comparisons.
- Do not accept a Rust implementation that is slower than the accepted native C++ baseline.
- Do not include generated multi-gigabyte datasets or result artifacts in Git.

## Constraints

- Current branch: `megahit-rust`, based on commit `613a5ac` containing the deterministic native C++ baseline and benchmark harness.
- Host: Apple M3 Ultra, 32 physical cores, 512 GiB RAM, macOS ARM64.
- Inputs: the fixed, checksum-verified E. coli MG1655 `ERR008613` and wild-type S288c `ERR1938683` reads and references already prepared under `benchmark/data/`.
- Accepted C++ output hashes and timings are recorded in `benchmark/results/m3-native-e234225/` and `benchmark/README.md`.
- Rust toolchain: `rustc` and `cargo` 1.100.1. Dependencies must be pinned in `Cargo.lock` and limited to libraries with a clear role.
- Accepted C++ thread settings are 24 for E. coli and 32 for yeast. C++ memory cap is 64 GiB with `--mem-flag 2`; equivalent behavior must be preserved.
- Final acceptance requires fresh output directories, identical input hashes and runtime parameters, and independent verifier success.

## Approaches considered

### Native Rust port of the existing algorithms

Port the C++ behavior module by module, including packed k-mers, binary formats, sorting, graph construction, pruning, local assembly, and the driver. This is the only approach that can meet the native-rewrite, byte-identity, and performance requirements together. It has the highest implementation effort but provides direct regression evidence at every stage.

### Rust orchestration over the C++ core

Use Rust's foreign-function interface to call the existing C++ implementation. This could reduce initial effort and preserve output, but it is a wrapper rather than a rewrite and is rejected for the accepted deliverable.

### Clean-room simplified Rust assembler

Build a new de Bruijn assembler with MEGAHIT-compatible command-line options. A simpler implementation could be useful independently, but algorithm and pruning differences would make byte identity on the real datasets unreliable. It is rejected for this requirement.

The selected approach is the native Rust port with C++ comparisons used only as development oracles.

## Architecture

Create a Cargo package under `rust/` with two binaries: `megahit_core` for stage-level subcommands and `megahit` for the end-to-end driver. The implementation is organized around explicit, testable boundaries:

- `sequence`: FASTA/FASTQ parsing, packed sequences, reverse complements, sequence packages, and read-library metadata.
- `kmer`: packed odd-k k-mers through k=255, including the existing `simple_test` case at k=255, with canonical forms, shifts, labels, and comparisons.
- `read_lib`: C++-compatible read-library and binary package reading/writing.
- `sdbg`: C++-compatible SdBG metadata, edge records, multiplicity, tips, and loading/traversal.
- `sorting`: solid k-mer selection, sequence-to-SdBG construction, iterative-edge extraction, and deterministic parallel sorting.
- `assembly`: unitig construction, pruning, bubbles, weak links, deterministic contig output, and statistics.
- `localasm`: mapping, insert-size estimation, local IDBA graph assembly, and local-contig generation.
- `driver`: checkpointing, options, CPU dispatch, temporary files, iterative k-mer orchestration, final merge/filtering, and command compatibility.

Use `rayon` for parallel stages where it preserves deterministic results. Use standard-library I/O and the system `gzip`/`bzip2` executables for compressed streams to avoid unnecessary native dependencies. Additional dependencies require a concrete performance or compatibility reason and a locked version.

## Compatibility and verification strategy

1. Port primitive operations and compare them with literal C++-derived fixtures.
2. Require byte identity for deterministic read-library metadata and binary sequence packages. For SdBG files and iterative edges, first establish whether the C++ oracle is stable at the selected thread count; require byte identity for stable artifacts and decoded record identity (including order and multiplicity) for artifacts whose raw ordering is schedule-dependent.
3. Require exact assembled contig records at the selected C++ thread settings, including IDs, flags, multiplicity, order, and sequence. Compare full end-to-end outputs on the bundled loop-containing test data before running real datasets.
4. Do not require raw-byte equality for artifacts that vary between accepted C++ repetitions, notably `.local.fa` and `.bubble_seq.fa`; compare their decoded record multisets instead. Raw byte equality remains mandatory for final FASTA and QUAST TSV outputs.
5. Run the fixed E. coli and yeast datasets and require exact final FASTA and QUAST TSV identity to the accepted C++ baseline, using three fresh Rust runs at the C++-selected thread settings.
6. Measure wall time and peak RSS with `/usr/bin/time -l`. Require median Rust wall time no greater than C++ for each dataset, then record ratios and memory use.
7. Run the existing `simple_test` target unchanged, including k=255, and new Rust unit/integration tests on every accepted commit.

## Milestones and commit structure

1. Cargo scaffold, native release profile, primitive sequence and k-mer operations, CLI utilities, and fixtures.
2. Read-library metadata, binary sequence packages, and C++-compatible read-library files.
3. SdBG binary records, k-mer counting, solid filtering, and read-to-SdBG construction.
4. Sequence-to-SdBG and iterative-edge extraction with deterministic sorting.
5. Unitig graph construction, pruning, deterministic contig output, and assembly statistics.
6. Local mapping and IDBA local assembly.
7. End-to-end Rust driver, full compatibility tests, native benchmark, and performance optimization.

Each milestone must build and pass its tests before commit. Commit messages will explain the compatibility surface, algorithmic behavior, test evidence, and any known remaining work.

## Performance plan

Use release optimization with thin or full LTO after measurement, one code-generation unit when beneficial, and `-C target-cpu=native` for this host. Benchmark with the same binary, inputs, memory cap, thread settings, environment, and sequential execution conditions as the C++ baseline. Profile before changing data structures. Preserve deterministic external-memory behavior where required for memory bounds and speed.

## Decisions made without additional user input

- A native port is selected because wrappers and simplified assemblers cannot satisfy the stated rewrite requirement.
- Intermediate C++-compatible formats are retained because they provide the strongest practical regression checks and interoperability.
- Generated datasets and result artifacts stay out of Git; source, tests, manifests, and concise summaries are committed.
- Performance acceptance uses the current C++ thread selections because they were empirically fastest on this host.
- The rewrite is considered complete only after all milestones and both hard acceptance gates pass. Intermediate milestone commits are not presented as completion.

## Remaining builder decisions

- Exact internal Rust data representations for packed graph storage and deterministic parallel scheduling.
- Whether LTO improves the final benchmark enough to justify its build cost.
- Which profiling results require algorithm-preserving optimization versus representation changes.
- Final mapping between existing C++ commands/options and Rust command modules, documented in the implementation plan.
