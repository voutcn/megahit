# Native MEGAHIT Rust Rewrite Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Deliver an independent native Rust MEGAHIT implementation whose final FASTA and QUAST outputs are byte-identical to the accepted C++ baseline and whose median runtime is no slower on the fixed real datasets.

**Architecture:** Port the existing behavior in compatibility layers: primitives, read libraries, SdBG, sorting/iteration, assembly, local assembly, then the end-to-end driver. Use C++ only to generate regression fixtures and compare behavior; no C++ core is linked or invoked by the accepted Rust binaries.

**Tech Stack:** Rust 1.100.1, Cargo, `rayon` for deterministic parallel stages, standard-library process/file I/O, system `gzip`/`bzip2`, existing C++ oracle and benchmark harness.

**Spec:** `docs/superpowers/specs/2026-12-27-megahit-rust-design.md`

## Global Constraints

- Branch is `megahit-rust`; generated datasets and multi-gigabyte result artifacts stay out of Git.
- Support every odd k through 255, including the unchanged `simple_test` k=255 case.
- No C++ core dependency in the accepted Rust implementation. C++ is used only to produce regression fixtures.
- Require three fresh final FASTA and QUAST TSV outputs to be byte-identical to the accepted C++ baseline for `ERR008613` and `ERR1938683`.
- Stable intermediate artifacts require exact equality; schedule-dependent `.local.fa` and `.bubble_seq.fa` require decoded record-multiset equality rather than raw-byte equality.
- Require median Rust/C++ wall-time ratio `<= 1.00` for each real dataset, using three fresh runs and the C++-selected thread settings: 24 for E. coli and 32 for yeast.
- Keep Cargo dependencies minimal and locked; use system `gzip`/`bzip2` for compressed streams.
- Every milestone commit must include its design/verification evidence and must not be described as completion unless all gates pass.

## Review Focus

- Packed 2-bit sequence and k-mer layouts, unused-tail-bit cleaning, endianness, reverse-complement behavior, and k=255 boundaries are pinned by literal and C++ fixture tests in Tasks 1–4.
- Paired, interleaved, compressed, empty, malformed, and fixed/variable-length reads can change read-library order and metadata; behavior is pinned in Task 2.
- Thread scheduling can change loop selection and output order; deterministic construction/refresh and ordered emission are pinned by toy and real duplicate-run tests in Tasks 5 and 7.
- SdBG record layout, multiplicity sentinels, tip labels, and text metadata can silently diverge; compatibility is pinned in Tasks 3–4.
- Whole-graph buffering, parallel overhead, and native optimization can make Rust slower or exceed memory limits; bounded output and native timing/RSS comparisons are pinned in Tasks 5 and 7.

---

### Task 1: Cargo scaffold and primitive compatibility

**Files:**
- Create: `rust/Cargo.toml`
- Create: `rust/src/lib.rs`
- Create: `rust/src/sequence.rs`
- Create: `rust/src/kmer.rs`
- Create: `rust/src/bin/megahit_core.rs`
- Create: `rust/tests/primitives.rs`

**Interfaces:**
- `pub const MAX_K: usize = 255`.
- `PackedSequence::from_ascii(&[u8]) -> PackedSequence`, `base_at(index) -> u8`, `reverse_complement() -> PackedSequence`, `to_ascii() -> Vec<u8>`.
- `Kmer<const WORDS: usize>` supporting 1–4 words with `from_packed(&[u64], offset, k)`, `reverse_complement(k)`, `shift_append(ch, k)`, `shift_preappend(ch, k)`, `unique_format(k)`, `base_at(index)`, and `set_base(index, ch)`.
- Core commands `dumpversion`, `kmax`, `readstat`, `filterbylen`, `contig2fastg`, `checkcpu`, `checkpopcnt`, and `checkbmi2`.

- [ ] **Step 1: Add failing primitive fixtures.** Cover k=1, 21, 31, 32, 33, 63, 64, 65, 127, 141, and 255; round trips, reverse complements, shifts, canonical forms, tail-bit cleaning, FASTA/FASTQ parsing, filtering, and FASTG output. Include literal expected values derived independently of the implementation.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test primitives`.** Expected: failure because the crate and behavior do not exist.
- [ ] **Step 3: Implement the crate and primitive commands.** Match `src/sequence/kmer.h` and `src/sequence/sequence_package.h` layouts and `src/tools/*.cpp` behavior. Add only the locked `rayon` dependency needed by later parallel stages.
- [ ] **Step 4: Rerun primitive tests and `cargo test --manifest-path rust/Cargo.toml`.** Expected: all pass with no warnings.
- [ ] **Step 5: Commit the scaffold and primitives.** Include the compatibility map and test evidence in the commit description.

### Task 2: C++-compatible read-library and sequence packages

**Files:**
- Create: `rust/src/read_lib.rs`
- Create: `rust/src/io.rs`
- Create: `rust/tests/read_lib.rs`
- Modify: `rust/src/bin/megahit_core.rs`

**Interfaces:**
- `SequencePackage::{clear, reserve_bases, reserve_sequences, seq_count, base_count, max_length, append_string_sequence, append_compact_sequence, append_reversed_compact_sequence, fetch_sequence, build_index, write_sequences}`.
- `SequenceLibCollection::build(lib_file, out_prefix) -> Result<()>`, `read(path) -> Result<SequenceLibCollection>`, and `get_size(path) -> Result<(i64, i64)>`.
- Core command `buildlib`, accepting the same options as C++ `main_buildlib.cpp`.

- [ ] **Step 1: Generate C++ fixtures from bundled reads.** Use the C++ `buildlib` on paired, interleaved, gzip, bzip2, empty, and variable-length inputs. Add Rust tests requiring byte-identical `.bin` and `.lib_info`, plus matching decoded packages and metadata.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test read_lib`.** Expected: failure because build/read support is absent.
- [ ] **Step 3: Implement binary sequence records and library orchestration.** Preserve C++ record lengths, packed 2-bit words, fixed-length optimization, lookup indexing, paired-read parity checks, and metadata text layout. Stream compressed inputs through system tools.
- [ ] **Step 4: Rerun read-library and full tests.** Expected: all pass, including exact C++ fixture comparisons.
- [ ] **Step 5: Commit the read-library implementation.** Document binary compatibility and fixture coverage in the commit description.

### Task 3: SdBG metadata, records, and k-mer counting

**Files:**
- Create: `rust/src/sdbg.rs`
- Create: `rust/src/kmer_counter.rs`
- Create: `rust/tests/sdbg.rs`
- Modify: `rust/src/bin/megahit_core.rs`

**Interfaces:**
- `SdbgItem::{w, last, tip, mul}` with the C++ 16-bit layout and sentinel behavior.
- `SdbgMeta::serialize`/`deserialize`, including sorted bucket records and aggregate counts.
- `Sdbg::{load_from_file, size, k, next_simple_path_edge, prev_simple_path_edge, reverse_complement}`.
- Core command `count`, producing C++-compatible edge files and candidate counts.

- [ ] **Step 1: Add failing SdBG fixtures.** Use literal packed-item cases and C++-generated `count` fixtures from `test_data`, including small/large multiplicities, tips, metadata sorting, and empty graphs.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test sdbg`.** Expected: failure because SdBG support is absent.
- [ ] **Step 3: Implement SdBG records, metadata, loading/traversal, and k-mer counting.** Match `sdbg_item.h`, `sdbg_meta.cpp`, `sdbg_raw_content`, and `KmerCounter` behavior while keeping k=255 support.
- [ ] **Step 4: Rerun SdBG and full tests.** Expected: all pass, with exact stable-artifact comparisons and semantic comparisons for any schedule-dependent records.
- [ ] **Step 5: Commit SdBG and counting.** Include format and multiplicity compatibility evidence in the commit description.

### Task 4: Read/sequence-to-SdBG and iterative-edge extraction

**Files:**
- Create: `rust/src/read_to_sdbg.rs`
- Create: `rust/src/seq_to_sdbg.rs`
- Create: `rust/src/iterate.rs`
- Create: `rust/tests/sorting.rs`
- Modify: `rust/src/bin/megahit_core.rs`

**Interfaces:**
- Core commands `read2sdbg`, `seq2sdbg`, and `iterate` with C++-equivalent options.
- Deterministic parallel sorting that preserves C++ record ordering where the oracle is stable and decoded record equality where it is schedule-dependent.
- C++-compatible `ContigFlankIndex` and `KmerCollector` behavior for next-k extraction.

- [ ] **Step 1: Add failing sorting and iteration fixtures.** Use C++ to produce read2sdbg, seq2sdbg, and iterative-edge artifacts on bundled reads and loop cases. Include mercy filtering, multi-k runs, empty input, and k=255.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test sorting`.** Expected: failure because these stages are absent.
- [ ] **Step 3: Implement the three stages.** Match `Read2SdbgS1/S2`, `SeqToSdbg`, and `ContigFlankIndex` behavior, memory bounds, and C++ output ordering semantics. Use `rayon` only where results remain deterministic.
- [ ] **Step 4: Rerun sorting and full tests.** Expected: all pass with exact stable-artifact comparisons and semantic record comparisons where required.
- [ ] **Step 5: Commit the sorting and iteration stages.** Document deterministic behavior and comparison evidence in the commit description.

### Task 5: Unitig graph, pruning, and ordered contig output

**Files:**
- Create: `rust/src/unitig_graph.rs`
- Create: `rust/src/pruning.rs`
- Create: `rust/src/contig_output.rs`
- Create: `rust/tests/assembly.rs`
- Modify: `rust/src/bin/megahit_core.rs`

**Interfaces:**
- Core command `assemble` with the options consumed by `main_assemble.cpp`.
- `UnitigGraph::{new, refresh, refresh_disconnected, vertex_to_dna_string}` with deterministic loop/path behavior.
- `OutputContigs` preserving flags, IDs, multiplicities, short-contig filters, and stable vertex order using bounded 1,024-vertex blocks.

- [ ] **Step 1: Add failing assembly and duplicate-run fixtures.** Require C++-identical records for toy graphs and loop cases, including `--no-local`, short standalone filtering, pruning levels, and repeated 32-thread runs.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test assembly`.** Expected: failure because graph assembly is absent.
- [ ] **Step 3: Implement graph construction, refresh, pruning, bubble/weak-link handling, and output.** Match C++ behavior and deterministic loop choices while bounding output memory.
- [ ] **Step 4: Rerun assembly and full tests.** Expected: all pass, including exact record identity and duplicate-run identity.
- [ ] **Step 5: Commit assembly and pruning.** Include graph/output compatibility and bounded-memory evidence in the commit description.

### Task 6: Local mapping and IDBA local assembly

**Files:**
- Create: `rust/src/localasm.rs`
- Create: `rust/src/idba.rs`
- Create: `rust/tests/localasm.rs`
- Modify: `rust/src/bin/megahit_core.rs`

**Interfaces:**
- Core command `local` with C++-equivalent options.
- `HashMapper::{load_and_build, map_to_contigs, estimate_insert_size}` and `RunLocalAssembly` with C++-compatible local-contig records.

- [ ] **Step 1: Add failing local-assembly fixtures.** Require matching local-contig sequences and headers for C++ fixtures, including palindromes, short contigs, sparse mapping, and duplicate runs.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test localasm`.** Expected: failure because local assembly is absent.
- [ ] **Step 3: Implement mapping, insert-size estimation, and IDBA graph assembly.** Preserve C++ thresholds, local read selection, graph traversal, and output semantics without invoking the C++ core.
- [ ] **Step 4: Rerun local-assembly and full tests.** Expected: all pass; schedule-dependent local-file ordering is compared by decoded record multisets.
- [ ] **Step 5: Commit local assembly.** Include mapping/IDBA compatibility evidence in the commit description.

### Task 7: End-to-end driver, native benchmark, and optimization

**Files:**
- Create: `rust/src/driver.rs`
- Create: `rust/src/bin/megahit.rs`
- Create: `rust/tests/end_to_end.rs`
- Create: `benchmark/rust_benchmark.py`
- Modify: `benchmark/README.md`

**Interfaces:**
- Rust `megahit` command with existing input, output, k-mer, memory, thread, checkpoint, temporary-directory, preset, and test options.
- End-to-end acceptance report with C++/Rust output hashes, timing distributions, peak RSS, and median ratios.

- [ ] **Step 1: Add failing end-to-end tests.** Run bundled `--test` twice and require byte identity; then require three fresh final FASTA and QUAST TSV outputs to match the accepted C++ baseline for each real dataset.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --test end_to_end`.** Expected: failure because the driver and acceptance path are absent.
- [ ] **Step 3: Implement the Rust driver and checkpoints.** Match Python `src/megahit` option resolution, k-list heuristics, temporary-file behavior, stage orchestration, final merge/filtering, and environment controls.
- [ ] **Step 4: Run the full Rust suite and C++ `simple_test`.** Expected: all pass, including unchanged k=255 behavior and duplicate end-to-end runs.
- [ ] **Step 5: Run the native benchmark and optimize without changing output.** Measure three fresh runs per dataset at the C++-selected settings. Require median Rust/C++ ratio `<= 1.00` for each and identical final/QUAST outputs; record timing/RSS and commit only after both gates pass.
- [ ] **Step 6: Commit the complete native rewrite.** Detail every implemented stage, exact-output evidence, measured speed ratios, build flags, remaining limitations, and how to reproduce the benchmark.

## Execution Method

Use subagent-driven development for independent milestone implementations and reviews because the work spans several specialized modules, while keeping the milestones sequential because their interfaces depend on earlier stages. Each task gets a fresh implementer and reviewer; final whole-branch review follows Task 7.
