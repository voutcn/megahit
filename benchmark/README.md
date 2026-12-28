# Reproducible MEGAHIT benchmarks

This harness assembles fixed public E. coli K-12 MG1655 and Saccharomyces cerevisiae S288c Illumina datasets, measures native runtime and peak memory, evaluates assemblies with QUAST 5.3.0, and requires exact repeatability.

## Fixed inputs

- `ERR008613`: 14,214,324 E. coli read pairs from Illumina's assembly-algorithm development dataset; reference `GCF_000005845.2_ASM584v2`.
- `ERR1938683`: 3,318,467 wild-type S288c read pairs from the Giordano et al. assembly study (`PRJEB19900`); reference `GCF_000146045.2_R64`.

Accession URLs, published MD5 values, byte counts, reference URLs, expected pair/base counts, and k-mer lists are pinned in `datasets.json`. Downloaded files also receive local SHA256 provenance.

## Native build

The benchmark uses a one-level `release/` build directory so MEGAHIT's test-data lookup works correctly:

```bash
cmake -S . -B release \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=/opt/homebrew/opt/llvm/bin/clang \
  -DCMAKE_CXX_COMPILER=/opt/homebrew/opt/llvm/bin/clang++ \
  -DCMAKE_CXX_FLAGS="-I/opt/homebrew/opt/libomp/include -mcpu=apple-m3" \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG" \
  -DCMAKE_EXE_LINKER_FLAGS="-L/opt/homebrew/opt/libomp/lib -Wl,-rpath,/opt/homebrew/opt/libomp/lib" \
  -DOpenMP_CXX_FLAGS="-Xpreprocessor -fopenmp" \
  -DOpenMP_CXX_LIB_NAMES=omp \
  -DOpenMP_omp_LIBRARY=/opt/homebrew/opt/libomp/lib/libomp.dylib
cmake --build release --parallel 32
cmake --build release --target simple_test --parallel 1
```

LLVM 23.1.6 and libomp are expected under `/opt/homebrew/opt`. The complete source and build provenance is recorded for each run set.

## Native Rust acceptance

The Rust driver and core are independent native binaries. Build and run the three-repetition acceptance benchmark from the repository root:

```bash
python3 benchmark/rust_benchmark.py build
python3 benchmark/rust_benchmark.py execute --run-set NAME
python3 benchmark/rust_benchmark.py verify --run-set NAME
MEGAHIT_RUST_RUN_SET=NAME cargo test --manifest-path rust/Cargo.toml \
  --test end_to_end real_datasets_match_accepted_cpp_baseline_and_speed_gate \
  -- --ignored --exact
```

`build` uses the locked Cargo graph, release `opt-level=3`, thin LTO, one code-generation unit, and `RUSTFLAGS="-C target-cpu=native"`. `execute` rebuilds with the same flags, verifies prepared input and binary provenance, creates three fresh run directories per dataset, and measures wall time and peak RSS with `/usr/bin/time -l`. It uses 24 threads for E. coli, 32 for yeast, 64 GiB with `--mem-flag 2`, and the same fixed environment and QUAST Docker image as the C++ baseline.

The verifier requires every fresh final FASTA and QUAST TSV to be byte-identical to `m3-native-e234225`, and requires the median Rust/C++ wall-time ratio to be at most 1.00 for each dataset. Every retained intermediate file is compared with the corresponding C++ run: stable files must match byte-for-byte, while `.local.fa` and `.bubble_seq.fa` must match as decoded record multisets. `REPORT.md`, `summary.json`, and `verification.json` record hashes, per-run timing and RSS distributions, ratios, build flags, and intermediate comparisons. Run directories and scratch directories are deliberately rejected when nonempty.

## Commands

Run from the repository root:

```bash
python3 -m unittest benchmark/test_benchmark.py -v
python3 -m unittest benchmark/test_determinism.py -v
python3 benchmark/benchmark.py prepare
python3 benchmark/benchmark.py execute --run-set NAME
python3 benchmark/benchmark.py verify --run-set NAME
python3 benchmark/benchmark.py report --run-set NAME
```

`prepare` verifies all downloads and full FASTQ pairs. `execute` uses the native `release/megahit` binary, runs each dataset at 8, 16, 24, and 32 threads, selects the fastest, obtains three final repetitions, and evaluates them with the digest-pinned QUAST Docker image. `verify` requires all three final FASTA and QUAST TSV outputs to be present and byte-identical. `report` rechecks those outputs and writes `REPORT.md`, `summary.tsv`, and `summary.json` under `benchmark/results/NAME/`.

Run directories must be fresh. Assemblies run sequentially with 64 GiB as the SdBG memory allowance, `--mem-flag 2`, explicit k-mer lists, fixed OpenMP/locale settings, and per-run scratch directories. Timing and memory vary between runs; final `final.contigs.fa` and `quast/report.tsv` files must be byte-identical across all three selected repetitions.

## Outputs

- `benchmark/data/provenance.json`: input hashes, read statistics, and reference statistics.
- `benchmark/results/NAME/build-provenance.json`: source, compiler, build, host, binary, and test provenance.
- `benchmark/results/NAME/selection.json`: all thread-tuning measurements and selected thread counts.
- `benchmark/results/NAME/<dataset>/final-{1,2,3}/`: commands, logs, timing, assembly, and QUAST results.
- `benchmark/results/NAME/verification.json`: exact-repeatability evidence, raw final-FASTA statistics, and diagnostic intermediate-FASTA hashes. QUAST's main report rows retain its default contig filtering.
- `benchmark/results/NAME/REPORT.md`: accepted human-readable baseline.

Raw datasets and scratch files are ignored by Git. Benchmark results remain visible for future development comparisons.

## Accepted baseline: `m3-native-e234225`

The accepted run used source revision `e2342251cadbe1f4a20b671a9794a6ec09931e4e` plus the determinism and compiler-compatibility changes below, LLVM/libomp 23.1.6, and effective Release flags `-O3 -DNDEBUG -mcpu=apple-m3`. E. coli selected 24 threads and yeast selected 32 threads from the 8/16/24/32-thread tuning matrix.

| Dataset | Raw contigs | Raw total bp | N50 | NG50 | Genome fraction | Misassemblies | Median wall (range), s | Peak RSS (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli `ERR008613` | 116 | 4,576,085 | 110,359 | 110,359 | 98.431% | 3 | 158.16 (156.01–159.56) | 9.23 |
| S288c `ERR1938683` | 858 | 11,810,060 | 97,962 | 94,080 | 95.709% | 17 | 82.08 (80.62–82.19) | 3.58 |

Raw statistics come from `final.contigs.fa`. Reference metrics come from QUAST 5.3.0; its main rows use the default contig filter and are available without modification in each run's `quast/report.tsv`.

| Threads | E. coli wall (s) | Yeast wall (s) |
|---:|---:|---:|
| 8 | 231.24 | 116.31 |
| 16 | 170.08 | 86.78 |
| 24 | 156.01 | 80.74 |
| 32 | 160.28 | 80.62 |

### Exact repeatability

All three final repetitions at each selected setting produced identical final FASTA and QUAST TSV bytes for each dataset:

| Dataset | Final FASTA SHA256 | QUAST TSV SHA256 |
|---|---|---|
| E. coli | `3b06868cc3a91e17eeb1007fccef1e3604b3b75fd2db56f8428fe9e422567d74` | `126e354bac2920c3747d89d1fb1c685099204bff0b3a249dc95d8038b664e28b` |
| Yeast | `c01989b8431daba80ce92e17b3f27032c7079039bfa2fa6fbbcdcc9fdd2f1a33` | `3a5845c318bfc1be2afd35bd4b731406a3b03676eb9a74f715b982052a7b2848` |

All four tuning thread counts also produced the same final hash within each dataset.

### Changes required for this baseline

- Added the standard `<cstdlib>` include to `src/parallel_hashmap/phmap.h` for LLVM 23 compatibility.
- Made the schedule-dependent path-traversal phases in `UnitigGraph` construction and refresh deterministic. Initial parallel runs selected different high-multiplicity loop sequences; serializing these four phases removed that content variation.
- Changed `src/assembly/contig_output.cpp` to compute contig records in parallel and emit them in stable vertex order using bounded 1,024-vertex blocks. A separate `--no-local` regression verifies that short standalone contigs remain filtered.
- Passed `-mcpu=apple-m3` through preserved `CMAKE_CXX_FLAGS` because the project overwrites the Release cache value. Generated target flags and verbose compile lines prove the flag is effective, and provenance now rejects builds without it.
- Added manifest, read, reference, and binary hash checks before execution. Preparation regenerates derived inputs from MD5-verified archives, and execution uses those exact recorded paths.
- Made public `verify` require all three QUAST reports. Runtime provenance fixes `MEGAHIT_NUM_MERCY_FACTOR=1.0` and records relevant inherited OpenMP settings.
- Added 27 build, harness, integrity, and determinism tests, including effective M3 flags, file-mutation rejection, real-format QUAST parsing, a loop-containing two-run toy regression, and the short-contig regression. Affected cases failed before their fixes and pass on the accepted binary.

The project's complete `simple_test` target passed on the accepted binary. Three independent final runs and identical QUAST reports on both real datasets are the acceptance gate; normalized sequence comparisons were used only to diagnose the original failures.

### Result files

- [Accepted report](results/m3-native-e234225/REPORT.md)
- [Machine-readable summary (JSON)](results/m3-native-e234225/summary.json) and [TSV](results/m3-native-e234225/summary.tsv)
- [Three-run verification and intermediate hashes](results/m3-native-e234225/verification.json)
- [Build and harness provenance](results/m3-native-e234225/build-provenance.json)
- [Thread selection and all tuning measurements](results/m3-native-e234225/selection.json)
- Raw per-run commands, `driver.log`, timing files, assemblies, and QUAST reports under `results/m3-native-e234225/<dataset>/`

To reproduce, run the build and preparation commands above, then use `execute --run-set NAME` with a new run-set name, followed by `verify` and `report` with that name. Existing run directories are deliberately rejected to prevent stale-output reuse.
