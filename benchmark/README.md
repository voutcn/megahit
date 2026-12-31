# Reproducible MEGAHIT benchmarks

This harness assembles fixed public E. coli K-12 MG1655 and Saccharomyces cerevisiae S288c Illumina datasets, measures native runtime and peak memory, evaluates assemblies with QUAST 5.3.0, and requires exact repeatability.

## Fixed inputs

- `ERR008613`: 14,214,324 E. coli read pairs from Illumina's assembly-algorithm development dataset; reference `GCF_000005845.2_ASM584v2`.
- `ERR1938683`: 3,318,467 wild-type S288c read pairs from the Giordano et al. assembly study (`PRJEB19900`); reference `GCF_000146045.2_R64`.

Accession URLs, published MD5 values, byte counts, reference URLs, expected pair/base counts, and k-mer lists are pinned in `datasets.json`. Downloaded files also receive local SHA256 provenance.

## Native build

The C++ implementation is a benchmark oracle only. Download and build it with:

```bash
bash benchmark/prepare_oracle.sh
```

The preparation fetches `https://github.com/voutcn/megahit.git` at pinned revision
`e2342251cadbe1f4a20b671a9794a6ec09931e4e` into the Git-ignored
`benchmark/tools/megahit-cpp` directory and applies `benchmark/oracle.patch`.
The patch preserves the accepted deterministic contig ordering, serial loop
selection, and LLVM compatibility. The effective diff must exactly match that
patch. No C++ source is tracked in this repository. Re-running validates the
revision and effective patch without replacing existing files; an unowned
nonempty build directory or a different source revision/patch is rejected.
`release/` contains the generated oracle binaries and `.oracle-source.json`
with the source URL, revision, directory, patch SHA256, and effective-diff SHA256.

On Apple Silicon, the oracle uses the optimized `-mcpu=apple-m3` Release build
with LLVM and libomp under `/opt/homebrew/opt` (override with `HOMEBREW_PREFIX`).
Other hosts use `-march=native`. The unchanged `simple_test` target covers
k=255 and bundled gzip/bzip2 inputs. `benchmark/prepare_tools.sh` invokes the
same preparation before building the pinned Rust Docker image. The original
`benchmark/datasets.json` and accepted provenance are preserved.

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
bash benchmark/prepare_oracle.sh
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

Raw datasets, scratch files, and benchmark results are local and ignored by Git (`benchmark/data/`, `benchmark/results/`, `benchmark/scratch/`). Results remain on local disk for future development comparisons, but they are not tracked or committed.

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

## Tool and dataset preparation (extended GAGE-B and Linux tools)

Raw datasets, archives, decompressed references, assembly results, scratch directories, and build caches stay out of Git (`benchmark/data/`, `benchmark/results/`, `benchmark/scratch/`, and `build/` are ignored). The sole third-party source checkout is the pinned C++ oracle in Git-ignored `benchmark/tools/megahit-cpp`, used only for differential tests and benchmarking. Other tools come from distribution packages, the digest-pinned official Rust base image, and the digest-pinned QUAST 5.3.0 image. Container assembly runs never mount a Docker socket.

Prepare tools and inputs from the repository root:

```bash
# 1. Build the pinned Linux Docker image and run a smoke test (writes build/linux/*.json)
bash benchmark/prepare_tools.sh

# 2. Original C++/Rust baseline datasets (unchanged datasets.json and provenance.json)
python3 benchmark/benchmark.py prepare

# 3. Extended GAGE-B fragment libraries and NCBI references
python3 benchmark/prepare_extended.py
```

`benchmark/prepare_tools.sh` builds `megahit-linux:task2-arm64` (for default `PLATFORM=linux/arm64`; override `PLATFORM`/`IMAGE_TAG` for another supported platform) from `benchmark/Dockerfile.linux`. The recipe uses `rust:1.100.1-bookworm@sha256:ee8a3230f0354f37138a93947f3e75893448215e160623e125340aa2da114b1d`, installs only distribution packages (`cmake`, `g++`, `make`, `python3`, `zlib1g-dev`, `libbz2-dev`, `gzip`, `bzip2`, `file`, and `time` for `/usr/bin/time -v`), and installs `megahit` and `megahit_core` together under `/opt/megahit` via `cargo install --locked`. It does not install host packages or push images.

`benchmark/prepare_extended.py` reads `benchmark/extended_datasets.json` and writes `benchmark/data/extended_provenance.json`. For each archive it verifies byte size and published MD5, extracts exactly the selected uncompressed members `Data/original/frag_1.fastq` and `Data/original/frag_2.fastq` (rejecting traversal, duplicates, missing/unrelated members, and mismatched mates), verifies selected-read SHA256 and complete FASTQ pair/base counts, verifies reference size/MD5 from NCBI `md5checksums.txt`, and atomically gunzips the reference. Re-running verifies and reuses valid existing archives (downloading only absent or invalid files) and deterministically rewrites the derived FASTQ pairs, decompressed references, and `extended_provenance.json` (atomically via `.part` files and `os.replace` for FASTQs/references). The original `benchmark/datasets.json` and `benchmark/data/provenance.json` are untouched.

### Extended sources, checksums, and k-list

All metadata above is committed in `benchmark/extended_datasets.json`; sequence payloads are not.

| Dataset | Organism | Archive URL | Archive bytes / MD5 | Pairs / bases | Reference and package URL | Reference MD5 |
|---|---|---|---|---|---|---|
| `staph_aureus` | *Staphylococcus aureus* USA300_TCH1516 | `https://gage.cbcb.umd.edu/data/Staphylococcus_aureus/Data.original.tgz` | 283,189,396 / `4a68891bdb8dbf0fea87aaa5652e415d` | 647,052 / 130,704,504 | `GCF_000017085.1` (`ASM1708v1`): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/085/GCF_000017085.1_ASM1708v1/GCF_000017085.1_ASM1708v1_genomic.fna.gz` (844,083 bytes) | `991e077585099f2f357e6256f242f085` |
| `rhodo_sphaeroides` | *Rhodobacter sphaeroides* 2.4.1 (*Cereibacter sphaeroides*) | `https://gage.cbcb.umd.edu/data/Rhodobacter_sphaeroides/Data.original.tgz` | 313,590,315 / `aef767e45a43ea2375af84b9b0a2382d` | 1,025,434 / 207,137,668 | `GCF_000012905.2` (`ASM1290v2`): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/905/GCF_000012905.2_ASM1290v2/GCF_000012905.2_ASM1290v2_genomic.fna.gz` (1,303,714 bytes) | `56c224ca6c1d094444ef5582233523bc` |

Pinned selected-read SHA256 values:

- `staph_aureus` (`USA300_TCH1516_1.fastq` / `USA300_TCH1516_2.fastq`): forward `5b051e9eb8ee0fbdb5ce267341e4b303518a243d13cc790ac21f01033c3336da`, reverse `bdcfd1ba7b6c44ef766060f78fd4a20fb1d8038e62b2958e39799e3747c028a4`.
- `rhodo_sphaeroides` (`2.4.1_1.fastq` / `2.4.1_2.fastq`): forward `105fcbd8af0365e7b29ce5dbcfcae93ac850b55875fc864c9dcc5af565a2d6a0`, reverse `6973fa1e2604a673b8b32e569e6a9f00c5c79b8f5d7f775a4af4ef0c6445a22d`.

Both extended datasets use manifest k-list `21,29,39,59,79,99,119`.

## Pre-push verification gate

Run from the repository root; neither mode ever runs `git push`:

```bash
# Host-only verification (working tree may have changes; staged artifacts are rejected)
bash benchmark/pre_push.sh

# Clean-tree host + Docker Linux + extended five-way byte-identity acceptance
bash benchmark/pre_push.sh --full

# Standalone staged-artifact policy check
bash benchmark/pre_push.sh --check-artifact-policy
```

### Default scope (`bash benchmark/pre_push.sh`)

- Runs `git diff --check` on both the working tree and staged changes (`git diff --cached --check`), and checks staged paths with a null-safe artifact policy. It rejects staged `benchmark/data/`, `benchmark/results/`, `benchmark/scratch/`, and `benchmark/tools/` files (even with `git add -f`), vendor/external/`third_party` directories, and newly staged sequence/reference payloads or archives (`.fastq`, `.fq`, `.fa`, `.fasta`, `.fna` and their compressed forms, `.tgz`/`.tar*`/`.zip`, etc.). Source, tests, manifests, docs, bundled `test_data/` toy inputs, and modifications to existing tracked files outside those payload directories are allowed.
- Runs `cargo fmt --manifest-path rust/Cargo.toml -- --check` and locked Rust tests (`cargo test --locked`) into an isolated Cargo target directory. The Cargo suite exercises its non-ignored end-to-end tests and never passes `--ignored` or `--include-ignored`: the ignored separate 2× speed test (`real_datasets_match_accepted_cpp_baseline_and_speed_gate`) is not run and is not claimed to pass.
- Runs all Python tests via discovery: `python3 -m unittest discover -s benchmark -t . -p 'test_*.py' -v` (`benchmark/__init__.py` makes the directory discoverable as a package).
- Configures and builds the pinned, patched C++ oracle in `Release` mode (`-O3 -DNDEBUG`) in a fresh directory with host-native CPU flags (`-mcpu=native` with Homebrew LLVM/libomp on Apple Silicon; `-march=native` on Linux and other non-Apple-Silicon hosts) and verifies the native flag in generated target flags. On Apple Silicon only the tested Homebrew LLVM + libomp setup is supported (prefix from `HOMEBREW_PREFIX`, default `/opt/homebrew`): the gate preflights `clang`, `clang++`, `libomp.dylib`, and headers before dataset preparation or host build/test steps and fails early with an actionable `brew install llvm libomp` message if any are missing, never falling back to an OpenMP-less C++ build. It runs the unchanged C++ `simple_test` target (`--parallel 1`, covering `--test`, k=255, and the bundled inputs), plus explicit `gzip -t` and `bzip2 -t` checks of `test_data/r1.il.fa.gz` and `test_data/r2.il.fa.bz2`.
- Builds fresh native optimized Rust release binaries (`RUSTFLAGS="-C target-cpu=native"`, thin LTO, one code-generation unit, `--locked --bins`). It checks binary existence/non-emptiness, verifies `file` architecture/format output (`Mach-O` on macOS, `ELF` on Linux) per native binary (Rust `megahit`/`megahit_core` and the three C++ `megahit_core*` executables), checks their real dynamic linkage (`otool -L` on macOS, `ldd` on Linux, rejecting `not found` or non-object outputs), and executes `megahit_core dumpversion` for both C++ and Rust. The C++ `megahit` entry point is the Python driver script and is checked separately for non-empty existence.

Every pre-push host build, Cargo target, and test log lives in a fresh, Git-ignored per-run directory under `build/pre-push/<timestamp-pid>/`. A `test_data` symlink next to `cpp-release` makes the bundled C++ test inputs visible without touching the repository root. `release/` is the managed oracle build directory: `prepare_oracle.sh` may configure or rebuild it only when its `.oracle-source.json` matches the pinned source and patch, and rejects unowned nonempty directories or mismatched provenance. Historical `benchmark/results/` directories are never configured into or overwritten. Default mode does not require a clean tree.

### Full scope (`bash benchmark/pre_push.sh --full`)

Before expensive work, `--full` requires clean tracked and staged state relative to `HEAD` (`git diff --quiet HEAD --`) and no untracked source/build inputs (using the same exclusions as `linux_check.source_provenance`: ignored data/results/scratch, `build/`, `release/`, Cargo targets, and Python caches). It fails fast if the tree is dirty or has untracked sources. Otherwise it additionally runs:

1. Original dataset preparation/validation (`python3 benchmark/benchmark.py prepare`) and extended GAGE-B preparation/validation (`python3 benchmark/prepare_extended.py`).
2. `bash benchmark/prepare_tools.sh` (pinned Linux image build and smoke run).
3. All default host checks above.
4. `python3 benchmark/linux_check.py --platform linux/arm64` (clean tracked/untracked state re-verified).
5. Clean tracked/staged/untracked-source state re-verified immediately before a fresh unique acceptance run-set: `python3 benchmark/linux_benchmark.py --run-set pre-push-<commit>-<nanoseconds> --platform linux/arm64`. This runs both extended datasets (`staph_aureus` and `rhodo_sphaeroides`) at the documented settings (24 threads, 64 GiB cap, `--mem-flag 2`, `--min-count 2`, `--min-contig-len 200`, manifest k-list) and enforces five-way byte identity of `final.contigs.fa` and `quast/report.tsv` across Linux C++ and the two fresh Linux and two fresh macOS Rust runs, plus the intermediate comparison policy. No speed gate is applied and no 2× goal is claimed.

### Logs and provenance

Each invocation writes all command logs and a machine-readable `summary.json` (commit, mode, step commands/return codes/status, log paths, run-set name, and final `passed`/`failed` status) under `build/pre-push/<timestamp-pid>/`. `build/` is ignored by Git, and nothing is deleted on failure: the gate stops at the first failing step and prints the failing log path. Extended acceptance outputs and reports additionally remain in their own fresh ignored `benchmark/results/<run-set>/` directory, and `linux_check.py` / `prepare_tools.sh` provenance remains under ignored `build/linux/`.

## Linux checks and extended C++/Rust acceptance

### Native Linux build and test checks (`linux_check.py`)

```bash
bash benchmark/prepare_oracle.sh --source-only
python3 benchmark/linux_check.py --platform linux/arm64
# optional: also prepare/validate extended inputs before the Linux checks
python3 benchmark/linux_check.py --platform linux/arm64 --datasets
```

`benchmark/linux_check.py` prepares and validates the pinned oracle before starting Docker, mounts it read-only at `/oracle`, and rejects any change to its provenance after the build. It builds the platform-specific image tag (`megahit-linux:task2-arm64` for `linux/arm64`, `megahit-linux:task2-amd64` for `linux/amd64`), mounts the checkout read-only at `/src` and a fresh isolated `build/linux/...` directory at `/out`, builds C++ Release and Rust release binaries fresh, runs locked Cargo tests, C++ `simple_test` (including k=255 and bundled gzip/bzip2 test inputs), and two fresh bundled Rust runs. It asserts the resolved image platform, `uname`/package machine, and ELF `file` architecture match the requested platform (no Mach-O reuse), and records source diff/untracked-source SHA256 provenance, binary hashes, image digests, and package versions. Only native `linux/arm64` is verified here; `linux/amd64` emulation is an untested option.

`--datasets` only downloads/validates the extended datasets as preparation for separate extended acceptance; it does not run the extended assemblies. That acceptance is `benchmark/linux_benchmark.py`.

### Extended acceptance (`linux_benchmark.py`)

Commit the source/tests/scripts first so the tracked tree is clean, then run from the repository root:

```bash
bash benchmark/prepare_oracle.sh --source-only
python3 benchmark/linux_benchmark.py --run-set NAME
# or explicitly:
python3 benchmark/linux_benchmark.py --run-set NAME --platform linux/arm64
```

Each run-set name must be new (`benchmark/results/NAME` is created fresh; any existing nonempty run, `megahit_out`, scratch, or `quast` directory is rejected). For each extended dataset the orchestration runs sequentially, with identical settings:

1. One Linux C++ oracle (`/out/linux-build/cpp-release/megahit`, built fresh with GCC `-O3 -DNDEBUG`).
2. Two fresh Linux native Rust runs (`linux-rust-1`, `linux-rust-2`), built fresh in an isolated Cargo target dir with `--release --bins --locked`, `RUSTFLAGS=-C target-cpu=native`, thin LTO, and one code-generation unit.
3. Two fresh macOS native Rust runs (`macos-rust-1`, `macos-rust-2`), freshly compiled for the current committed source with the same release profile/flags into an isolated target directory under the run root.

All five runs use 24 threads (`-t 24`), 64 GiB memory cap (`-m 68719476736`), `--mem-flag 2`, `--min-count 2`, `--min-contig-len 200`, and the dataset's manifest k-list, with fixed `LC_ALL=C`, `TZ=UTC`, `PYTHONHASHSEED=0`, `MEGAHIT_NUM_MERCY_FACTOR=1.0`, and `OMP_DYNAMIC=FALSE` (plus `OMP_NUM_THREADS=24`).

QUAST 5.3.0 (`quay.io/biocontainers/quast@sha256:a8d5771c90e4fb6daf32885c56ccece7523344c4e7cd02aa1601a75dff885c22`) runs on the host through the existing `run_quast` helper pointed at `benchmark/data/extended_provenance.json` — no Docker socket is mounted into any Linux container. Blocking gates per dataset:

- `final.contigs.fa` and `quast/report.tsv` exist and are non-empty (final FASTA has contigs) and are byte-for-byte identical across all five runs (Linux C++, both Linux Rust runs, and both macOS Rust runs), not merely sequence-normalized.
- Intermediates follow the established policy: within Linux (C++ vs Linux Rust 1, C++ vs Linux Rust 2, Linux Rust 1 vs Linux Rust 2) and within macOS (macOS Rust 1 vs macOS Rust 2), stable files match bytewise and `.local.fa` / `.bubble_seq.fa` match as complete decoded record multisets (duplicates preserved). Any mismatch aborts acceptance for investigation at its originating stage; outputs are never normalized or replaced to hide a difference.
- This is a correctness acceptance gate only: wall time and peak RSS are recorded, but **no speed gate** is applied and it does not establish the separate, still-unmet 2× performance goal.

Timing and provenance recorded in ignored outputs: Linux elapsed/user/system time and peak RSS from `/usr/bin/time -v`, macOS wall/user/sys and peak RSS from `/usr/bin/time -l`, plus monotonic elapsed time, full commands, environment, source commit and clean-tree/diff/untracked-source hashes, image tag/ID/platform/digests and pinned base digest, binary SHA256 and ELF/Mach-O `file` and `ldd` reports, package/tool versions, all final/QUAST SHA256 hashes, raw FASTA statistics, and QUAST quality metrics. Native Rust reads gzip/bzip2 by streaming `gzip -dc`/`bzip2 -dc` pipes, whereas the C++ driver uses named pipes (FIFOs); the prepared extended fragment FASTQs are uncompressed and read directly by both.

Generated reports and outputs (local, Git-ignored, produced after running the command above):

- `benchmark/results/NAME/REPORT.md` — human-readable acceptance report
- `benchmark/results/NAME/summary.json` and `verification.json` — machine-readable metrics and gates
- `benchmark/results/NAME/linux-build-provenance.json` and `macos-rust-build-provenance.json` — build, binary, and image provenance
- `benchmark/results/NAME/<dataset>/<label>/` — per-run `command.json`, `time.txt`, `driver.log`, `metrics.json`, `final.contigs.fa`, `megahit_out/`, and `quast/report.tsv`

Links to the generated report locations from the recorded verification run (run-set `extended-linux-acceptance-2`, produced on clean source commit `f6a6bab24d344cf3a645fbb684a6f599eb822cee`; measured acceptance hashes and provenance are recorded in the Git commit messages and task report):

- [Extended acceptance report](results/extended-linux-acceptance-2/REPORT.md)
- [Summary JSON](results/extended-linux-acceptance-2/summary.json) and [verification JSON](results/extended-linux-acceptance-2/verification.json)
- [Linux build provenance](results/extended-linux-acceptance-2/linux-build-provenance.json) and [macOS Rust build provenance](results/extended-linux-acceptance-2/macos-rust-build-provenance.json)

## Linux performance investigation

A subsequent diagnostic run on the local ARM64 Linux environment compared C++
with native and generic ARM64 Rust builds. The small native-versus-generic
Rust difference does not support Apple-specific CPU targeting as the primary
explanation for Linux slowdown.

| Staphylococcus measurement | C++ | Native Rust | Generic ARM64 Rust | Edge-I/O diagnostic variant |
|---|---:|---:|---:|---:|
| Wall time (s) | 17.89 | 30.27 | 30.05 | 30.00 |
| User CPU time (s) | 190.42 | 98.38 | 97.90 | 97.16 |
| System CPU time (s) | 1.07 | 53.23 | 52.43 | 52.81 |

Profiling recorded 2,700,247 voluntary context switches for Rust versus 52,542
for C++, 1,134,342 `sched_yield` calls versus 47, and 643,093 futex calls versus
65,054. The dominant observed Linux cost is scheduling and synchronization.
The best 24-thread diagnostic Rust/C++ wall ratio is `1.6769144773616544`,
which does not satisfy the required 0.50 ratio. The 2× goal remains **unmet**.

The scoped worker pool took 59.36s, while Rayon idle spinning took 29.36s at 24
threads but regressed at lower thread counts. Atomic output credits took 72.55s
with 1,406.61s of user CPU time. None of these experiments is included in this
documentation commit.

The edge-I/O variant produced `final.contigs.fa` byte-identical to the C++
oracle (SHA256 `8dbfc39533d96aaf2eef0dbd84338ff6e2971beb8acb0719a3c38619ec7f944b`).
The repeat and oracle comparisons each checked 68 intermediates; output identity
passed under the established stable-byte and decoded-record-multiset policy.
This small change does not establish the 2× target.

`source.patch` records the full candidate working-tree diff at review time, not
an isolated I/O patch. Its SHA256 is recorded in `summary.json`; it should not be
interpreted as the current working-tree diff or as a patch containing only I/O
changes. No candidate production, test, or benchmark-harness code changes,
including the edge-I/O change, are included in this documentation commit.

These are single diagnostic measurements, not a stable median. The local,
Git-ignored evidence files are:

- `benchmark/results/linux-optimization-review-1/summary.json` — measurements,
  target status, test counts, and source-diff SHA256.
- `benchmark/results/linux-optimization-review-1/source.patch` — the complete
  candidate working-tree diff recorded at review time.
- `benchmark/results/linux-perf-candidate-1/report-flat.txt` — symbol-level CPU
  profile used to identify scheduler and graph hotspots.

No generated dataset or result payload is included in Git.
