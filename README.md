# MEGAHIT Rust

MEGAHIT Rust is a native Rust implementation of the MEGAHIT de Bruijn graph
assembler for metagenomic and single-genome short-read assembly. It provides
two native executables, `megahit` and `megahit_core`, without a Python or C++
runtime dependency.

See [RUST.md](RUST.md) for the implementation architecture, packed data formats,
parallelism, memory behavior, checkpointing, and validation design.

## Requirements

- Rust toolchain 1.100 or newer; this branch is tested with Rust/Cargo 1.100.1.
- A C linker (`cc`), such as Xcode Command Line Tools on macOS or GCC on Linux.
- The `gzip` and `bzip2` executables on `PATH` for compressed input.
- Docker only for container builds and Linux/QUAST validation.

## Installation

Clone this branch and install both binaries with the locked dependency graph:

```sh
git clone --branch megahit-rust --single-branch https://github.com/voutcn/megahit.git
cd megahit
cargo install --path rust --locked
```

The default installation places both executables in `~/.cargo/bin`. To select a
different prefix:

```sh
cargo install --path rust --root /opt/megahit --locked
```

`megahit` locates `megahit_core` next to its own executable. Deploy both sibling
binaries in the same directory and keep that directory on `PATH`.

Verify the installation:

```sh
megahit_core dumpversion
megahit --test -t 2 -o /tmp/megahit-rust-test
```

### Optimized and portable builds

Release builds use `opt-level = 3`, thin LTO, and one code-generation unit.
Build for the local CPU with:

```sh
RUSTFLAGS="-C target-cpu=native" cargo build \
  --manifest-path rust/Cargo.toml --release --bins --locked
```

The binaries are written to `rust/target/release/`. For a portable build for
the same operating system and architecture, omit host-specific CPU targeting:

```sh
cargo build --manifest-path rust/Cargo.toml --release --bins --locked
```

The same rule applies to installation: prefix `cargo install` with
`RUSTFLAGS="-C target-cpu=native"` for a locally optimized binary. Native CPU
instructions can make that binary unsuitable for older processors.

## Usage

```sh
# paired-end reads
megahit -1 pe_1.fq.gz -2 pe_2.fq.gz -o out

# interleaved paired-end reads
megahit --12 interleaved.fq.gz -o out

# single-end and mixed libraries
megahit -r se_1.fq.gz,se_2.fq.bz2 -o out
megahit -1 a1.fq,b1.fq -2 a2.fq,b2.fq -r se1.fq -o out

# explicit k-list, memory allowance, memory mode, and threads
megahit -1 pe_1.fq.gz -2 pe_2.fq.gz -o out \
  --k-list 21,29,39,59,79,99,119 \
  -m 68719476736 --mem-flag 2 --min-count 2 --min-contig-len 200 -t 24

# resume an interrupted run
megahit --continue -o out
```

The final assembly is `out/final.contigs.fa`. Run `megahit -h` for all options.
Frequently used options include:

- `--k-list`: comma-separated odd k values in 15–255 with adjacent differences
  at most 28. The default is `21,29,39,59,79,99,119,141`; `--k-min`, `--k-max`,
  and `--k-step` provide an alternative.
- `-m`/`--memory`: absolute bytes, or a fraction below 1 of available memory;
  the default is `0.9`. `--mem-flag` selects the graph builder memory mode.
- `-t`/`--num-cpu-threads`: worker threads, defaulting to logical CPUs.
- `--min-count`: minimum k-mer multiplicity, default 2.
- `--min-contig-len`: minimum emitted contig length, default 200.
- `--presets meta-large` and `--presets meta-sensitive`: metagenome presets.
- `--kmin-1pass`: one-pass construction of the first graph.
- `--tmp-dir DIR`: scratch parent; `--keep-tmp-files` retains intermediates.
- `--continue`: load saved options and resume completed checkpoints.
- `-f`: permit an existing output directory.

Continuation reads `out/options.json` and `out/checkpoints.txt`. It falls back
to a normal run only when `out/options.json` is missing. If
`out/options.json` exists but `out/checkpoints.txt` does not, saved options are
loaded and the checkpoint log starts empty.

Plain, gzip, and bzip2 FASTA/FASTQ files are supported. Compressed input is
recognized by its signature and streamed through `gzip -dc` or `bzip2 -dc`;
there is no decompressed temporary copy or named-pipe requirement.

## Docker

The supplied recipe installs both binaries under `/opt/megahit/bin` from a
pinned official Rust image:

```sh
docker build --platform linux/arm64 -f benchmark/Dockerfile.linux \
  -t megahit-linux:local .

docker run --rm --platform linux/arm64 megahit-linux:local \
  megahit --test -t 2 -o /tmp/megahit-smoke

# Reads and outputs are in the mounted working directory.
docker run --rm -v "$(pwd):/workspace" -w /workspace megahit-linux:local \
  megahit -1 MY_PE_READ_1.fq.gz -2 MY_PE_READ_2.fq.gz -o /workspace/out
```

Native `linux/arm64` and macOS ARM64 have been exercised. Linux AMD64 and other
architectures remain unverified.

## Byte-identical evidence

### Native E. coli and yeast

Source `fea4a3f21020be5834b1f1e3b600827e346fa1b4` was tested against the
accepted native C++ oracle on an Apple M3 Ultra. Three fresh Rust runs per
dataset matched all three accepted C++ `final.contigs.fa` and `quast/report.tsv`
files byte-for-byte. Sixty-eight intermediates were compared per run: stable
files bytewise, and `.local.fa`/`.bubble_seq.fa` as complete decoded record
multisets including duplicates.

| Dataset | Final FASTA SHA256 | QUAST TSV SHA256 |
|---|---|---|
| E. coli `ERR008613` | `3b06868cc3a91e17eeb1007fccef1e3604b3b75fd2db56f8428fe9e422567d74` | `126e354bac2920c3747d89d1fb1c685099204bff0b3a249dc95d8038b664e28b` |
| Yeast `ERR1938683` | `c01989b8431daba80ce92e17b3f27032c7079039bfa2fa6fbbcdcc9fdd2f1a33` | `3a5845c318bfc1be2afd35bd4b731406a3b03676eb9a74f715b982052a7b2848` |

The local, Git-ignored report is
`benchmark/results/docs-native-fea4a3f/REPORT.md`.

### Extended Linux/macOS acceptance

For each additional GAGE-B dataset, the Linux C++ oracle, two fresh Linux Rust
runs, and two fresh macOS Rust runs produced identical final FASTA and QUAST
TSV bytes. Four comparisons per dataset each covered 68 intermediates under the
same stable-byte/record-multiset policy. These results were produced on source
`fea4a3f21020be5834b1f1e3b600827e346fa1b4` with 24 threads, a 64 GiB memory
cap, `--mem-flag 2`, `--min-count 2`, `--min-contig-len 200`, and k-list
`21,29,39,59,79,99,119`.

| Dataset | Final FASTA SHA256 | QUAST TSV SHA256 |
|---|---|---|
| *Staphylococcus aureus* USA300_TCH1516 | `8dbfc39533d96aaf2eef0dbd84338ff6e2971beb8acb0719a3c38619ec7f944b` | `6f518c9911a63b018ad378410f57af27133435d54a7cae14fc48e9b32d086291` |
| *Rhodobacter sphaeroides* 2.4.1 | `f501aebf07842567723672980684914871f5267cbd9fa03b240156b41cd08826` | `a2a76cb7ac77798454abf71727c6c561a1562ca5b23117ce4fead4cd473ae361` |

The local, Git-ignored report is
`benchmark/results/pre-push-fea4a3f21020-1798609023220053000/REPORT.md`.

## Performance benchmark

The native comparison uses an Apple M3 Ultra with 32 physical cores and 512 GiB
RAM, Rust/Cargo 1.100.1, `RUSTFLAGS="-C target-cpu=native"`, thin LTO, and one
code-generation unit. The C++ oracle uses `-O3 -DNDEBUG -mcpu=apple-m3`. All
runs use 64 GiB with `--mem-flag 2`, fixed inputs and environment, and sequential
execution. Wall time and Peak RSS are measured with `/usr/bin/time -l`; each
distribution contains three fresh runs. `Rust/C++` is the ratio of median wall
times, so lower values are faster.

| Dataset | Threads | Rust wall median (range), s | C++ wall median (range), s | Rust/C++ | Rust Peak RSS median (GiB) | C++ Peak RSS median (GiB) |
|---|---:|---|---|---:|---:|---:|
| E. coli `ERR008613` | 24 | 131.74 (131.65–133.17) | 158.16 (156.01–159.56) | 0.832954 | 9.42 | 9.23 |
| Yeast `ERR1938683` | 32 | 64.75 (64.10–65.05) | 82.08 (80.62–82.19) | 0.788865 | 3.86 | 3.58 |

### Linux performance diagnosis

Apple-specific instruction selection is not the main cause of the observed
Linux slowdown. A generic ARM64 build took 30.05s versus 30.27s for the native
`target-cpu=native` build, a difference below 1%. The larger difference was in
scheduling and synchronization overhead, not CPU feature selection.

| Staphylococcus measurement | Linux C++ | Native Rust | Generic ARM64 Rust |
|---|---:|---:|---:|
| Wall time (s) | 17.89 | 30.27 | 30.05 |
| User CPU time (s) | 190.42 | 98.38 | 97.90 |
| System CPU time (s) | 1.07 | 53.23 | 52.43 |

Profiling recorded 2,700,247 voluntary context switches for Rust versus 52,542
for C++, and 1,134,342 `sched_yield` calls versus 47 for C++. Futex calls were
643,093 versus 65,054. These are individual diagnostic measurements, not a
stable performance median or evidence of a 2× improvement. The requested 2×
performance target remains **unmet**.

Local diagnostic commands, rejected experiments, and source provenance are in
`benchmark/results/linux-optimization-review-1/summary.json` (Git-ignored).
The reported values describe the measured inputs and settings, not a guarantee
for other workloads.

## Development and reproduction

Prepare the downloaded C++ differential-test oracle, then run the Rust and
Python suites:

```sh
bash benchmark/prepare_oracle.sh
cargo fmt --manifest-path rust/Cargo.toml -- --check
cargo test --manifest-path rust/Cargo.toml --locked
python3 -m unittest discover -s benchmark -t . -p 'test_*.py' -v
```

Prepare the public benchmark inputs, downloaded C++ oracle, and native Rust benchmark:

```sh
bash benchmark/prepare_oracle.sh
python3 benchmark/benchmark.py prepare
python3 benchmark/rust_benchmark.py build
python3 benchmark/rust_benchmark.py execute --run-set NAME
python3 benchmark/rust_benchmark.py verify --run-set NAME
```

The C++ oracle is downloaded from `voutcn/megahit` at pinned revision
`e2342251cadbe1f4a20b671a9794a6ec09931e4e` into the Git-ignored
`benchmark/tools/megahit-cpp` directory and checked against
`benchmark/oracle.patch`. C++ source is not tracked in this repository.
`benchmark/prepare_tools.sh` invokes the same preparation.

The native comparison also requires the downloaded C++ development oracle and
accepted baseline described in [benchmark/README.md](benchmark/README.md);
neither is needed for a normal Rust assembly.

Prepare Linux tools and the additional datasets:

```sh
bash benchmark/prepare_tools.sh
python3 benchmark/prepare_extended.py
python3 benchmark/linux_check.py --platform linux/arm64
python3 benchmark/linux_benchmark.py --run-set NAME --platform linux/arm64
```

Use the repository-wide gate before pushing changes:

```sh
# Host checks with isolated build artifacts
bash benchmark/pre_push.sh

# Also validate datasets, Docker Linux, and extended five-way byte identity
bash benchmark/pre_push.sh --full
```

The full gate requires a clean committed tree. Datasets, scratch directories,
results, and third-party benchmarking source stay out of Git. Commands, logs,
hashes, source provenance, and timing records remain in ignored
`build/pre-push/<timestamp-pid>/` and `benchmark/results/NAME/` directories.

## Algorithm references

- Li, D., Liu, C-M., Luo, R., Sadakane, K., and Lam, T-W. (2015).
  *MEGAHIT: An ultra-fast single-node solution for large and complex
  metagenomics assembly via succinct de Bruijn graph*. Bioinformatics.
  DOI: 10.1093/bioinformatics/btv033.
- Li, D., Luo, R., Liu, C.M., Leung, C.M., Ting, H.F., Sadakane, K., and Lam,
  T.W. (2016). *MEGAHIT v1.0: A Fast and Scalable Metagenome Assembler driven by
  Advanced Methodologies and Community Practices*. Methods.

## License

GPLv3 or later; see [LICENSE](LICENSE).
