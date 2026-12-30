MEGAHIT
=======

[![BioConda Install](https://img.shields.io/conda/dn/bioconda/megahit.svg?style=flat-square&label=BioConda%20install)](https://anaconda.org/bioconda/megahit)
[![Downloads](https://img.shields.io/github/downloads/voutcn/megahit/total?style=flat-square)](https://github.com/voutcn/megahit/releases)
[![Build Status](https://img.shields.io/travis/voutcn/megahit?style=flat-square)](https://travis-ci.org/voutcn/megahit)
[![codecov](https://img.shields.io/codecov/c/github/voutcn/megahit?style=flat-square)](https://codecov.io/gh/voutcn/megahit)

MEGAHIT is an ultra-fast and memory-efficient NGS assembler. It is optimized for metagenomes, but also works well on generic single genome assembly (small or mammalian size) and single-cell assembly.

Installation
---------------

### Conda
```sh
conda install -c bioconda megahit
```

### Guix
```sh
guix install megahit
```

### Pre-built binaries for x86_64 Linux

```sh
wget https://github.com/voutcn/megahit/releases/download/v1.2.9/MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
tar zvxf MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
cd MEGAHIT-1.2.9-Linux-x86_64-static/bin/
./megahit --test  # run on a toy dataset
./megahit -1 MY_PE_READ_1.fq.gz -2 MY_PE_READ_2.fq.gz -o MY_OUTPUT_DIR
```

### Pre-built docker image
``` sh
# in the directory with the input reads
docker run -v $(pwd):/workspace -w /workspace --user $(id -u):$(id -g) vout/megahit \
  -1 MY_PE_READ_1.fq.gz -2 MY_PE_READ_2.fq.gz -o MY_OUTPUT_DIR
```

### Building from source

#### Prerequisites

-   For building: zlib, cmake &gt;= 2.8, g++ &gt;= 4.8.4
-   For running: gzip and bzip2

```sh
git clone https://github.com/voutcn/megahit.git
cd megahit
git submodule update --init
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release  # add -DCMAKE_INSTALL_PREFIX=MY_PREFIX if needed
make -j4
make simple_test  # will test MEGAHIT with a toy dataset
# make install if needed
```

Native Rust implementation
--------------------------

This branch also provides a native Rust implementation in `rust/`, consisting of
two sibling binaries built from one Cargo crate: the `megahit` driver and the
`megahit_core` core. The original C++ driver and CMake build above are unchanged
and remain available. The instructions below are specific to native Rust.

### Prerequisites for native Rust

-   Rust toolchain 1.100 or newer (the project and Linux image use Rust/Cargo
    1.100.1; `rustup toolchain install 1.100.1` installs it with rustup).
-   A C linker (`cc`, e.g. Xcode Command Line Tools on macOS or `gcc` on Linux).
-   For compressed input, the `gzip` and `bzip2` command-line programs on `PATH`.

### Locked Cargo installation

Install the locked dependency graph so both binaries are placed together in the
same `bin` directory:

```sh
# installs megahit and megahit_core together into ~/.cargo/bin
cargo install --path rust --locked

# or install into a custom prefix (binaries in PREFIX/bin):
cargo install --path rust --root /opt/megahit --locked
```

`--locked` requires Cargo to build with the exact versions in `rust/Cargo.lock`.
`megahit` locates `megahit_core` next to its own executable, so the two binaries
must always be deployed together in the same directory; do not copy `megahit`
alone to another directory. Check an installation with:

```sh
megahit_core dumpversion
megahit --test -t 2 -o /tmp/megahit-rust-test
```

### Building from source: native vs portable

Release settings in `rust/Cargo.toml` already enable `opt-level = 3`, thin LTO,
and one code-generation unit. `--locked` is used for reproducible builds.

For a **native** build tuned to the build machine's CPU:

```sh
RUSTFLAGS="-C target-cpu=native" cargo build \
  --manifest-path rust/Cargo.toml --release --bins --locked
# binaries: rust/target/release/megahit and rust/target/release/megahit_core
```

For a **portable** build without host-specific CPU instruction tuning (suitable
for copying to other machines with the same OS and CPU architecture), omit
`-C target-cpu=native`:

```sh
cargo build --manifest-path rust/Cargo.toml --release --bins --locked
```

For a native Cargo install add `RUSTFLAGS="-C target-cpu=native"` before
`cargo install --path rust --locked`; omit it for a portable install. A binary
built with `-C target-cpu=native` may use instructions not present on older CPUs.

### Basic and advanced usage for native Rust

```sh
# paired-end library (plain, .gz, and .bz2 inputs supported)
megahit -1 pe_1.fq.gz -2 pe_2.fq.gz -o out

# interleaved paired-end library
megahit --12 interleaved.fq.gz -o out

# single-end reads and multiple/mixed libraries
megahit -r se_1.fq.gz,se_2.fq.bz2 -o out
megahit -1 a1.fq,b1.fq -2 a2.fq,b2.fq -r se1.fq -o out

# k-list, memory budget, memory mode, and CPU threads
megahit -1 pe_1.fq.gz -2 pe_2.fq.gz -o out \
  --k-list 21,29,39,59,79,99,119 \
  -m 68719476736 --mem-flag 2 --min-count 2 --min-contig-len 200 -t 24

# resume an interrupted run from the last available checkpoint
megahit --continue -o out
```

Final contigs are written to `final.contigs.fa` inside the output directory (`-o`).
Options relevant to native Rust:

-   `--k-list`: comma-separated k-mer sizes (default `21,29,39,59,79,99,119,141`);
    alternatively `--k-min`, `--k-max`, and `--k-step` can define the iteration.
-   `-m`/`--memory`: memory budget in bytes, or a fraction below 1 of available
    memory (default `0.9`). `--mem-flag` selects the SdBG builder memory mode.
-   `-t`/`--num-cpu-threads`: number of CPU threads (defaults to logical CPUs).
-   `--min-count` (minimum k-mer multiplicity filter, default 2) and
    `--min-contig-len` (minimum output contig length, default 200).
-   `--presets meta-large` or `--presets meta-sensitive` for complex metagenomes.
-   `--continue -o out`: resumes from `out` using saved `out/options.json` and
    checkpoint log `out/checkpoints.txt`. It falls back to a normal run only
    when `out/options.json` is missing. If `out/options.json` exists but
    `out/checkpoints.txt` does not, the saved options are loaded and the
    checkpoint log starts empty; use a fresh `-o` for a clean re-run.
-   `--test`: assembles the bundled toy dataset; `--tmp-dir DIR` sets a scratch
    directory; `-f` allows an existing output directory.

#### Compressed input handling vs the C++ driver

Native Rust streams gzip/bzip2 input directly: it sniffs the leading bytes to
recognize gzip (`1f 8b`) or bzip2 (`BZh`), runs `gzip -dc` or `bzip2 -dc` as a
child process, and reads the decompressor's piped stdout without writing named
pipes or decompressed files to disk. By contrast, the original C++ Python driver
uses named pipes (FIFOs created with `os.mkfifo`) for compressed inputs under
`tmp` or `--tmp-dir`, which requires a filesystem supporting FIFOs. Native Rust
still needs `gzip` and `bzip2` executables installed for compressed input.

### Docker usage with native Rust

`benchmark/Dockerfile.linux` builds a reproducible Linux image from a
digest-pinned official Rust 1.100.1 image, installing distribution build/runtime
packages and running `cargo install --locked` so `/opt/megahit/bin` contains both
`megahit` and `megahit_core`:

```sh
docker build --platform linux/arm64 -f benchmark/Dockerfile.linux \
  -t megahit-linux:local .
# note: pass `megahit ...` as the container command (overrides the default CMD)
docker run --rm --platform linux/arm64 megahit-linux:local \
  megahit --test -t 2 -o /tmp/megahit-smoke

# mount reads/workspace and write output into /workspace
docker run --rm -v "$(pwd):/workspace" -w /workspace megahit-linux:local \
  megahit -1 MY_PE_READ_1.fq.gz -2 MY_PE_READ_2.fq.gz -o /workspace/out
```

Only native `linux/arm64` has been verified by this branch's Linux checks.

### Native Rust tests, tools, and dataset preparation

Run from the repository root:

```sh
cargo test --manifest-path rust/Cargo.toml --locked
python3 -m unittest discover -s benchmark -t . -p 'test_*.py' -v

# Local pre-push verification (never runs git push):
# host checks only, no clean-tree requirement, isolated build/pre-push/ outputs
bash benchmark/pre_push.sh
# full clean-tree host + Docker Linux + extended five-way byte-identity gate
bash benchmark/pre_push.sh --full

# Docker image build + smoke provenance (no host package install)
bash benchmark/prepare_tools.sh
# original and extended benchmark datasets/references (kept out of Git)
python3 benchmark/benchmark.py prepare
python3 benchmark/prepare_extended.py
# native Linux build, locked tests, C++ simple_test, and toy Rust checks
python3 benchmark/linux_check.py --platform linux/arm64
# full extended C++/Linux-Rust/macOS-Rust byte-identity acceptance
python3 benchmark/linux_benchmark.py --run-set NAME
```

`linux_check.py --datasets` only prepares/validates extended inputs; the extended
acceptance itself is run by `benchmark/linux_benchmark.py`. Benchmark datasets,
results, and third-party benchmarking tools are prepared locally, are ignored by
Git, and are never committed.

`benchmark/pre_push.sh` is the repository-wide local pre-push entry point:
- Default runs whitespace checks (`git diff --check` for working and staged
  trees), staged artifact-policy checks, `cargo fmt --check`, locked Cargo tests,
  all Python tests via discovery, unchanged C++ `simple_test` (k=255 and bundled
  gzip/bzip2 inputs) in an isolated native optimized CMake build, native optimized
  Rust `--release --locked` builds, and `file`/`otool`/`ldd`/`dumpversion` binary
  and linkage checks. It does not run the Cargo-ignored performance speed-gate
  test and does not overwrite `release/` or historical `benchmark/results/` run sets.
- `--full` additionally requires a clean tracked/staged tree and no untracked
  source/build inputs before acceptance, prepares/validates original and extended
  datasets, runs `benchmark/prepare_tools.sh`, `benchmark/linux_check.py`, and a
  fresh unique `benchmark/linux_benchmark.py --run-set ...` covering both extended
  datasets with the documented five-way FASTA/QUAST byte identity.

All logs, per-step provenance, and `summary.json` are preserved in the Git-ignored
`build/pre-push/<timestamp-pid>/` directory, including on failure. See
the [benchmark guide](benchmark/README.md) for pinned dataset sources, checksums,
artifact policy, clean-tree rules, log locations, and comparison policy.

Usage
-----

### Basic usage
```sh
megahit -1 pe_1.fq -2 pe_2.fq -o out  # 1 paired-end library
megahit --12 interleaved.fq -o out # one paired & interleaved paired-end library
megahit -1 a1.fq,b1.fq,c1.fq -2 a2.fq,b2.fq,c2.fq -r se1.fq,se2.fq -o out # 3 paired-end libraries + 2 SE libraries
megahit_core contig2fastg 119 out/intermediate_contigs/k119.contig.fa > k119.fastg # get FASTG from the intermediate contigs of k=119
```
The contigs can be found `final.contigs.fa` in the output directory.

### Advanced usage
- `--kmin-1pass`: if sequencing depth is low and too much memory used when build the graph of k_min
- `--presets meta-large`: if the metagenome is complex (i.e., bio-diversity is high, for example soil metagenomes)
- `--cleaning-rounds 1 --disconnect-ratio 0`: get less pruned assembly (usually shorter contigs)
- `--continue -o out`: resume an interrupted job from `out`

To see the full manual, run `megahit` without parameters or with `-h`.

Also, our [wiki](https://github.com/voutcn/megahit/wiki) may be helpful.

### Temporary directory for compressed inputs

MEGAHIT uses named pipes (FIFOs) to read gzip and bzip2 input. By default,
these pipes are created under the output directory's `tmp` subdirectory.
If `os.mkfifo` fails, for example with `OSError: [Errno 22] Invalid argument`,
check whether that filesystem supports named pipes. Use
`--tmp-dir /path/to/writable/local-scratch` with an existing directory on
a filesystem that supports FIFOs. The output directory can stay where it is.

### Examples

There is an example of a real assembly on this [wiki page](https://github.com/voutcn/megahit/wiki/An-example-of-real-assembly) 
and its corresponding [interactive Jupyter notebook](https://biotutorials.org/megahit). Contributed by Noah Lebovic (@lebovic).

Publications
------------

-   Li, D., Liu, C-M., Luo, R., Sadakane, K., and Lam, T-W., (2015) MEGAHIT: An ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph. *Bioinformatics*, doi: 10.1093/bioinformatics/btv033 \[PMID: [25609793](http://www.ncbi.nlm.nih.gov/pubmed/25609793)\].
-   Li, D., Luo, R., Liu, C.M., Leung, C.M., Ting, H.F., Sadakane, K., Yamashita, H. and Lam, T.W., 2016. MEGAHIT v1.0: A Fast and Scalable Metagenome Assembler driven by Advanced Methodologies and Community Practices. Methods.

License
-------

This project is licensed under the GPLv3 License - see the [LICENSE](LICENSE) file for details
