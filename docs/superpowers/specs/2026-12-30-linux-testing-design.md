# Native Rust Linux and Extended-Dataset Testing Design

## Intent and why

Extend the reviewed native Rust MEGAHIT implementation with reproducible Linux execution, two additional public paired-read datasets, documented installation/usage, and a repository-wide pre-push check. Preserve all existing correctness fixes and current optimization work. Do not commit benchmark datasets or third-party benchmarking source code.

## Selected public datasets

Use the original fragment libraries from GAGE-B, with only the selected uncompressed `Data/original/frag_1.fastq` and `Data/original/frag_2.fastq` members extracted from the checksummed archives. The initial preparation attempt guessed `Data.original/frag_1.fastq.gz` and `frag_2.fastq.gz`; that guess was wrong and was corrected after inspecting the actual archive members:

- *Staphylococcus aureus* USA300_TCH1516: `https://gage.cbcb.umd.edu/data/Staphylococcus_aureus/Data.original.tgz`, 283,189,396 bytes, published archive MD5 `4a68891bdb8dbf0fea87aaa5652e415d`. Reference: NCBI `GCF_000017085.1`, assembly `ASM1708v1`, sequence package `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/085/GCF_000017085.1_ASM1708v1/GCF_000017085.1_ASM1708v1_genomic.fna.gz`, 844,083 bytes.
- *Rhodobacter sphaeroides* 2.4.1 (currently named *Cereibacter sphaeroides* by NCBI): `https://gage.cbcb.umd.edu/data/Rhodobacter_sphaeroides/Data.original.tgz`, 313,590,315 bytes, published archive MD5 `aef767e45a43ea2375af84b9b0a2382d`. Reference: NCBI `GCF_000012905.2`, assembly `ASM1290v2`, sequence package `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/905/GCF_000012905.2_ASM1290v2/GCF_000012905.2_ASM1290v2_genomic.fna.gz`, 1,303,714 bytes.

The preparation process records reference MD5/SHA256, selected-read SHA256, exact pair/base counts, and length distributions after validation. Only URL, checksum, size, count, and metadata records are committed; no sequence payloads are committed.

## Goals

- Provide scripts that check/prepare the required host and Docker tools and reproducibly download/validate the original and extended datasets.
- Run the native Rust code in a pinned Linux Docker environment on the local Apple Silicon host, with native `linux/arm64` as the primary platform and optional `linux/amd64` emulation coverage where practical.
- For each new dataset, generate a native C++ oracle in the same Linux environment and require exact final FASTA and QUAST TSV identity between C++ and Rust. Require two fresh Rust runs to produce identical final outputs.
- Retain the established intermediate policy: stable files match bytewise; schedule-dependent `.local.fa` and `.bubble_seq.fa` match as complete decoded record multisets. Preserve raw final FASTA/QUAST byte identity and investigate any platform-dependent difference instead of normalizing it away.
- Add native Rust installation and usage instructions to the root `README.md`, update the benchmark guide, changelog, and relevant design/plan records, and provide one pre-push entry point for host and Linux checks.
- Keep existing historical baselines and their performance evidence intact. This work adds correctness/platform coverage and does not establish the separate, still-unmet 2× performance goal.

## Constraints and artifact policy

- Never commit FASTQ/FASTA inputs, archives, decompressed references, result directories, scratch directories, or build caches. Add/verify ignore rules and reject them in pre-push staging checks.
- Do not clone or vendor third-party benchmarking tools or source repositories. Use the existing project C++ oracle, a digest-pinned official Rust image, Linux distribution packages, and the existing digest-pinned QUAST image. A Docker recipe and image references are configuration, not vendored third-party source.
- Use `rust:1.100.1-bookworm@sha256:ee8a3230f0354f37138a93947f3e75893448215e160623e125340aa2da114b1d`, matching the Rust 1.100.1 toolchain. Record resolved platform/image and package versions in generated provenance.
- Linux builds use an isolated target/output location, fixed locale/time/hash environment, and clean build sequencing. Do not reuse host macOS binaries in Linux.
- Preserve the current uncommitted optimization candidate and all previous run sets. No broad checkout/reset is allowed. Before the new testing/docs work, checkpoint the tracked candidate with a preserved patch and a named stash containing tracked files only; generated datasets/results/caches are never stashed. Build and commit the new work from reviewed commit `2b385832` without including that candidate. Restore the candidate afterward without discarding either body of work. The earlier 0.50 rule remains in force for that candidate.
- The required pre-push commit/tree verification runs against the actual new testing/docs commit in a clean tracked tree before restoring the candidate. Any Linux portability change is included in that commit and tested there; a dirty candidate mounted into Docker is not accepted as proof for an unrelated commit.
- No push or external publication is requested. Pre-push verification must remain local.

## Cross-platform byte-identity gate

For each extended dataset, use identical inputs, k-list, memory cap, and 24 threads. The Linux C++ oracle and both fresh Linux Rust runs must produce byte-identical `final.contigs.fa` and `quast/report.tsv`. Two fresh macOS Rust runs must also produce those exact bytes. The same established intermediate policy applies within each platform: stable files bytewise and schedule-dependent local/bubble FASTA as complete decoded record multisets.

This is a blocking gate, including macOS/Linux final FASTA and QUAST equality. A difference is traced to the originating stage and blocks completion; documenting a mismatch alone is insufficient. If macOS needs a diagnostic C++ oracle to localize a difference, it is a development oracle only. No acceptance based on sequence normalization, platform-specific replacement results, or a relaxed speed/output threshold is allowed.

## Approaches considered

### Reproducible pinned Docker image with explicit artifact mounts

Use one Dockerfile based on the pinned official Rust image, install only the required compiler/test/runtime packages, mount the current source read-only, and put target/results in an isolated writable location. Generate the C++ oracle and execute Rust in that same environment; use the existing host-side pinned QUAST image for evaluation. This is the selected approach because it tests the actual current working tree, isolates Linux artifacts, and does not vendor tools or mix macOS and Linux binaries.

### Native-only host testing

Use the current macOS installation and skip Docker. This does not establish Linux correctness and is insufficient for the request.

### Download or vendor alternative benchmark tool repositories

This adds source-review and maintenance cost and violates the explicit instruction not to commit third-party benchmarking code. Existing C++ and pinned QUAST images already cover the oracle needs, so this approach is rejected.

## Implementation and verification outline

1. Extend the existing safe archive/download validation to select exactly the two fragment FASTQ members among multiple libraries, with path traversal, duplicate, missing-member, malformed-pair, checksum, and resumable-download tests. Add the extended manifest and preparation commands without changing the original manifest or its accepted provenance.
2. Add host/Docker tool preparation and Linux build/test recipes. Verify native Rust and C++ compilation, bundled repeated runs, the unchanged C++ simple_test/k=255, and the current Rust regression suite inside Linux. Record source, binary, image, package, and environment provenance.
3. Prepare both extended datasets, generate C++ oracles in Linux, run two fresh native Rust assemblies per dataset, compare exact final FASTA/QUAST and required intermediates, and evaluate with the pinned QUAST version. Compare macOS/Linux final bytes as an additional platform check, with failures investigated at their originating stage.
4. Update installation, input formats, k-list, memory/thread selection, continuation, testing, Docker, dataset preparation, and output documentation. Document that installed `megahit` and `megahit_core` must be available together and that benchmark data/tools are prepared by scripts rather than committed.
5. Run the complete repository pre-push workflow: formatting, whitespace, locked Cargo tests, Python tests including determinism, C++ simple_test/k255, native optimized builds/linkage, Linux tests, extended-dataset C++/Rust/repeatability checks, and artifact-policy checks. Commit source/docs/scripts with detailed evidence only after all applicable gates pass. Do not commit generated datasets, results, third-party code, or push the branch.

## Builder decisions

- Exact archive-member selection API and metadata schema, implemented with focused tests and reuse of existing helpers.
- Docker mount/target layout that keeps the source tree read-only and generated artifacts isolated.
- How to share host-side QUAST evaluation without requiring Docker-in-Docker access.
- Which Linux emulation checks are practical after native arm64 passes, with any unverified platform explicitly reported.
- Final measured dataset statistics and accepted result locations, retained outside Git.
