# Native Rust Linux and Extended-Dataset Testing Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add two reproducible public datasets, Docker-based Linux validation, complete native Rust installation/usage documentation, and a repository-wide pre-push gate while preserving exact outputs and keeping generated/third-party benchmarking content out of Git.

**Architecture:** A separate extended manifest and preparation script reuse the existing safe download, archive, FASTQ-validation, and QUAST helpers. A digest-pinned official Rust image builds and tests both native implementations with read-only source mounts and isolated outputs. Host-side orchestration compares C++/Rust and repeated Linux/macOS output bytes. The existing uncommitted optimization candidate is checkpointed separately, excluded from the testing commit, and restored after clean-tree verification.

**Tech Stack:** Python standard library, shell, Docker, official `rust:1.100.1-bookworm` image, Cargo/Rust 1.100.1, CMake, GCC/Linux packages, existing native C++ oracle, pinned QUAST 5.3.0 image.

**Spec:** `docs/superpowers/specs/2026-12-30-linux-testing-design.md`

## Global Constraints

- Add GAGE-B *Staphylococcus aureus* USA300_TCH1516 and *Rhodobacter sphaeroides* 2.4.1 fragment libraries, with matching NCBI references `GCF_000017085.1` and `GCF_000012905.2`.
- Commit only metadata/scripts. Never commit FASTQ/FASTA benchmark inputs, archives, decompressed references, results, scratch, caches, or third-party benchmarking source code.
- Use the digest-pinned official image `rust:1.100.1-bookworm@sha256:ee8a3230f0354f37138a93947f3e75893448215e160623e125340aa2da114b1d` and existing pinned QUAST image; do not vendor tool repositories.
- Preserve the original `benchmark/datasets.json` and its accepted provenance. Use a separate extended manifest and provenance file.
- For each extended dataset, the Linux C++ oracle, two fresh Linux Rust runs, and two fresh macOS Rust runs must have byte-identical final FASTA and QUAST TSV. Stable intermediates match bytewise; `.local.fa` and `.bubble_seq.fa` use complete decoded record multisets. Any platform mismatch blocks completion.
- Preserve all reviewed k=1..255, memory, FASTQ, checkpoint, deterministic-output, and native-only behavior. Existing performance targets/evidence are not relaxed or used to claim the unmet 2× goal.
- Preserve the current optimization candidate through a binary patch plus a named tracked-only stash. Exclude it from the testing commit, verify the actual commit with a clean tracked tree, then restore it without losing either body of work.
- No push or publication. Run pre-push checks locally and commit only after all applicable gates pass.

## Review Focus

- Archive selection must reject traversal, duplicate/missing members, unrelated libraries, and mismatched mates; Task 1 adds synthetic multi-library and malformed-input tests.
- Downloaded inputs must match exact sizes/checksums and full pair counts; Task 1 validates MD5/SHA256, reference decompression, and repeat preparation.
- Docker must use the current committed source with Linux outputs isolated from host binaries; Task 2 tests source provenance, clean target paths, native architecture, and package/image versions.
- Final outputs must be byte-identical between C++ and Rust, repeated Linux runs, and repeated macOS/Linux runs; Task 3 exercises both new datasets with raw final FASTA/QUAST and required intermediate comparisons.
- Pre-push must reject generated data and third-party payloads and execute all applicable host/Linux gates; Task 4 adds negative artifact-policy tests and a real clean-tree verification.

---

### Task 1: Extended dataset manifest and preparation

**Files:**
- Modify: `benchmark/benchmark.py`
- Create: `benchmark/extended_datasets.json`, `benchmark/prepare_extended.py`, `benchmark/test_extended.py`
- Modify: `.gitignore`

**Interfaces:**
- Consumes: existing `download_file`, `extract_fastq_pair`, `validate_fastq_pair`, `_gunzip`, `file_record`, `sha256_file`, `write_json`.
- Produces: `extract_fastq_pair(..., member_names=None)`, preserving the existing exactly-two behavior by default and allowing an exact selected pair by archive member path; `python3 benchmark/prepare_extended.py`; `benchmark/data/extended_provenance.json` generated outside Git.

- [ ] **Step 1: Checkpoint the existing candidate without losing work.** Confirm HEAD is `2b385832d2bcb13d949adfa186e592eaec4b47e8`; save `git diff --binary HEAD` to `benchmark/results/pre-linux-candidate.patch`; create a named stash of tracked changes only. Do not stash generated data/results/caches. Verify no tracked candidate modifications remain before implementing this task.

- [ ] **Step 2: Add failing preparation/selection tests.** Use synthetic tar archives containing multiple libraries, `frag_1.fastq.gz` and `frag_2.fastq.gz`, unsafe paths, duplicates, missing members, malformed FASTQ, and mismatched pairs. Require exact selected-member extraction and unchanged default behavior. Test idempotent checksum validation, reference decompression, metadata schema, and the absence of generated sequence payloads in staged files.

- [ ] **Step 3: Run `python3 -m unittest benchmark.test_extended -v`.** Expected: failure because the extended preparation API/script is absent.

- [ ] **Step 4: Implement selection and preparation.** Preserve `_safe_member` and regular-file checks; select exactly the actual uncompressed `Data/original/frag_1.fastq` and `Data/original/frag_2.fastq` archive member paths. The initial `Data.original/*.fastq.gz` guess was wrong and was rejected before correction. Download/check archives, validate complete FASTQ pairs, verify references, and atomically decompress them. Write manifest SHA256, selected-read SHA256, reference SHA256/MD5, pair/base counts, and length distributions to extended provenance. Use the verified archive values below; obtain reference MD5 values from NCBI `md5checksums.txt` and commit only those metadata values.

  - Staphylococcus archive: 283,189,396 bytes; MD5 `4a68891bdb8dbf0fea87aaa5652e415d`.
  - Rhodobacter archive: 313,590,315 bytes; MD5 `aef767e45a43ea2375af84b9b0a2382d`.
  - Staphylococcus reference: `GCF_000017085.1_ASM1708v1_genomic.fna.gz`, 844,083 bytes.
  - Rhodobacter reference: `GCF_000012905.2_ASM1290v2_genomic.fna.gz`, 1,303,714 bytes.
  - Both use `21,29,39,59,79,99,119` as the explicit k-list.

- [ ] **Step 5: Run preparation twice.** `python3 benchmark/prepare_extended.py` must validate both datasets and their references, write provenance, and succeed again without changing validated inputs. Pin measured pair/base counts and read hashes in the manifest/provenance. Run all Python tests, `git diff --check`, and artifact-policy tests. No generated data is staged.

- [ ] **Step 6: Commit dataset preparation.** Include the selected public sources, archive/reference checksums, validation coverage, repeat-preparation result, and explicit no-dataset/no-third-party-code policy. Do not include the checkpointed optimization candidate.

### Task 2: Pinned Linux tools and native test execution

**Files:**
- Create: `benchmark/Dockerfile.linux`, `benchmark/prepare_tools.sh`, `benchmark/linux_check.py`, `benchmark/test_linux.py`
- Modify: `benchmark/test_build.py`, `.dockerignore`

**Interfaces:**
- Consumes: Task 1's prepared data and the pinned Rust/QUAST images.
- Produces: `bash benchmark/prepare_tools.sh`; `python3 benchmark/linux_check.py [--platform linux/arm64|linux/amd64] [--datasets]`; generated Linux build/test provenance outside Git.

- [ ] **Step 1: Add failing Linux tool/image tests.** Assert the Rust version/image digest, platform selection, read-only source mount, separate writable output/target, fixed locale/time/hash environment, required Linux packages, clean release build, and no host Apple-specific C++ flags on Linux. Test C++ simple_test's test-data link and native Rust sibling-binary discovery. Make `test_build.py`'s Apple M3 flag assertion apply only to the intended Apple host, not Linux.

- [ ] **Step 2: Run `python3 -m unittest benchmark.test_linux benchmark.test_build -v`.** Expected: failure because the Docker/preparation interface is absent or platform behavior is unimplemented.

- [ ] **Step 3: Implement the pinned Linux image and scripts.** Use the specified official image, install only compiler/CMake/Python/zlib/bzip2/gzip/runtime tools through distribution packages, and do not clone/vendor third-party source. Mount the checkout read-only and place target/results under an isolated writable `build/linux/` location. Use fixed `LC_ALL=C`, `TZ=UTC`, `PYTHONHASHSEED=0`, native Rust flags, locked dependencies, thin LTO, and one code-generation unit. Record image digest, platform, tool/package versions, source revision, binary hashes, and commands.

- [ ] **Step 4: Execute real Linux checks.** Build Rust and C++ in the container; run locked Cargo tests, two bundled native Rust tests with byte-identical final outputs, unchanged C++ simple_test/k=255, and optimized release binaries. Verify sibling `megahit_core` discovery, system gzip/bzip2 input, and no macOS binary reuse. Run native arm64 first; if amd64 emulation is exercised, report its actual result separately rather than assuming it.

- [ ] **Step 5: Run tests and commit Linux tooling.** Require Python tests, formatting/whitespace checks, and the actual Linux checks green. Commit only scripts/configuration/tests with detailed image/tool and test evidence, not datasets, Docker images, generated artifacts, or the optimization candidate.

### Task 3: Extended C++/Rust acceptance and user documentation

**Files:**
- Modify: `benchmark/benchmark.py`, `README.md`, `benchmark/README.md`, `CHANGELOG.md`
- Create: `benchmark/linux_benchmark.py`
- Modify: `benchmark/test_extended.py`, `benchmark/test_linux.py`
- Create: `docs/superpowers/specs/2026-12-30-linux-testing-design.md`, `docs/superpowers/plans/2026-12-30-linux-testing.md` (these documents)

**Interfaces:**
- Consumes: prepared extended inputs, Linux built C++/Rust binaries, existing `run_quast`, and current native Rust driver/core.
- Produces: `python3 benchmark/linux_benchmark.py --run-set NAME`; two fresh Linux Rust runs per extended dataset, a Linux C++ oracle, two fresh macOS Rust runs, raw final FASTA/QUAST equality across all of them, and generated reports outside Git.

- [ ] **Step 1: Add failing comparison/documentation tests.** Cover Linux `/usr/bin/time -v` parsing, host/container path mapping, fresh output rejection, identical final/QUAST comparisons, intermediate policy, and missing/nonempty-output failures. Check that installation instructions include locked Cargo installation, both binaries together, native and portable builds, paired/interleaved/single-read inputs, k-list/memory/thread options, continuation, Docker usage, and preparation scripts. Documentation must not claim unverified platforms or the 2× goal.

- [ ] **Step 2: Run the focused Python tests.** Expected: failure because extended acceptance or documented behavior is missing.

- [ ] **Step 3: Implement the orchestration.** Reuse the configured 24 threads, 64 GiB memory cap, `--mem-flag 2`, min-count 2, min-contig-len 200, and manifest k-list. Generate the C++ oracle in Linux and two fresh native Rust runs per dataset. Evaluate all with the same pinned QUAST image through host-side execution (no Docker socket mount). Run two fresh macOS Rust assemblies at identical settings. Compare final FASTA and QUAST TSV byte-for-byte across C++/Linux/macOS and required intermediates. Record commands, timings/RSS, source/image provenance, and hashes without adding a speed gate to these correctness datasets.

- [ ] **Step 4: Update the documentation.** Root README gets native Rust prerequisites, locked Cargo installation, sibling-core requirement, native/portable build commands, basic/advanced usage, `--continue`, Docker usage, testing, and preparation links. Update benchmark documentation with tool/dataset preparation, Linux checks, extended acceptance, sources/checksums, exact-output policy, and no-dataset/no-third-party-code rules. Add an Unreleased changelog entry without a 2× claim. Keep historical plans/specs as historical records rather than rewriting their outcomes.

- [ ] **Step 5: Execute both extended datasets.** Require successful preparation, Linux builds, C++/Rust and two-run Linux equality, two-run macOS equality, macOS/Linux equality, exact QUAST reports, and required intermediate comparisons. Record actual final hashes/statistics in generated reports and link their locations from the benchmark guide. If any mismatch occurs, trace and fix its source, then repeat the affected full gates. Do not normalize away differences.

- [ ] **Step 6: Commit acceptance orchestration and documentation.** Include exact new-dataset evidence, actual tested Linux platforms, source/image provenance, and documentation changes. Do not include generated datasets/results or third-party benchmarking source.

### Task 4: Repository-wide pre-push verification and candidate restoration

**Files:**
- Create: `benchmark/pre_push.sh`
- Modify: `benchmark/test_extended.py`, `benchmark/test_linux.py`, `benchmark/README.md`, `README.md`

**Interfaces:**
- Produces: `bash benchmark/pre_push.sh [--full]`, with host checks by default and Docker/extended tests in `--full`. It must not invoke `git push`.

- [ ] **Step 1: Add failing artifact-policy/pre-push tests.** Reject staged paths under `benchmark/data`, `benchmark/results`, `benchmark/scratch`, and benchmarking vendor/external directories; reject FASTQ/reference archives and third-party payloads. Allow source, tests, manifests, docs, and bundled toy data. Verify that `--full` includes the Linux and extended checks and that ordinary checks cover the entire Rust/Python/C++ suite.

- [ ] **Step 2: Implement `pre_push.sh`.** Run `git diff --check` on working and staged trees, Cargo format/locked tests, all Python tests, unchanged C++ simple_test/k255, clean native optimized build/linkage, and the artifact-policy checks. In `--full`, prepare/validate datasets and run Linux plus both extended C++/Rust/repeatability/platform checks. Fail on any error and preserve logs/provenance outside Git.

- [ ] **Step 3: Review the complete testing change set.** Obtain an independent read-only review of dataset integrity, Docker behavior, output comparisons, documentation correctness, artifact policy, and the checkpoint/restore strategy. Fix Critical/Important findings before proceeding; record any deferred minors explicitly.

- [ ] **Step 4: Run the actual clean-tree pre-push gate.** Commit the intended source/docs/scripts, then execute `bash benchmark/pre_push.sh --full` on that committed tree with no staged changes and no tracked working changes. Require every applicable host, Linux, C++/Rust, new-dataset, byte-identity, and artifact-policy check to pass. Commit any necessary fixes with their test evidence and rerun the gate. Do not commit data or third-party code.

- [ ] **Step 5: Restore the optimization candidate.** After the clean committed gate passes, restore the named tracked-only stash without discarding the new work. Resolve any overlap by preserving both the new testing/docs behavior and the candidate's performance behavior. Retain the candidate patch and report that it remains uncommitted under its separate 0.50 goal. Run status/diff checks and focused overlap tests; do not claim that the restored uncommitted candidate was included in the new testing commit. Do not merge, push, or publish.
