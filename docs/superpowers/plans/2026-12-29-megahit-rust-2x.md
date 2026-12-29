# Native Rust MEGAHIT 2× Optimization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Reduce native Rust MEGAHIT's median wall-time ratio to at most 0.50 against the optimized C++ baseline on both fixed datasets while preserving exact accepted outputs.

**Architecture:** Retain the reviewed native algorithms and deterministic decisions. Add measured constant-time lookup layers over the existing packed SdBG representation, then remove repeated local sequence decoding and evaluate full LTO. Preserve packed fallbacks for representation limits and require independent stage and full-pipeline evidence for every retained change.

**Tech Stack:** Rust 1.100.1, Cargo, Rayon 1.11, locked serde_json, native macOS ARM64 profiling and `/usr/bin/time -l`, existing C++ oracle and Python/Docker benchmark harness.

**Spec:** `docs/superpowers/specs/2026-12-29-megahit-rust-2x-design.md`

## Global Constraints

- E. coli `ERR008613`: three fresh runs, median wall <=79.08 seconds at 24 threads.
- Yeast `ERR1938683`: three fresh runs, median wall <=41.04 seconds at 32 threads.
- Every final FASTA and QUAST TSV must be byte-identical to the accepted C++ output. Stable retained intermediates match bytewise; `.local.fa` and `.bubble_seq.fa` match as complete decoded record multisets.
- Preserve all reviewed k=1..255, checkpoint/resume, malformed-input, deterministic-output, and bounded-memory behavior. New lookup structures need safe fallbacks for representation limits.
- Keep configured memory allowances, and report construction overhead and peak RSS for new lookup storage.
- Accepted production paths remain native Rust without C++ invocation/linkage. Keep minimal locked dependencies and use system gzip/bzip2.
- Do not use precomputed results, benchmark-specific special cases, simplified assembly, or relaxed output checks.
- Commit only with detailed implementation and verification evidence; a single fast diagnostic does not meet the target.

## Review Focus

- Oversized graph/read indexes must select packed/binary-search fallbacks instead of truncating IDs; pin literal representation-boundary tests in Tasks 1 and 3.
- Edge deletion/restoration must not leave stale degree or neighbor status; pin branch, zero/one/multiple-degree, and mutation tests in Task 2.
- Palindromes, short k, k=255, and schedule-dependent output must retain exact semantics; retain existing fixtures and add direct-cache navigation tests in Tasks 1–3.
- Cache construction and queued output allocations must remain bounded; add measured allocation checks in Tasks 1 and 3 and retain the high-k `mem_flag=2` regression.
- Timing must include cache construction and process execution under identical inputs/settings; require fresh three-run ratios <=0.50 and unchanged output checks in Task 4.

---

### Task 1: Constant-time SdBG forward rank/select lookup

**Files:**
- Create: `rust/src/forward_lookup.rs`
- Modify: `rust/src/sdbg.rs`, `rust/src/lib.rs`, `rust/tests/sdbg.rs`

**Interfaces:**
- Consumes: existing `SdbgItem`, `PackedRankSelect<4, 9>`, `Sdbg::supports_u32_edge_index(size)`, and the already-built `backward_cache`.
- Produces: `ForwardLookup::new(items: &[SdbgItem]) -> Option<Self>`, `rank_w(position: usize) -> u32`, `select_last(ranking: i64) -> u64`, and `allocated_bytes() -> usize`. `new` returns `None` when `Sdbg::supports_u32_edge_index(items.len() as u64)` is false.
- `ForwardLookup` owns sorted `u32` positions of `last` edges and an inclusive per-edge rank for that edge's actual `w`. `Sdbg::rank_w` uses the direct value only when the queried `w` equals `get_w(position)`; other queries retain packed rank/select semantics.

- [ ] **Step 1: Add failing differential tests.** Construct literal item arrays with all nine W symbols, zero/one/multiple last edges, and partial-word tails. Assert direct `select_last` equals the existing packed result for negative, interior, count, and out-of-range ranks. Assert per-edge inclusive W ranks for every actual symbol, plus the representation-limit fallback. Add full forward/backward/navigation equality for the existing short-k and k=255 graph fixtures.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --locked --test sdbg forward_lookup`.** Expected: failure because `forward_lookup` is absent.
- [ ] **Step 3: Implement `ForwardLookup` and integrate it into `Sdbg::new`, `rank_w`, and `select_last`.** Build each inclusive W rank from the actual item W, not from a substituted alphabet class. Use direct last-position selection for `forward`; retain the existing backward cache and packed fallback. Include both cache capacities in `rank_select_bytes` and report construction cost in the timing evidence.
- [ ] **Step 4: Run focused and complete tests.** Run `cargo test --manifest-path rust/Cargo.toml --locked`; require all existing and new tests green with no warnings. Measure the retained real k=21 graph assembly against its saved accepted artifact set and current timing, recording wall, user/system CPU, and RSS. Revert if exact records change or there is no measured benefit.
- [ ] **Step 5: Commit the measured lookup layer.** Include the differential evidence, representation limit, real-stage timing/RSS, exact-artifact result, and any rejected alternative in the commit description.

### Task 2: Correctly invalidated raw-neighbor status cache

**Files:**
- Create: `rust/src/neighbor_cache.rs`
- Modify: `rust/src/sdbg.rs`, `rust/src/unitig_graph.rs`, `rust/src/lib.rs`, `rust/tests/sdbg.rs`, `rust/tests/assembly.rs`

**Interfaces:**
- Consumes: Task 1 lookup, `unique_next_edge_status`, `unique_prev_edge_status`, and `Sdbg::{set_valid_edge,set_invalid_edge}`.
- Produces: `NeighborCache::{new,next_status,previous_status,allocated_bytes}` and explicit dirty-state handling. Cached status preserves `(-1,None)` invalid, `(0,None)` no neighbor, `(1,Some(edge))` unique, and `(2,None)` multiple. `Sdbg` falls back to the current packed implementation for a dirty edge.

- [ ] **Step 1: Add failing mutation tests.** Cover valid/invalid edges, zero/one/multiple incoming and outgoing neighbors, a degree-two-to-one transition after deletion, restoration after `set_valid_edge`, palindromes, cycles, and reverse-complement adjacency. Require every cached result to equal the original packed implementation at every mutation step. Add a graph fixture where consuming one path must not make a different branch appear unique.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --locked --test sdbg neighbor_cache`.** Expected: failure because the cache is absent.
- [ ] **Step 3: Implement raw-status lookup and invalidation.** Build status from full-graph adjacency, including degree counts rather than confusing them with simple-path links. On validity mutation, mark the edge and every directly affected incoming/outgoing edge dirty before applying the mutation. Evaluate those edges against live packed adjacency on their next query. Preserve all graph IDs and deterministic decisions.
- [ ] **Step 4: Run focused and complete suites plus the real stage comparison.** Require all Rust tests green, unchanged k=1/k=255 assembly records, and exact real k=21 artifacts. Measure both cache construction and total stage time/RSS. Retain only if the measured benefit justifies the storage; otherwise revert and document the evidence before using Task 3's profiling.
- [ ] **Step 5: Commit the retained neighbor cache.** Document mutation semantics, memory accounting, exact records, and timing. Do not claim the 2× target at this milestone.

### Task 3: Bounded offset lookup and packed local assembly access

**Files:**
- Modify: `rust/src/read_lib.rs`, `rust/src/sequence.rs`, `rust/src/localasm.rs`, `rust/src/idba.rs`, `rust/tests/read_lib.rs`, `rust/tests/localasm.rs`, `rust/tests/primitives.rs`, `rust/tests/sorting.rs`

**Interfaces:**
- Consumes: `SequencePackage::{build_index,get_seq_id,sequence_metadata,packed_base_at}` and existing `launch_idba_encoded` oracle behavior.
- Produces: `SequencePackage::ensure_offset_index(available_bytes: usize) -> bool`, which builds an optional bounded `u32` base-offset-to-read index only when IDs fit and the supplied allowance covers it. `get_seq_id` uses that index when present and otherwise retains existing fixed/variable-length lookup.
- Produces: `launch_idba_packed(reads: &SequencePackage, read_ids: &[u64], contig: &SequencePackage, contig_id: usize, contig_range: Range<usize>, kmin: u32, kmax: u32, step: u32)`, using packed reads and the packed contig range without whole-sequence ASCII/numeric-vector conversion. Keep `launch_idba_encoded` as the differential oracle and compatibility wrapper.

- [ ] **Step 1: Add failing direct-index and packed-local tests.** Cover fixed and variable read lengths, unaligned starts, interval boundaries, duplicate read lengths, and fallback when read IDs or the bounded offset table cannot be represented. Compare every `get_seq_id` result with the current implementation. Require all local mapping/IDBA fixtures, clipped mappings, mate rescue, palindromes, duplicate runs, and k=255 to match the existing encoded path exactly.
- [ ] **Step 2: Run `cargo test --manifest-path rust/Cargo.toml --locked --test read_lib --test localasm`.** Expected: failure because the direct offset index and packed IDBA entry point are absent.
- [ ] **Step 3: Implement the bounded offset index and packed local path.** Choose the direct table only when IDs fit `u32` and its planned allocation plus graph data remains within the configured allowance; retain the current lookup otherwise. Include the table in `SequencePackage::allocated_bytes` and differential-engine memory planning. Reuse packed read/contig metadata inside local IDBA rather than converting each selected read and contig to a fresh vector. Preserve deterministic map insertion, traversal, and record order.
- [ ] **Step 4: Run complete tests and isolated real measurements.** Require all Rust tests green. Compare real count artifacts and k=21/k=29 local record multisets against retained accepted artifacts. Measure construction-inclusive wall and peak RSS; reject any representation whose memory cost or wall time is worse.
- [ ] **Step 5: Commit the measured data-access improvements.** Include exact artifacts, fallback coverage, timing/RSS, and rejected approaches in the commit description.

### Task 4: Compiler measurement, strict 2× acceptance, and review

**Files:**
- Modify: `rust/Cargo.toml` only if full LTO is measured beneficial
- Modify: `benchmark/rust_benchmark.py`, `benchmark/test_benchmark.py`, `benchmark/README.md`, `rust/tests/end_to_end.rs`
- Create: `docs/superpowers/plans/2026-12-29-megahit-rust-2x.md` (this plan, committed with the implementation)

**Interfaces:**
- Consumes: all retained prior stages and the accepted C++ baseline.
- Produces: `execute`/`verify --max-wall-ratio RATIO` with a default of 1.00, build provenance recording the requested threshold, and verification requiring the same threshold. The 2× run uses exactly 0.50.

- [ ] **Step 1: Add failing threshold/provenance tests.** Require the default gate to remain 1.00, an explicit 0.50 gate to reject ratios above it, and mismatched execution/verification thresholds to fail. Record both datasets' timing reports even when one fails.
- [ ] **Step 2: Run `python3 -m unittest benchmark.test_benchmark benchmark.test_build benchmark.test_determinism -v`.** Expected: failure because the strict threshold and provenance checks are absent.
- [ ] **Step 3: Implement the explicit gate and measure full LTO.** Compare full LTO against the existing thin-LTO binary under identical fresh real-data conditions. Keep it only if measured faster with identical outputs. No dependency additions.
- [ ] **Step 4: Run every correctness gate.** Run `cargo test --manifest-path rust/Cargo.toml --locked`, all Python tests including determinism, `cmake --build release --target simple_test --parallel 1`, `cargo fmt --manifest-path rust/Cargo.toml --check`, `git diff --check`, optimized release build, and `otool -L` on both binaries. Require no warnings, unchanged k=255 behavior, and libSystem-only linkage.
- [ ] **Step 5: Run fresh acceptance.** Execute `python3 benchmark/rust_benchmark.py execute --run-set two-x-native-1 --max-wall-ratio 0.50` and then `python3 benchmark/rust_benchmark.py verify --run-set two-x-native-1 --max-wall-ratio 0.50`. Require all six FASTA/QUAST comparisons, every retained intermediate, and both median ratios <=0.50. Run the real-data Cargo acceptance test with the same threshold and a fresh suffix if the initial name is already present.
- [ ] **Step 6: Review and commit.** Obtain an independent scoped review of the complete 2× change set, including cache fallbacks/invalidation, memory accounting, deterministic behavior, and strict-threshold evidence. Fix Critical/Important findings before acceptance. Commit detailed implementation, measured stage and distribution evidence, output hashes, memory behavior, build flags, and reproduction commands. If either median ratio exceeds 0.50, report BLOCKED with the exact remaining gap and do not claim completion.
