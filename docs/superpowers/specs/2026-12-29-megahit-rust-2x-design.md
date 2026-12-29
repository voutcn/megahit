# Native Rust MEGAHIT 2× performance design

## Intent and why

The reviewed native Rust implementation currently passes exact-output acceptance and has median wall ratios of 0.920460 on E. coli and 0.913377 on yeast against the optimized C++ baseline. The next goal is a median ratio of at most 0.50 on each dataset, without changing the accepted assembly results or introducing a C++ dependency.

## Acceptance gates

- E. coli `ERR008613`: median Rust wall time <= 79.08 seconds over three fresh runs at the accepted 24-thread setting.
- Yeast `ERR1938683`: median Rust wall time <= 41.04 seconds over three fresh runs at the accepted 32-thread setting.
- Every fresh `final.contigs.fa` and QUAST TSV is byte-identical to the accepted C++ result. Stable retained intermediates match bytewise; `.local.fa` and `.bubble_seq.fa` match as complete decoded record multisets.
- Keep the reviewed memory-budget regressions, k=1 through k=255 behavior, checkpoint/resume behavior, and malformed-input handling green.
- Keep bounded external-memory execution within configured allowances and record peak RSS. New lookup storage must have a safe fallback for indexes that exceed its representation limits.
- Keep minimal locked dependencies, native optimized compilation, and no invocation or linkage of the C++ core in accepted Rust paths.
- Commit only with detailed implementation and verification evidence. A faster diagnostic alone does not establish the 2× target.

## Current evidence

The accepted implementation has E. coli wall times of 144.68–145.62 seconds and yeast wall times of 74.51–75.02 seconds. E. coli's largest individual stages are k=21 assembly (about 43 seconds), k-mer counting (about 19 seconds), k=21 graph construction (about 10 seconds), and k=21 local assembly (about 11 seconds). Iterative extraction and later local stages also account for substantial time.

A fresh five-second-per-thread k=21 assembly profile on the Apple M3 Ultra is saved at `build/perf-2x/k21-assemble.sample.txt`. Its active stacks are dominated by `Sdbg::unique_next_edge_status`, `Sdbg::unique_prev_edge_status`, and packed rank/select forward/backward operations. The profile also contains substantial scheduler idle time, so lookup work alone cannot be assumed to prove the 2× target.

## Approaches considered

### Profile-first structural optimization of the native implementation

Preserve the assembly algorithms and deterministic decisions while removing repeated lookup and scheduling costs. Begin with direct constant-time lookup caches for SdBG rank/select and neighbor traversal, backed by the existing packed representation for oversized or unsupported indexes. Compare exact outputs, wall time, construction overhead, and memory use before retaining a cache. Then profile and improve local mapping/IDBA, count/graph construction, and iterative extraction as required by the remaining gap.

This is the selected approach because it targets measured costs, retains native Rust behavior, and can be validated independently at stage and full-pipeline levels. Increased lookup memory is acceptable only with bounded representations, measured benefit, and the configured memory limits preserved.

### Compiler and scheduler tuning

Measure full LTO and existing native CPU targeting after structural changes. Revisit thread settings only with fresh identical-output measurements. Full LTO is an optional supplement, not a substitute for the required algorithmic improvements. Previous thread-scaling results make oversubscription an unattractive primary strategy.

### Rejected shortcuts

Precomputed benchmark outputs, benchmark-specific special cases, a simplified assembler, and invoking or linking the C++ core are excluded. They would not provide a general native Rust implementation. Relaxing deterministic or byte-identity checks is also excluded.

## Implementation sequence

1. Establish the current profile and retain exact stage fixtures. Add differential tests for direct lookup behavior before implementation, including empty/partial boundaries, all W symbols, reverse complements, and representation-limit fallbacks.
2. Implement and measure direct SdBG rank/select lookup. Preserve packed fallback semantics and exact graph/assembly artifacts. Retain the change only if real-stage measurements improve the relevant bottleneck without unacceptable construction or RSS cost.
3. If measured evidence supports it, extend caching to raw neighbor status with correct lazy invalidation. Do not assume that cached simple-path links alone represent degree-zero/one/multiple status after mutations.
4. Profile local mapping/IDBA and remaining count/graph/iterative stages. Apply independent, test-covered structural improvements and reject regressions. Avoid repeating previously rejected unsafe lookup and scheduler shortcuts.
5. Evaluate full LTO and current thread settings separately if useful for closing the remaining gap. Keep the accepted 24/32 settings as the primary comparison.
6. Run the full locked Cargo suite, all Python tests including determinism, unchanged C++ simple_test/k=255, formatting/whitespace checks, native optimized build, and linkage inspection.
7. Run a fresh three-run acceptance set with the exact same inputs, environment, and C++ baseline. Require every output/intermediate comparison and both median ratios <=0.50. Run the independent verifier and real-data test entry point as well.
8. Obtain a scoped whole-change review and commit the accepted work with stage and distribution evidence, build flags, output hashes, memory behavior, and reproduction commands. If either target remains unmet, report the precise remaining gap rather than claiming completion.

## Builder decisions

- Exact cache representation and storage limits, chosen from differential correctness and measured speed/RSS tradeoffs.
- Whether raw-neighbor status caching improves enough after direct rank/select optimization to justify its invalidation complexity.
- Which local-mapping, IDBA, count, and graph stages need further changes after new profiles.
- Whether full LTO provides a measurable benefit on this host.
- Which planned optimization milestones are retained or reverted based on measurements.
