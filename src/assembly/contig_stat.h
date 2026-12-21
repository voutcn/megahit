//
// Created by vout on 11/21/18.
//

#ifndef MEGAHIT_CONTIG_STAT_H
#define MEGAHIT_CONTIG_STAT_H

#include <omp.h>
#include <map>
#include <vector>
#include "unitig_graph.h"
#include "utils/histgram.h"
#include "utils/utils.h"

using ContigStat = std::map<std::string, uint64_t>;

inline ContigStat CalcAndPrintStat(UnitigGraph &graph, bool print = true,
                                   bool changed_only = false) {
  uint32_t n_isolated = 0, n_looped = 0;
  static const size_t kFastHistSize = 4096;
  const int num_threads = omp_get_max_threads();
  std::vector<std::vector<size_t>> local_fast(
      num_threads, std::vector<size_t>(kFastHistSize, 0));
  std::vector<phmap::flat_hash_map<uint64_t, size_t>> local_overflow(
      num_threads);

#pragma omp parallel reduction(+ : n_looped, n_isolated)
  {
    int tid = omp_get_thread_num();
    auto &fast = local_fast[tid];
    auto &overflow = local_overflow[tid];
#pragma omp for schedule(static)
    for (UnitigGraph::size_type i = 0; i < graph.size(); ++i) {
      auto adapter = graph.MakeVertexAdapter(i);
      if (changed_only && !adapter.IsChanged()) {
        continue;
      }
      uint64_t len = adapter.GetLength() + graph.k();
      if (len < kFastHistSize) {
        ++fast[len];
      } else {
        ++overflow[len];
      }
      n_looped += adapter.IsLoop();
      n_isolated += adapter.IsStandalone() || (graph.InDegree(adapter) == 0 &&
                                               graph.OutDegree(adapter) == 0);
    }
  }

  Histgram<uint64_t> hist;
  for (size_t len = 0; len < kFastHistSize; ++len) {
    size_t cnt = 0;
    for (int t = 0; t < num_threads; ++t) {
      cnt += local_fast[t][len];
    }
    if (cnt > 0) {
      hist.insert(len, cnt);
    }
  }
  for (int t = 0; t < num_threads; ++t) {
    for (const auto &kv : local_overflow[t]) {
      hist.insert(kv.first, kv.second);
    }
  }
  uint64_t total_size = hist.sum();
  ContigStat stat = {{"Max", hist.maximum()},
                     {"Min", hist.minimum()},
                     {"N50", hist.Nx(0.5 * total_size)},
                     {"total size", total_size},
                     {"number contigs", hist.size()},
                     {"number looped", n_looped},
                     {"number isolated", n_isolated}};

  if (print) {
    xinfo("");
    for (auto &kv : stat) {
      xinfoc("{s}: {}, ", kv.first.c_str(), kv.second);
    }
    xinfoc("{s}", "\n");
  }
  return stat;
}

#endif  // MEGAHIT_CONTIG_STAT_H
