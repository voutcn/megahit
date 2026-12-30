/*
 *  MEGAHIT
 *  Copyright (C) 2014 - 2015 The University of Hong Kong & L3 Bioinformatics
 * Limited
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/* contact: Dinghua Li <dhli@cs.hku.hk> */

#include "sdbg_pruning.h"
#include <omp.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <queue>
#include <unordered_set>
#include <vector>

#include "kmlib/kmbitvector.h"
#include "utils/histgram.h"
#include "utils/utils.h"

namespace sdbg_pruning {

double InferMinDepth(SDBG &dbg) {
  const int num_threads = omp_get_max_threads();
  std::vector<std::vector<size_t>> local_hists(
      num_threads, std::vector<size_t>(kMaxMul + 1, 0));

#pragma omp parallel
  {
    auto &local_hist = local_hists[omp_get_thread_num()];
#pragma omp for schedule(static)
    for (uint64_t i = 0; i < dbg.size(); ++i) {
      if (dbg.IsValidEdge(i)) {
        ++local_hist[dbg.EdgeMultiplicity(i)];
      }
    }
  }

  Histgram<mul_t> hist;
  for (int m = 0; m <= kMaxMul; ++m) {
    size_t cnt = 0;
    for (int t = 0; t < num_threads; ++t) {
      cnt += local_hists[t][m];
    }
    if (cnt > 0) {
      hist.insert(static_cast<mul_t>(m), cnt);
    }
  }

  double cov = hist.FirstLocalMinimum();
  for (int repeat = 1; repeat <= 100; ++repeat) {
    hist.TrimLow(static_cast<mul_t>(roundf(cov)));
    unsigned median = hist.median();
    double cov1 = sqrt(median);
    if (fabs(cov - cov1) < 1e-2) {
      return cov;
    }
    cov = cov1;
  }

  xwarn("Cannot detect min depth: unconverged");
  return 1;
}

int64_t Trim(SDBG &dbg, int len, AtomicBitVector &ignored) {
  int64_t number_tips = 0;
  AtomicBitVector to_remove(dbg.size());
  std::vector<uint64_t> path;
  // most edges are ignored, skip them word by word
  const uint64_t kWordSize = AtomicBitVector::kBitsPerWord;

#pragma omp parallel for reduction(+ : number_tips) private(path)
  for (uint64_t begin = 0; begin < dbg.size(); begin += kWordSize) {
    if (ignored.word_at(begin) == ~AtomicBitVector::word_type(0)) {
      continue;
    }
    const uint64_t end = std::min(begin + kWordSize, dbg.size());
    for (uint64_t id = begin; id < end; ++id) {
      if (!ignored.at(id) && dbg.EdgeOutdegreeZero(id)) {
        uint64_t prev = SDBG::kNullID;
        uint64_t cur = id;
        bool is_tip = false;
        path.clear();
        path.push_back(id);

        for (int i = 1; i < len; ++i) {
          int status = dbg.UniquePrevEdgeStatus(cur, &prev);
          if (status != 1) {
            is_tip = (status == 0);
            break;
          } else if (!dbg.IsUniqueValidInNode(cur)) {
            is_tip = true;
            break;
          } else {
            path.push_back(prev);
            cur = prev;
          }
        }
        if (is_tip) {
          for (unsigned long i : path) {
            to_remove.set(i);
          }
          ++number_tips;
          ignored.set(id);
          ignored.set(path.back());
          if (prev != SDBG::kNullID) {
            ignored.unset(prev);
          }
        }
      }
    }
  }

#pragma omp parallel for reduction(+ : number_tips) private(path)
  for (uint64_t begin = 0; begin < dbg.size(); begin += kWordSize) {
    if (ignored.word_at(begin) == ~AtomicBitVector::word_type(0)) {
      continue;
    }
    const uint64_t end = std::min(begin + kWordSize, dbg.size());
    for (uint64_t id = begin; id < end; ++id) {
      if (!ignored.at(id) && dbg.EdgeIndegreeZero(id)) {
        uint64_t next = SDBG::kNullID;
        uint64_t cur = id;
        bool is_tip = false;
        path.clear();
        path.push_back(id);

        for (int i = 1; i < len; ++i) {
          int status = dbg.UniqueNextEdgeStatus(cur, &next);
          if (status != 1) {
            is_tip = (status == 0);
            break;
          } else if (!dbg.HasUniqueIncomingKnown(cur)) {
            is_tip = true;
            break;
          } else {
            path.push_back(next);
            cur = next;
          }
        }
        if (is_tip) {
          for (unsigned long i : path) {
            to_remove.set(i);
          }
          ++number_tips;
          ignored.set(id);
          ignored.set(path.back());
          if (next != SDBG::kNullID) {
            ignored.unset(next);
          }
        }
      }
    }
  }

#pragma omp parallel for
  for (uint64_t begin = 0; begin < dbg.size(); begin += kWordSize) {
    if (to_remove.word_at(begin) == 0) {
      continue;
    }
    const uint64_t end = std::min(begin + kWordSize, dbg.size());
    for (uint64_t id = begin; id < end; ++id) {
      if (to_remove.at(id)) {
        dbg.SetInvalidEdge(id);
      }
    }
  }
  return number_tips;
}

uint64_t RemoveTips(SDBG &dbg, int max_tip_len) {
  uint64_t number_tips = 0;
  SimpleTimer timer;
  // ignore all edges but those with zero in-degree or zero out-degree
  const std::vector<AtomicBitVector::word_type> all_ones(
      dbg.size() / AtomicBitVector::kBitsPerWord + 1,
      ~AtomicBitVector::word_type(0));
  AtomicBitVector ignored(all_ones.begin(), all_ones.end());

#pragma omp parallel for
  for (uint64_t id = 0; id < dbg.size(); ++id) {
    if (!dbg.IsLast(id)) {
      continue;
    }
    uint64_t outgoings[4], incomings[4];
    int out_degree = dbg.OutgoingEdgesOfNode(id, outgoings);
    int in_degree = dbg.IncomingEdgesOfNode(id, incomings);
    if (in_degree == 0) {
      for (int i = 0; i < out_degree; ++i) {
        ignored.unset(outgoings[i]);
      }
    }
    if (out_degree == 0) {
      for (int i = 0; i < in_degree; ++i) {
        ignored.unset(incomings[i]);
      }
    }
  }

  for (int len = 2; len < max_tip_len; len *= 2) {
    xinfo("Removing tips with length less than {}; ", len);
    timer.reset();
    timer.start();
    number_tips += Trim(dbg, len, ignored);
    timer.stop();
    xinfoc("Accumulated tips removed: {}; time elapsed: {.4}\n", number_tips,
           timer.elapsed());
  }

  xinfo("Removing tips with length less than {}; ", max_tip_len);
  timer.reset();
  timer.start();
  number_tips += Trim(dbg, max_tip_len, ignored);
  timer.stop();
  xinfoc("Accumulated tips removed: {}; time elapsed: {.4}\n", number_tips,
         timer.elapsed());

  return number_tips;
}

}  // namespace sdbg_pruning