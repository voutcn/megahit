//
// Created by vout on 11/23/18.
//

#ifndef MEGAHIT_JUNCION_INDEX_H
#define MEGAHIT_JUNCION_INDEX_H

#include <omp.h>
#include <sdbg/sdbg_def.h>
#include <algorithm>
#include <tuple>
#include <vector>
#include <utils/utils.h>
#include "parallel_hashmap/phmap.h"
#include "sequence/kmer_plus.h"
#include "sequence/sequence_package.h"
#include "utils/mutex.h"

template <class KmerType>
class ContigFlankIndex {
 public:
  struct FlankInfo {
    uint64_t ext_seq : 58;
    unsigned ext_len : 6;
    float mul;
  } __attribute__((packed));
  using Flank = KmerPlus<KmerType, FlankInfo>;
  using HashSet = phmap::flat_hash_set<Flank, KmerHash>;

 public:
  ContigFlankIndex(unsigned k, unsigned step) : k_(k), step_(step) {}
  size_t size() const { return hash_index_.size(); }

  void FeedBatchContigs(SeqPackage &seq_pkg, const std::vector<float> &mul) {
    const size_t total_contigs = seq_pkg.seq_count();
    if (total_contigs == 0) return;
    const int num_threads = omp_get_max_threads();
    std::vector<std::vector<Flank>> thread_flanks(num_threads);
    static const size_t kChunkContigs = 65536;

    for (size_t chunk_begin = 0; chunk_begin < total_contigs;
         chunk_begin += kChunkContigs) {
      const size_t chunk_end =
          std::min(chunk_begin + kChunkContigs, total_contigs);
#pragma omp parallel
      {
        auto &local_flanks = thread_flanks[omp_get_thread_num()];
        local_flanks.clear();
#pragma omp for schedule(static)
        for (size_t i = chunk_begin; i < chunk_end; ++i) {
          auto seq_view = seq_pkg.GetSeqView(i);
          size_t seq_len = seq_view.length();
          if (seq_len < k_ + 1) continue;
          for (int strand = 0; strand < 2; ++strand) {
            auto get_jth_char = [&seq_view, strand,
                                 seq_len](unsigned j) -> uint8_t {
              uint8_t c = seq_view.base_at(strand == 0 ? j : (seq_len - 1 - j));
              return strand == 0 ? c : 3u ^ c;
            };
            KmerType kmer;
            for (unsigned j = 0; j < k_ + 1; ++j) {
              kmer.ShiftAppend(get_jth_char(j), k_ + 1);
            }
            if (kmer.IsPalindrome(k_ + 1)) continue;
            unsigned ext_len =
                std::min(static_cast<size_t>(step_ - 1), seq_len - (k_ + 1));
            uint64_t ext_seq = 0;
            for (unsigned j = 0; j < ext_len; ++j) {
              ext_seq |= uint64_t(get_jth_char(k_ + 1 + j)) << j * 2;
            }
            local_flanks.emplace_back(kmer,
                                      FlankInfo{ext_seq, ext_len, mul[i]});
            if (seq_len == k_ + 1) break;
          }
        }
      }

      size_t chunk_new = 0;
      for (int t = 0; t < num_threads; ++t) chunk_new += thread_flanks[t].size();
      if (chunk_new > 0) hash_index_.reserve(hash_index_.size() + chunk_new);
      for (int t = 0; t < num_threads; ++t) {
        for (const auto &flank : thread_flanks[t]) {
          auto res = hash_index_.emplace(flank);
          if (!res.second) {
            // break ties by all fields, so that the result does not depend on
            // the order of insertion
            const FlankInfo &info = flank.aux;
            const FlankInfo old = res.first->aux;
            if (std::make_tuple(old.ext_len, old.ext_seq, old.mul) <
                std::make_tuple(info.ext_len, info.ext_seq, info.mul)) {
              hash_index_.erase(res.first);
              res = hash_index_.emplace(flank);
              assert(res.second);
            }
          }
        }
      }
    }
  }

  template <class CollectorType>
  size_t FindNextKmersFromReads(const SeqPackage &seq_pkg,
                                CollectorType *out) const {
    if (hash_index_.empty()) return 0;
    static const unsigned kPrefetchDist = 8;
    struct ProbeSlot {
      Flank flank, rflank;
      size_t hf, hr;
    };
    const KmerHash hash_fn = hash_index_.hash_function();
    std::vector<uint8_t> kmer_exist;
    std::vector<float> kmer_mul;
    size_t num_aligned_reads = 0;

#pragma omp parallel for reduction(+ : num_aligned_reads) private(kmer_exist, kmer_mul)
    for (unsigned seq_id = 0; seq_id < seq_pkg.seq_count(); ++seq_id) {
      auto seq_view = seq_pkg.GetSeqView(seq_id);
      size_t length = seq_view.length();
      if (length < k_ + step_ + 1) continue;

      bool success = false;
      bool any_match = false;
      kmer_exist.assign(length, 0);
      kmer_mul.assign(length, 0.0f);

      auto raw_addr = seq_view.raw_address();
      const SeqPackage::TWord *raw_ptr = raw_addr.first;
      const unsigned raw_shift = raw_addr.second;
      auto base_at = [raw_ptr, raw_shift](unsigned idx) -> uint8_t {
        return static_cast<uint8_t>(
            SeqPackage::TVector::at(raw_ptr, raw_shift + idx));
      };

      Flank flank, rflank;
      auto &kmer = flank.kmer;
      auto &rkmer = rflank.kmer;
      for (unsigned j = 0; j < k_ + 1; ++j) {
        kmer.ShiftAppend(base_at(j), k_ + 1);
      }
      rkmer = kmer;
      rkmer.ReverseComplement(k_ + 1);

      ProbeSlot ring[kPrefetchDist];
      const unsigned total_pos = static_cast<unsigned>(length - k_);
      const unsigned warmup = std::min(kPrefetchDist, total_pos);

      auto fill_slot = [&](unsigned pos) {
        if (pos > 0) {
          uint8_t c = base_at(pos + k_);
          kmer.ShiftAppend(c, k_ + 1);
          rkmer.ShiftPreappend(3u ^ c, k_ + 1);
        }
        ProbeSlot &slot = ring[pos & (kPrefetchDist - 1)];
        slot.flank = flank;
        slot.rflank = rflank;
        slot.hf = phmap::phmap_mix<sizeof(size_t)>()(hash_fn(slot.flank));
        slot.hr = phmap::phmap_mix<sizeof(size_t)>()(hash_fn(slot.rflank));
        hash_index_.prefetch_hash(slot.hf);
        hash_index_.prefetch_hash(slot.hr);
      };

      auto consume_slot = [&](unsigned cur_pos) {
        if (kmer_exist[cur_pos]) return;
        const ProbeSlot &slot = ring[cur_pos & (kPrefetchDist - 1)];
        auto iter = hash_index_.find(slot.flank, slot.hf);
        if (iter != hash_index_.end()) {
          any_match = true;
          kmer_exist[cur_pos] = 1;
          uint64_t ext_seq = iter->aux.ext_seq;
          unsigned ext_len = iter->aux.ext_len;
          float mul = iter->aux.mul;
          kmer_mul[cur_pos] = mul;
          for (unsigned j = 0; j < ext_len && cur_pos + k_ + 1 + j < length;
               ++j) {
            if (base_at(cur_pos + k_ + 1 + j) == ((ext_seq >> j * 2u) & 3u)) {
              kmer_exist[cur_pos + j + 1] = 1;
              kmer_mul[cur_pos + j + 1] = mul;
            } else {
              break;
            }
          }
        }
        if ((iter = hash_index_.find(slot.rflank, slot.hr)) !=
            hash_index_.end()) {
          any_match = true;
          uint64_t ext_seq = iter->aux.ext_seq;
          unsigned ext_len = iter->aux.ext_len;
          float mul = iter->aux.mul;
          kmer_mul[cur_pos] =
              kmer_exist[cur_pos] ? (kmer_mul[cur_pos] + mul) / 2 : mul;
          kmer_exist[cur_pos] = 1;
          for (unsigned j = 0; j < ext_len && cur_pos >= j + 1; ++j) {
            if ((3u ^ base_at(cur_pos - 1 - j)) == ((ext_seq >> j * 2u) & 3u)) {
              kmer_mul[cur_pos - 1 - j] =
                  kmer_exist[cur_pos - 1 - j]
                      ? (kmer_mul[cur_pos - 1 - j] + mul) / 2
                      : mul;
              kmer_exist[cur_pos - 1 - j] = 1;
            } else {
              break;
            }
          }
        }
      };

      for (unsigned p = 0; p < warmup; ++p) fill_slot(p);
      for (unsigned p = warmup; p < total_pos; ++p) {
        consume_slot(p - warmup);
        fill_slot(p);
      }
      for (unsigned p = total_pos - warmup; p < total_pos; ++p) consume_slot(p);
      if (!any_match) continue;

      typename CollectorType::kmer_type new_kmer, new_rkmer;

      for (unsigned accumulated_len = 0, min_pos = 0, j = 0, end_pos = 0;
           j + k_ < length; ++j) {
        accumulated_len = kmer_exist[j] ? accumulated_len + 1 : 0;
        // position of the least frequent (k+1)-mer of the new k-mer
        if (j > step_ && min_pos < j - step_) {
          min_pos = j - step_;
          for (unsigned p = min_pos + 1; p <= j; ++p) {
            min_pos = kmer_mul[p] <= kmer_mul[min_pos] ? p : min_pos;
          }
        } else if (kmer_mul[j] <= kmer_mul[min_pos]) {
          min_pos = j;
        }
        if (accumulated_len >= step_ + 1) {
          unsigned target_end = j + k_ + 1;
          if (end_pos + 8 < target_end) {
            while (end_pos < target_end) {
              auto c = seq_view.base_at(end_pos);
              new_kmer.ShiftAppend(c, k_ + step_ + 1);
              new_rkmer.ShiftPreappend(3u ^ c, k_ + step_ + 1);
              end_pos++;
            }
          } else {
            if (end_pos + k_ + step_ + 1 < target_end) {
              end_pos = target_end - (k_ + step_ + 1);
            }
            while (end_pos < target_end) {
              auto c = seq_view.base_at(end_pos);
              new_kmer.ShiftAppend(c, k_ + step_ + 1);
              end_pos++;
            }
            new_rkmer = new_kmer;
            new_rkmer.ReverseComplement(k_ + step_ + 1);
          }
          // A k-mer is not more frequent than any part of it. The mean of the
          // parts would hide errors between two contigs of high multiplicity
          const float mul = kmer_mul[min_pos];
          assert(mul <= kMaxMul + 1);
          out->Insert(new_kmer < new_rkmer ? new_kmer : new_rkmer,
                      static_cast<mul_t>(
                          std::min(kMaxMul, static_cast<int>(mul + 0.5))));
          success = true;
        }
      }
      num_aligned_reads += success;
    }
    return num_aligned_reads;
  }

 private:
  HashSet hash_index_;
  unsigned k_{};
  unsigned step_{};
};

#endif  // MEGAHIT_JUNCION_INDEX_H
