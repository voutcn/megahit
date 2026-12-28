//
// Created by vout on 11/23/18.
//

#ifndef MEGAHIT_JUNCION_INDEX_H
#define MEGAHIT_JUNCION_INDEX_H

#include <omp.h>
#include <sdbg/sdbg_def.h>
#ifdef __linux__
#include <sys/mman.h>
#endif
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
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

 private:
  struct CandHit {
    unsigned pos;
    uint8_t flags;  // bit 0: forward hit, bit 1: reverse-complement hit
  };

  // Single-word (64-bit, k=3) blocked Bloom filter parameters.
  static constexpr uint64_t kMinBloomWords = 1ULL << 12;          // 32 KiB
  static constexpr uint64_t kMaxBloomWords = 1ULL << 24;          // 128 MiB
  static constexpr uint64_t kTargetBitsPerFlank = 16ULL;          // 16-32 bpk
  static constexpr uint64_t kMinBitsPerFlank = 8ULL;              // disable < 8 bpk
  static constexpr size_t kPrefetchMinBytes = 2ULL << 20;         // >= 2 MiB (spills L2)
  static constexpr unsigned kBloomPrefetchDist = 8u;              // power-of-2 ring size
  static constexpr unsigned kHashPrefetchDist = 8u;               // power-of-2 ring size
  static constexpr size_t kParallelBuildMinFlanks = 1ULL << 18;   // 262,144 flanks
  static constexpr size_t kParallelBuildChunk = 131072;

  static_assert(kMinBloomWords <= kMaxBloomWords,
                "kMinBloomWords must not exceed kMaxBloomWords");
  static_assert((kBloomPrefetchDist & (kBloomPrefetchDist - 1u)) == 0u,
                "kBloomPrefetchDist must be a power of two");
  static_assert((kHashPrefetchDist & (kHashPrefetchDist - 1u)) == 0u,
                "kHashPrefetchDist must be a power of two");

  static inline uint64_t MixPrefix64(uint64_t x) {
    x *= 0x9E3779B97F4A7C15ULL;
    return x ^ (x >> 32);
  }

  static inline uint64_t BloomBitMask(uint64_t h) {
    return (1ULL << (h & 63ULL)) | (1ULL << ((h >> 6) & 63ULL)) |
           (1ULL << ((h >> 12) & 63ULL));
  }

  static inline void BloomInsertHash(uint64_t *bloom, uint64_t word_mask,
                                     uint64_t h) {
    bloom[(h >> 18) & word_mask] |= BloomBitMask(h);
  }

  static inline void BloomAtomicInsertHash(uint64_t *bloom, uint64_t word_mask,
                                           uint64_t h) {
    __atomic_fetch_or(&bloom[(h >> 18) & word_mask], BloomBitMask(h),
                      __ATOMIC_RELAXED);
  }

  static inline void BloomPrefetchHash(const uint64_t *bloom,
                                       uint64_t word_mask, uint64_t h) {
    __builtin_prefetch(&bloom[(h >> 18) & word_mask], 0, 3);
  }

  static inline bool BloomTestHash(const uint64_t *bloom, uint64_t word_mask,
                                   uint64_t h) {
    uint64_t bm = BloomBitMask(h);
    return (bloom[(h >> 18) & word_mask] & bm) == bm;
  }

  static inline uint64_t ExtractPrefix64(const SeqPackage::TWord *words,
                                         unsigned base_offset, unsigned len) {
    static_assert(sizeof(SeqPackage::TWord) == 4 &&
                      SeqPackage::kBasesPerWord == 16,
                  "ExtractPrefix64 assumes 32-bit SeqPackage words");
    assert(len >= 1u && len <= 32u);
    const SeqPackage::TWord *p = words + (base_offset >> 4);
    unsigned shift = (base_offset & 15u) << 1;
    unsigned total_bits = shift + (len << 1);
    uint64_t hi = static_cast<uint64_t>(p[0]) << 32;
    if (total_bits > 32u) {
      hi |= static_cast<uint64_t>(p[1]);
    }
    uint64_t v = hi << shift;
    if (shift > 0u && total_bits > 64u) {
      v |= static_cast<uint64_t>(p[2]) >> (32u - shift);
    }
    return v >> (64u - (len << 1));
  }

  static inline uint64_t ReverseComplementPrefix64(uint64_t v, unsigned len) {
    assert(len >= 1u && len <= 32u);
    uint64_t rc = kmlib::bit::ReverseComplement<2, uint64_t>(v);
    return rc >> (64u - (len << 1));
  }

  template <unsigned NW>
  static inline uint64_t ExtractKmerPrefix64(const Kmer<NW, uint64_t> &km,
                                             unsigned p_len) {
    return km.data()[0] >> ((32u - p_len) << 1);
  }

  template <unsigned NW>
  static inline uint64_t ExtractKmerPrefix64(const Kmer<NW, uint32_t> &km,
                                             unsigned p_len) {
    uint64_t top = static_cast<uint64_t>(km.data()[0]) << 32;
    if (NW >= 2 && p_len > 16u) {
      top |= static_cast<uint64_t>(km.data()[NW >= 2 ? 1 : 0]);
    }
    return top >> ((32u - p_len) << 1);
  }

  template <unsigned NW>
  static inline void BuildKmerFromRaw(Kmer<NW, uint32_t> &dst,
                                      const SeqPackage::TWord *raw_ptr,
                                      unsigned raw_shift, unsigned cur_pos,
                                      unsigned kp1) {
    dst.InitFromPtr(raw_ptr, raw_shift + cur_pos, kp1);
  }

  template <unsigned NW>
  static inline void BuildKmerFromRaw(Kmer<NW, uint64_t> &dst,
                                      const SeqPackage::TWord *raw_ptr,
                                      unsigned raw_shift, unsigned cur_pos,
                                      unsigned kp1) {
    if (NW == 1) {
      uint64_t v = ExtractPrefix64(raw_ptr, raw_shift + cur_pos, kp1);
      dst.mutable_data()[0] = v << ((32u - kp1) << 1);
      return;
    }
    uint64_t *d = dst.mutable_data();
    unsigned used = (kp1 + 31u) >> 5;
    for (unsigned w = 0; w < used; ++w) {
      unsigned rem = kp1 - (w << 5);
      unsigned chunk = rem < 32u ? rem : 32u;
      uint64_t v =
          ExtractPrefix64(raw_ptr, raw_shift + cur_pos + (w << 5), chunk);
      d[w] = v << ((32u - chunk) << 1);
    }
    for (unsigned w = used; w < NW; ++w) {
      d[w] = 0;
    }
  }

  template <class K>
  static inline void BuildRevKmerFromRaw(K &dst, const K &fwd, bool fwd_built,
                                         const SeqPackage::TWord *raw_ptr,
                                         unsigned raw_shift, unsigned cur_pos,
                                         unsigned kp1) {
    if (fwd_built) {
      dst = fwd;
    } else {
      BuildKmerFromRaw(dst, raw_ptr, raw_shift, cur_pos, kp1);
    }
    dst.ReverseComplement(kp1);
  }

  static inline void BuildRevKmerFromRaw(Kmer<1, uint64_t> &dst,
                                         const Kmer<1, uint64_t> &fwd,
                                         bool fwd_built,
                                         const SeqPackage::TWord *raw_ptr,
                                         unsigned raw_shift, unsigned cur_pos,
                                         unsigned kp1) {
    uint64_t v = fwd_built
                     ? (fwd.data()[0] >> ((32u - kp1) << 1))
                     : ExtractPrefix64(raw_ptr, raw_shift + cur_pos, kp1);
    dst.mutable_data()[0] =
        ReverseComplementPrefix64(v, kp1) << ((32u - kp1) << 1);
  }

  void ClearBloom() {
    use_bloom_ = false;
    bloom_storage_.clear();
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (bloom_mmap_base_ != nullptr) {
      munmap(bloom_mmap_base_, bloom_mmap_size_);
      bloom_mmap_base_ = nullptr;
      bloom_mmap_size_ = 0;
    }
#endif
    bloom_aligned_ = nullptr;
    bloom_words_ = 0;
    bloom_mask_ = 0;
  }

  inline void ApplyFwdMatch(const SeqPackage::TWord *raw_ptr,
                            unsigned raw_shift, size_t length, unsigned pos,
                            const FlankInfo &aux,
                            std::vector<uint8_t> &kmer_exist,
                            std::vector<float> &kmer_mul) const {
    const unsigned kp1 = k_ + 1u;
    kmer_exist[pos] = 1;
    uint64_t ext_seq = aux.ext_seq;
    unsigned ext_len = aux.ext_len;
    float mul = aux.mul;
    kmer_mul[pos] = mul;
    for (unsigned j = 0; j < ext_len && pos + kp1 + j < length; ++j) {
      uint8_t c = static_cast<uint8_t>(
          SeqPackage::TVector::at(raw_ptr, raw_shift + pos + kp1 + j));
      if (c == ((ext_seq >> j * 2u) & 3u)) {
        kmer_exist[pos + j + 1] = 1;
        kmer_mul[pos + j + 1] = mul;
      } else {
        break;
      }
    }
  }

  inline void ApplyRevMatch(const SeqPackage::TWord *raw_ptr,
                            unsigned raw_shift, unsigned pos,
                            const FlankInfo &aux,
                            std::vector<uint8_t> &kmer_exist,
                            std::vector<float> &kmer_mul) const {
    uint64_t ext_seq = aux.ext_seq;
    unsigned ext_len = aux.ext_len;
    float mul = aux.mul;
    kmer_mul[pos] = kmer_exist[pos] ? (kmer_mul[pos] + mul) / 2 : mul;
    kmer_exist[pos] = 1;
    for (unsigned j = 0; j < ext_len && pos >= j + 1; ++j) {
      uint8_t c = static_cast<uint8_t>(
          SeqPackage::TVector::at(raw_ptr, raw_shift + pos - 1 - j));
      if ((3u ^ c) == ((ext_seq >> j * 2u) & 3u)) {
        kmer_mul[pos - 1 - j] =
            kmer_exist[pos - 1 - j] ? (kmer_mul[pos - 1 - j] + mul) / 2 : mul;
        kmer_exist[pos - 1 - j] = 1;
      } else {
        break;
      }
    }
  }

  __attribute__((noinline)) bool VerifyCandHits(
      const SeqPackage::TWord *raw_ptr, unsigned raw_shift, size_t length,
      const std::vector<CandHit> &cand_hits, std::vector<uint8_t> &kmer_exist,
      std::vector<float> &kmer_mul) const {
    const unsigned kp1 = k_ + 1u;
    const size_t n_hits = cand_hits.size();
    kmer_exist.assign(length, 0);
    kmer_mul.assign(length, 0.0f);
    bool any_match = false;

    if (n_hits == 1) {
      const unsigned pos = cand_hits[0].pos;
      const uint8_t flags = cand_hits[0].flags;
      Flank flank, rflank;
      bool fwd_built = false;
      if (flags & 1u) {
        BuildKmerFromRaw(flank.kmer, raw_ptr, raw_shift, pos, kp1);
        fwd_built = true;
        auto iter = hash_index_.find(flank);
        if (iter != hash_index_.end()) {
          any_match = true;
          ApplyFwdMatch(raw_ptr, raw_shift, length, pos, iter->aux, kmer_exist,
                        kmer_mul);
        }
      }
      if (flags & 2u) {
        BuildRevKmerFromRaw(rflank.kmer, flank.kmer, fwd_built, raw_ptr,
                            raw_shift, pos, kp1);
        auto iter = hash_index_.find(rflank);
        if (iter != hash_index_.end()) {
          any_match = true;
          ApplyRevMatch(raw_ptr, raw_shift, pos, iter->aux, kmer_exist,
                        kmer_mul);
        }
      }
      return any_match;
    }

    struct HashSlot {
      unsigned pos;
      uint8_t flags;
      Flank flank;
      Flank rflank;
      size_t hf;
      size_t hr;
    };
    HashSlot hring[kHashPrefetchDist];
    const KmerHash hash_fn = hash_index_.hash_function();

    auto fill_hash = [&](size_t idx) {
      HashSlot &s = hring[idx & (kHashPrefetchDist - 1u)];
      const unsigned pos = cand_hits[idx].pos;
      if (kmer_exist[pos]) {
        s.flags = 0u;
        return;
      }
      const uint8_t flags = cand_hits[idx].flags;
      s.pos = pos;
      s.flags = flags;
      bool fwd_built = false;
      if (flags & 1u) {
        BuildKmerFromRaw(s.flank.kmer, raw_ptr, raw_shift, pos, kp1);
        fwd_built = true;
        s.hf = phmap::phmap_mix<sizeof(size_t)>()(hash_fn(s.flank));
        hash_index_.prefetch_hash(s.hf);
      }
      if (flags & 2u) {
        BuildRevKmerFromRaw(s.rflank.kmer, s.flank.kmer, fwd_built, raw_ptr,
                            raw_shift, pos, kp1);
        s.hr = phmap::phmap_mix<sizeof(size_t)>()(hash_fn(s.rflank));
        hash_index_.prefetch_hash(s.hr);
      }
    };

    auto consume_hash = [&](size_t idx) {
      const HashSlot &s = hring[idx & (kHashPrefetchDist - 1u)];
      if (s.flags == 0u || kmer_exist[s.pos]) return;
      if (s.flags & 1u) {
        auto iter = hash_index_.find(s.flank, s.hf);
        if (iter != hash_index_.end()) {
          any_match = true;
          ApplyFwdMatch(raw_ptr, raw_shift, length, s.pos, iter->aux,
                        kmer_exist, kmer_mul);
        }
      }
      if (s.flags & 2u) {
        auto iter = hash_index_.find(s.rflank, s.hr);
        if (iter != hash_index_.end()) {
          any_match = true;
          ApplyRevMatch(raw_ptr, raw_shift, s.pos, iter->aux, kmer_exist,
                        kmer_mul);
        }
      }
    };

    const size_t hw =
        std::min(static_cast<size_t>(kHashPrefetchDist), n_hits);
    for (size_t i = 0; i < hw; ++i) fill_hash(i);
    for (size_t i = hw; i < n_hits; ++i) {
      consume_hash(i - hw);
      fill_hash(i);
    }
    for (size_t i = n_hits - hw; i < n_hits; ++i) consume_hash(i);
    return any_match;
  }

  __attribute__((noinline)) bool ScanReadWithBloomPrefetch(
      const SeqPackage::TWord *raw_ptr, unsigned raw_shift, size_t length,
      std::vector<CandHit> &cand_hits, std::vector<uint8_t> &kmer_exist,
      std::vector<float> &kmer_mul) const {
    struct BloomSlot {
      uint64_t hf;
      uint64_t hr;
    };

    const uint64_t *bloom_ptr = bloom_aligned_;
    const uint64_t bmask = bloom_mask_;
    const unsigned kp1 = k_ + 1u;
    const unsigned p_len = prefix_len_;
    const uint64_t pre_mask = (1ULL << (p_len << 1)) - 1ULL;
    const unsigned rev_shift = (p_len - 1u) << 1;
    const bool same_base_idx = (p_len == kp1);
    const unsigned total_pos = static_cast<unsigned>(length - k_);

    auto base_at = [raw_ptr, raw_shift](unsigned idx) -> uint8_t {
      return static_cast<uint8_t>(
          SeqPackage::TVector::at(raw_ptr, raw_shift + idx));
    };

    cand_hits.clear();
    uint64_t fwd_pre = ExtractPrefix64(raw_ptr, raw_shift, p_len);
    uint64_t rev_pre = ReverseComplementPrefix64(
        ExtractPrefix64(raw_ptr, raw_shift + kp1 - p_len, p_len), p_len);

    BloomSlot ring[kBloomPrefetchDist];
    {
      uint64_t hf = MixPrefix64(fwd_pre);
      uint64_t hr = MixPrefix64(rev_pre);
      ring[0] = {hf, hr};
      BloomPrefetchHash(bloom_ptr, bmask, hf);
      BloomPrefetchHash(bloom_ptr, bmask, hr);
    }

    auto produce_next = [&](unsigned p) {
      uint8_t cf = base_at(p + p_len - 1u);
      uint8_t cr = same_base_idx ? cf : base_at(p + k_);
      fwd_pre = ((fwd_pre << 2) | cf) & pre_mask;
      rev_pre = (rev_pre >> 2) | (static_cast<uint64_t>(3u ^ cr) << rev_shift);
      uint64_t hf = MixPrefix64(fwd_pre);
      uint64_t hr = MixPrefix64(rev_pre);
      ring[p & (kBloomPrefetchDist - 1u)] = {hf, hr};
      BloomPrefetchHash(bloom_ptr, bmask, hf);
      BloomPrefetchHash(bloom_ptr, bmask, hr);
    };

    const unsigned warmup =
        std::min(static_cast<unsigned>(kBloomPrefetchDist), total_pos);
    for (unsigned p = 1; p < warmup; ++p) {
      produce_next(p);
    }
    unsigned prod_pos = warmup;

    for (unsigned cur_pos = 0; cur_pos < total_pos; ++cur_pos) {
      const BloomSlot slot = ring[cur_pos & (kBloomPrefetchDist - 1u)];
      if (prod_pos < total_pos) {
        produce_next(prod_pos++);
      }
      uint8_t fh = BloomTestHash(bloom_ptr, bmask, slot.hf) ? 1u : 0u;
      uint8_t rh = BloomTestHash(bloom_ptr, bmask, slot.hr) ? 2u : 0u;
      uint8_t flags = static_cast<uint8_t>(fh | rh);
      if (__builtin_expect(flags != 0u, 0)) {
        cand_hits.push_back(CandHit{cur_pos, flags});
      }
    }
    if (cand_hits.empty()) return false;
    return VerifyCandHits(raw_ptr, raw_shift, length, cand_hits, kmer_exist,
                          kmer_mul);
  }

  __attribute__((noinline)) bool ScanReadWithBloomDirect(
      const SeqPackage::TWord *raw_ptr, unsigned raw_shift, size_t length,
      std::vector<CandHit> &cand_hits, std::vector<uint8_t> &kmer_exist,
      std::vector<float> &kmer_mul) const {
    const uint64_t *bloom_ptr = bloom_aligned_;
    const uint64_t bmask = bloom_mask_;
    const unsigned kp1 = k_ + 1u;
    const unsigned p_len = prefix_len_;
    const uint64_t pre_mask = (1ULL << (p_len << 1)) - 1ULL;
    const unsigned rev_shift = (p_len - 1u) << 1;
    const bool same_base_idx = (p_len == kp1);
    const unsigned total_pos = static_cast<unsigned>(length - k_);

    auto base_at = [raw_ptr, raw_shift](unsigned idx) -> uint8_t {
      return static_cast<uint8_t>(
          SeqPackage::TVector::at(raw_ptr, raw_shift + idx));
    };

    cand_hits.clear();
    uint64_t fwd_pre = ExtractPrefix64(raw_ptr, raw_shift, p_len);
    uint64_t rev_pre = ReverseComplementPrefix64(
        ExtractPrefix64(raw_ptr, raw_shift + kp1 - p_len, p_len), p_len);

    {
      uint8_t fh =
          BloomTestHash(bloom_ptr, bmask, MixPrefix64(fwd_pre)) ? 1u : 0u;
      uint8_t rh =
          BloomTestHash(bloom_ptr, bmask, MixPrefix64(rev_pre)) ? 2u : 0u;
      uint8_t flags = static_cast<uint8_t>(fh | rh);
      if (__builtin_expect(flags != 0u, 0)) {
        cand_hits.push_back(CandHit{0u, flags});
      }
    }
    for (unsigned cur_pos = 1; cur_pos < total_pos; ++cur_pos) {
      uint8_t cf = base_at(cur_pos + p_len - 1u);
      uint8_t cr = same_base_idx ? cf : base_at(cur_pos + k_);
      fwd_pre = ((fwd_pre << 2) | cf) & pre_mask;
      rev_pre = (rev_pre >> 2) | (static_cast<uint64_t>(3u ^ cr) << rev_shift);
      uint8_t fh =
          BloomTestHash(bloom_ptr, bmask, MixPrefix64(fwd_pre)) ? 1u : 0u;
      uint8_t rh =
          BloomTestHash(bloom_ptr, bmask, MixPrefix64(rev_pre)) ? 2u : 0u;
      uint8_t flags = static_cast<uint8_t>(fh | rh);
      if (__builtin_expect(flags != 0u, 0)) {
        cand_hits.push_back(CandHit{cur_pos, flags});
      }
    }
    if (cand_hits.empty()) return false;
    return VerifyCandHits(raw_ptr, raw_shift, length, cand_hits, kmer_exist,
                          kmer_mul);
  }

 public:
  // Cap prefix at 31 bases (62 bits) so (1ULL << (prefix_len_ * 2)) - 1ULL
  // remains well-defined on 64-bit unsigned integers.
  ContigFlankIndex(unsigned k, unsigned step)
      : k_(k), step_(step), prefix_len_(std::min(k + 1u, 31u)) {}
  ~ContigFlankIndex() { ClearBloom(); }
  ContigFlankIndex(const ContigFlankIndex &) = delete;
  ContigFlankIndex &operator=(const ContigFlankIndex &) = delete;
  size_t size() const { return hash_index_.size(); }

  void BuildBloomFilter() {
    ClearBloom();
    const size_t n = hash_index_.size();
    if (n == 0 || prefix_len_ == 0 ||
        kMaxBloomWords * 64ULL < static_cast<uint64_t>(n) * kMinBitsPerFlank) {
      return;
    }

    uint64_t words = kMinBloomWords;
    uint64_t target =
        (static_cast<uint64_t>(n) * kTargetBitsPerFlank + 63ULL) / 64ULL;
    while (words < target && words < kMaxBloomWords) {
      words <<= 1;
    }
    const size_t bloom_bytes = static_cast<size_t>(words) * sizeof(uint64_t);

#if defined(__linux__) && defined(MADV_HUGEPAGE)
    if (bloom_bytes >= (2ULL << 20)) {
      const size_t kHugePage = 2ULL << 20;
      const size_t alloc_size = bloom_bytes + kHugePage;
      void *raw = mmap(nullptr, alloc_size, PROT_READ | PROT_WRITE,
                       MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
      if (raw != MAP_FAILED) {
        bloom_mmap_base_ = raw;
        bloom_mmap_size_ = alloc_size;
        uintptr_t base_addr = reinterpret_cast<uintptr_t>(raw);
        uintptr_t aligned =
            (base_addr + kHugePage - 1ULL) & ~(kHugePage - 1ULL);
        bloom_aligned_ = reinterpret_cast<uint64_t *>(aligned);
        madvise(bloom_aligned_, bloom_bytes, MADV_HUGEPAGE);
      }
    }
#endif
    if (bloom_aligned_ == nullptr) {
      bloom_storage_.assign(words + 8ULL, 0ULL);
      uintptr_t raw = reinterpret_cast<uintptr_t>(bloom_storage_.data());
      uintptr_t aligned = (raw + 63ULL) & ~63ULL;
      bloom_aligned_ = reinterpret_cast<uint64_t *>(aligned);
    }

    bloom_words_ = words;
    bloom_mask_ = words - 1ULL;
    uint64_t *bptr = bloom_aligned_;
    const uint64_t mask = bloom_mask_;
    const unsigned p_len = prefix_len_;

    if (n >= kParallelBuildMinFlanks && omp_get_max_threads() > 1) {
      std::vector<uint64_t> buf;
      buf.reserve(kParallelBuildChunk);
      auto flush = [&]() {
        const size_t m = buf.size();
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < m; ++i) {
          if (i + 16 < m) {
            __builtin_prefetch(&bptr[(buf[i + 16] >> 18) & mask], 1, 3);
          }
          BloomAtomicInsertHash(bptr, mask, buf[i]);
        }
        buf.clear();
      };
      for (const auto &flank : hash_index_) {
        buf.push_back(MixPrefix64(ExtractKmerPrefix64(flank.kmer, p_len)));
        if (buf.size() == kParallelBuildChunk) flush();
      }
      if (!buf.empty()) flush();
    } else {
      for (const auto &flank : hash_index_) {
        BloomInsertHash(bptr, mask,
                        MixPrefix64(ExtractKmerPrefix64(flank.kmer, p_len)));
      }
    }
    use_bloom_ = true;
  }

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
            local_flanks.emplace_back(kmer, FlankInfo{ext_seq, ext_len, 0.0f});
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
            auto old_len = res.first->aux.ext_len;
            auto old_seq = res.first->aux.ext_seq;
            if (old_len < flank.aux.ext_len ||
                (old_len == flank.aux.ext_len && old_seq < flank.aux.ext_seq)) {
              hash_index_.erase(res.first);
              res = hash_index_.emplace(flank);
              assert(res.second);
            }
          }
        }
      }
    }
    ClearBloom();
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
    const bool bloom_enabled = use_bloom_;
    const bool use_bloom_prefetch =
        bloom_enabled && (bloom_words_ * sizeof(uint64_t) >= kPrefetchMinBytes);
    const unsigned kp1 = k_ + 1u;

    std::vector<CandHit> cand_hits;
    std::vector<uint8_t> kmer_exist;
    std::vector<float> kmer_mul;
    size_t num_aligned_reads = 0;

#pragma omp parallel for reduction(+ : num_aligned_reads) \
    private(cand_hits, kmer_exist, kmer_mul)
    for (unsigned seq_id = 0; seq_id < seq_pkg.seq_count(); ++seq_id) {
      auto seq_view = seq_pkg.GetSeqView(seq_id);
      size_t length = seq_view.length();
      if (length < k_ + step_ + 1) continue;

      auto raw_addr = seq_view.raw_address();
      const SeqPackage::TWord *raw_ptr = raw_addr.first;
      const unsigned raw_shift = raw_addr.second;

      if (bloom_enabled) {
        const bool matched =
            use_bloom_prefetch
                ? ScanReadWithBloomPrefetch(raw_ptr, raw_shift, length,
                                            cand_hits, kmer_exist, kmer_mul)
                : ScanReadWithBloomDirect(raw_ptr, raw_shift, length, cand_hits,
                                          kmer_exist, kmer_mul);
        if (!matched) continue;
      } else {
        auto base_at = [raw_ptr, raw_shift](unsigned idx) -> uint8_t {
          return static_cast<uint8_t>(
              SeqPackage::TVector::at(raw_ptr, raw_shift + idx));
        };

        bool any_match = false;
        Flank flank, rflank;
        kmer_exist.assign(length, 0);
        kmer_mul.assign(length, 0.0f);

        auto &kmer = flank.kmer;
        auto &rkmer = rflank.kmer;
        for (unsigned j = 0; j < kp1; ++j) {
          kmer.ShiftAppend(base_at(j), kp1);
        }
        rkmer = kmer;
        rkmer.ReverseComplement(kp1);

        ProbeSlot ring[kPrefetchDist];
        const unsigned total_pos = static_cast<unsigned>(length - k_);
        const unsigned warmup =
            std::min(static_cast<unsigned>(kPrefetchDist), total_pos);

        auto fill_slot = [&](unsigned pos) {
          if (pos > 0) {
            uint8_t c = base_at(pos + k_);
            kmer.ShiftAppend(c, kp1);
            rkmer.ShiftPreappend(3u ^ c, kp1);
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
            ApplyFwdMatch(raw_ptr, raw_shift, length, cur_pos, iter->aux,
                          kmer_exist, kmer_mul);
          }
          if ((iter = hash_index_.find(slot.rflank, slot.hr)) !=
              hash_index_.end()) {
            any_match = true;
            ApplyRevMatch(raw_ptr, raw_shift, cur_pos, iter->aux, kmer_exist,
                          kmer_mul);
          }
        };

        for (unsigned p = 0; p < warmup; ++p) fill_slot(p);
        for (unsigned p = warmup; p < total_pos; ++p) {
          consume_slot(p - warmup);
          fill_slot(p);
        }
        for (unsigned p = total_pos - warmup; p < total_pos; ++p) consume_slot(p);
        if (!any_match) continue;
      }

      for (unsigned j = 1; j + k_ + 1 <= length; ++j) {
        kmer_mul[j] += kmer_mul[j - 1];
      }

      bool success = false;
      typename CollectorType::kmer_type new_kmer, new_rkmer;

      for (unsigned accumulated_len = 0, j = 0, end_pos = 0; j + k_ < length;
           ++j) {
        accumulated_len = kmer_exist[j] ? accumulated_len + 1 : 0;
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
          float mul =
              (kmer_mul[j] - (j >= step_ + 1 ? kmer_mul[j - (step_ + 1)] : 0)) /
              (step_ + 1);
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
  unsigned prefix_len_{};
  std::vector<uint64_t> bloom_storage_;
#if defined(__linux__) && defined(MADV_HUGEPAGE)
  void *bloom_mmap_base_{nullptr};
  size_t bloom_mmap_size_{0};
#endif
  uint64_t *bloom_aligned_{nullptr};
  uint64_t bloom_words_{0};
  uint64_t bloom_mask_{0};
  bool use_bloom_{false};
};

#endif  // MEGAHIT_JUNCION_INDEX_H
