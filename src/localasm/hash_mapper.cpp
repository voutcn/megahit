//
// Created by vout on 7/10/19.
//

#include "hash_mapper.h"
#include <omp.h>
#include <algorithm>
#include <vector>
#include "sequence/io/contig/contig_reader.h"
#include "utils/utils.h"

namespace {

inline uint64_t EncodeContigOffset(uint32_t contig_id, uint32_t contig_offset,
                                   uint8_t strand) {
  return (uint64_t(contig_id) << 32) | (contig_offset << 1) | strand;
}

inline void DecodeContigOffset(uint64_t code, uint32_t &contig_id,
                               uint32_t &contig_offset, uint8_t &strand) {
  contig_id = code >> 32;
  contig_offset = (code & 0xFFFFFFFFULL) >> 1;
  strand = code & 1ULL;
}

inline uint32_t GetWord(const uint32_t *first_word, uint32_t first_shift,
                        int from, int len, bool strand) {
  int from_word_idx = (first_shift + from) / 16;
  int from_word_shift = (first_shift + from) % 16;
  uint32_t ret = *(first_word + from_word_idx) << from_word_shift * 2;
  assert(len <= 16);

  if (16 - from_word_shift < len) {
    ret |= *(first_word + from_word_idx + 1) >> (16 - from_word_shift) * 2;
  }

  if (len < 16) {
    ret >>= (16 - len) * 2;
    ret <<= (16 - len) * 2;
  }

  if (strand == 1) {
    ret = kmlib::bit::ReverseComplement<2>(ret);
    ret <<= (16 - len) * 2;
  }

  return ret;
}

/** The two strands of a seed, updated base by base */
class RollingSeed {
 public:
  explicit RollingSeed(unsigned k)
      : mask_(~uint64_t{0} >> (64 - 2 * k)), top_shift_(2 * (k - 1)) {}

  void Append(uint8_t base) {
    forward_ = ((forward_ << 2) | base) & mask_;
    reverse_ = (reverse_ >> 2) | (uint64_t(3 - base) << top_shift_);
  }

  /** @return 0 if the forward strand is the canonical one */
  uint8_t strand() const { return forward_ <= reverse_ ? 0 : 1; }
  uint64_t canonical() const { return std::min(forward_, reverse_); }

 private:
  uint64_t mask_;
  unsigned top_shift_;
  uint64_t forward_{0};
  uint64_t reverse_{0};
};

inline int Mismatch(uint32_t x, uint32_t y) {
  x ^= y;
  x |= x >> 1;
  x &= 0x55555555U;
  return kmlib::bit::Popcount(x);
}

}  // namespace

void HashMapper::LoadAndBuild(const std::string &contig_file, int32_t min_len,
                              int32_t seed_kmer_size, int32_t sparsity) {
  seed_kmer_size_ = seed_kmer_size;
  ContigReader reader(contig_file);
  reader.SetMinLen(min_len)->SetDiscardFlag(contig_flag::kLoop);
  auto sizes = reader.GetNumContigsAndBases();
  refseq_.Clear();
  refseq_.ReserveSequences(sizes.first);
  refseq_.ReserveBases(sizes.second);
  bool contig_reverse = false;
  reader.ReadAll(&refseq_, contig_reverse);

  size_t sz = refseq_.seq_count();
  size_t n_kmers = 0;

#pragma omp parallel for reduction(+ : n_kmers)
  for (size_t i = 0; i < sz; ++i) {
    int len = refseq_.GetSeqView(i).length();
    if (len >= seed_kmer_size) {
      n_kmers += (len - seed_kmer_size + sparsity) / sparsity;
    }
  }

  index_.reserve(n_kmers);

  struct SeedEntry {
    TSeed seed;
    uint64_t offset;
  };
  const int num_threads = omp_get_max_threads();
  std::vector<std::vector<SeedEntry>> thread_entries(num_threads);
  static const size_t kMaxChunkContigs = 65536;
  static const size_t kMaxChunkKmers = 1u << 20;

  for (size_t chunk_begin = 0; chunk_begin < sz;) {
    size_t chunk_end = chunk_begin;
    size_t chunk_kmers = 0;
    while (chunk_end < sz && (chunk_end - chunk_begin) < kMaxChunkContigs) {
      int len = refseq_.GetSeqView(chunk_end).length();
      size_t cnt = len >= seed_kmer_size
                       ? static_cast<size_t>((len - seed_kmer_size + sparsity) /
                                             sparsity)
                       : 0;
      if (chunk_end > chunk_begin && chunk_kmers + cnt > kMaxChunkKmers) {
        break;
      }
      chunk_kmers += cnt;
      ++chunk_end;
    }

#pragma omp parallel
    {
      int tid = omp_get_thread_num();
      auto &local_entries = thread_entries[tid];
      local_entries.clear();
#pragma omp for schedule(static)
      for (size_t i = chunk_begin; i < chunk_end; ++i) {
        auto contig_view = refseq_.GetSeqView(i);
        RollingSeed seed(seed_kmer_size);
        for (int j = 0, next = 0, len = contig_view.length(); j < len; ++j) {
          seed.Append(contig_view.base_at(j));
          const int begin = j - seed_kmer_size + 1;
          if (begin == next) {
            auto offset =
                EncodeContigOffset(contig_view.id(), begin, seed.strand());
            local_entries.push_back(SeedEntry{seed.canonical(), offset});
            next += sparsity;
          }
        }
      }
    }

    for (int t = 0; t < num_threads; ++t) {
      for (const auto &entry : thread_entries[t]) {
        auto res = index_.emplace(entry.seed, entry.offset);
        if (!res.second) {
          res.first->second |= 1ULL << 63;
        }
      }
      thread_entries[t].clear();
    }

    chunk_begin = chunk_end;
  }

  xinfo("Number of contigs: {}, index size: {}\n", refseq_.seq_count(),
        index_.size());
}

int32_t HashMapper::Match(const SeqPackage::SeqView &seq_view, int query_from,
                          int query_to, size_t contig_id, int ref_from,
                          int ref_to, bool strand) const {
  auto query_ptr_and_offset = seq_view.raw_address();
  const uint32_t *query_first_word = query_ptr_and_offset.first;
  int query_shift = query_ptr_and_offset.second;

  auto contig_view = refseq_.GetSeqView(contig_id);
  auto ref_ptr_and_offset = contig_view.raw_address();
  const uint32_t *ref_first_word = ref_ptr_and_offset.first;
  int ref_shift = ref_ptr_and_offset.second;

  int match_len = query_to - query_from + 1;
  int threshold = lround(similarity_ * match_len);

  for (int i = query_from; i <= query_to; i += 16) {
    int len = std::min(16, query_to - i + 1);
    uint32_t qw = GetWord(query_first_word, query_shift, i, len, 0);
    int ref_i = strand == 0 ? ref_from + i - query_from
                            : ref_to - (i + len - 1 - query_from);
    uint32_t rw = GetWord(ref_first_word, ref_shift, ref_i, len, strand);

    match_len -= Mismatch(qw, rw);

    if (match_len < threshold) {
      return 0;
    }
  }

  return match_len;
}

MappingRecord HashMapper::TryMap(const SeqPackage::SeqView &seq_view) const {
  MappingRecord bad_record;
  bad_record.valid = false;

  int len = seq_view.length();
  if (len < seed_kmer_size_ || len < 50 || index_.empty())
    return bad_record;  // too short reads not reliable or empty index

  // small vector optimization
  static const int kArraySize = 3;
  std::array<MappingRecord, kArraySize> mapping_records;
  int n_mapping_records = 0;
  std::unique_ptr<std::vector<MappingRecord>> v_mapping_records;

  auto ptr_and_offset = seq_view.raw_address();
  const uint32_t *seq_ptr = ptr_and_offset.first;
  const unsigned seq_shift = ptr_and_offset.second;
  RollingSeed seed(seed_kmer_size_);
  for (int i = 0; i + 1 < seed_kmer_size_; ++i) {
    seed.Append(SeqPackage::TVector::at(seq_ptr, seq_shift + i));
  }

  static const int kPrefetchDist = 8;
  struct SeedSlot {
    TSeed seed;
    size_t hash;
    uint8_t strand;
    int pos;
  };
  SeedSlot ring[kPrefetchDist];
  const int total_seeds = len - seed_kmer_size_ + 1;
  const int warmup = std::min(kPrefetchDist, total_seeds);

  auto fill_slot = [&](int s_idx) {
    int i = seed_kmer_size_ - 1 + s_idx;
    seed.Append(SeqPackage::TVector::at(seq_ptr, seq_shift + i));
    SeedSlot &slot = ring[s_idx & (kPrefetchDist - 1)];
    slot.seed = seed.canonical();
    slot.hash = phmap::phmap_mix<sizeof(size_t)>()(SeedHash()(slot.seed));
    slot.strand = seed.strand();
    slot.pos = i;
    index_.prefetch_hash(slot.hash);
  };

  auto consume_slot = [&](int s_idx) {
    const SeedSlot &slot = ring[s_idx & (kPrefetchDist - 1)];
    auto iter = index_.find(slot.seed, slot.hash);

    if (iter == index_.end() || (iter->second >> 63) != 0) {
      return;
    }

    const int i = slot.pos;
    const uint8_t query_strand = slot.strand;

    uint32_t contig_id, contig_offset;
    uint8_t contig_strand;
    DecodeContigOffset(iter->second, contig_id, contig_offset, contig_strand);

    auto contig_view = refseq_.GetSeqView(contig_id);
    assert(contig_offset < contig_view.length());

    uint8_t mapping_strand = contig_strand ^ query_strand;
    int32_t contig_from = mapping_strand == 0
                              ? contig_offset - (i - seed_kmer_size_ + 1)
                              : contig_offset - (len - 1 - i);
    int32_t contig_to = mapping_strand == 0
                            ? contig_offset + seed_kmer_size_ - 1 + len - 1 - i
                            : contig_offset + i;
    contig_from = std::max(contig_from, 0);
    contig_to =
        std::min(static_cast<int32_t>(contig_view.length() - 1), contig_to);

    if (contig_to - contig_from + 1 < len &&
        contig_to - contig_from + 1 < min_mapped_len_) {
      return;  // clipped alignment is considered iff its length >=
      // min_mapped_len_
    }

    int32_t query_from = mapping_strand == 0 ? i - (seed_kmer_size_ - 1) -
                                                   (contig_offset - contig_from)
                                             : i - (contig_to - contig_offset);
    int32_t query_to = mapping_strand == 0 ? i - (seed_kmer_size_ - 1) +
                                                 (contig_to - contig_offset)
                                           : i + (contig_offset - contig_from);

    assert(query_from >= 0 &&
           static_cast<uint32_t>(query_from) < seq_view.length());
    assert(query_to >= 0 &&
           static_cast<uint32_t>(query_to) < seq_view.length());

    auto rec = MappingRecord{contig_id,  contig_from,
                             contig_to,  static_cast<uint64_t>(seq_view.id()),
                             query_from, query_to,
                             0,          mapping_strand,
                             true};
    auto end = mapping_records.begin() + n_mapping_records;
    if (std::find(mapping_records.begin(), end, rec) == end) {
      if (n_mapping_records < kArraySize) {
        mapping_records[n_mapping_records] = rec;
        n_mapping_records++;
      } else {
        if (v_mapping_records.get() == nullptr) {
          v_mapping_records.reset(new std::vector<MappingRecord>(1, rec));
        } else {
          v_mapping_records->push_back(rec);
        }
      }
    }
  };

  for (int s = 0; s < warmup; ++s) {
    fill_slot(s);
  }
  for (int s = warmup; s < total_seeds; ++s) {
    consume_slot(s - warmup);
    fill_slot(s);
  }
  for (int s = total_seeds - warmup; s < total_seeds; ++s) {
    consume_slot(s);
  }

  if (n_mapping_records == 0) {
    return bad_record;
  }

  MappingRecord *best = &bad_record;
  int32_t max_match = 0;

#define CHECK_BEST_UNIQ(rec)                                              \
  do {                                                                    \
    int32_t match_bases =                                                 \
        Match(seq_view, rec.query_from, rec.query_to, rec.contig_id,      \
              rec.contig_from, rec.contig_to, rec.strand);                \
    if (match_bases == max_match) {                                       \
      best = &bad_record;                                                 \
    } else if (match_bases > max_match) {                                 \
      max_match = match_bases;                                            \
      int32_t mismatch = rec.query_to - rec.query_from + 1 - match_bases; \
      rec.mismatch = mismatch;                                            \
      best = &rec;                                                        \
    }                                                                     \
  } while (0)

  if (v_mapping_records.get() != nullptr) {
    if (v_mapping_records->size() > 1) {
      std::sort(v_mapping_records->begin(), v_mapping_records->end());
      v_mapping_records->resize(
          std::unique(v_mapping_records->begin(), v_mapping_records->end()) -
          v_mapping_records->begin());
    }

    for (auto &rec : *v_mapping_records) {
      CHECK_BEST_UNIQ(rec);
    }
  }

  for (int i = 0; i < n_mapping_records; ++i) {
    auto &rec = mapping_records[i];
    CHECK_BEST_UNIQ(rec);
  }

#undef CHECK_BEST_UNIQ

  return *best;
}
