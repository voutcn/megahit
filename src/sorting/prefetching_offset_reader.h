#ifndef MEGAHIT_PREFETCHING_OFFSET_READER_H
#define MEGAHIT_PREFETCHING_OFFSET_READER_H

#include <array>
#include <cstdint>

/**
 * Reads offsets from an OffsetFetcher in batches, and prefetches the memory
 * needed to extract the substring at each offset.
 *
 * Offsets in a bucket point to random positions of the sequence package, so
 * without prefetching nearly every substring extraction stalls on cache misses.
 * The offsets are returned in exactly the same order as the underlying fetcher.
 *
 * @tparam Fetcher type of the underlying offset fetcher
 * @tparam Package type of the sequence package
 * @tparam Shift number of low bits of an offset that are not part of the
 * position in the package
 */
template <class Fetcher, class Package, unsigned Shift>
class PrefetchingOffsetReader {
 public:
  PrefetchingOffsetReader(Fetcher &fetcher, const Package &package)
      : fetcher_(fetcher), package_(package) {}

  bool HasNext() const { return index_ < size_ || fetcher_.HasNext(); }

  int64_t Next() {
    if (index_ == size_) {
      Refill();
    }
    return batch_[index_++];
  }

 private:
  void Refill() {
    index_ = size_ = 0;
    while (size_ < kBatchSize && fetcher_.HasNext()) {
      batch_[size_] = fetcher_.Next();
      package_.PrefetchBases(batch_[size_] >> Shift);
      ++size_;
    }
    // depends on data requested by the loop above
    for (unsigned i = 0; i < size_; ++i) {
      package_.PrefetchStartPos(batch_[i] >> Shift);
    }
  }

 private:
  static const unsigned kBatchSize = 64;
  Fetcher &fetcher_;
  const Package &package_;
  std::array<int64_t, kBatchSize> batch_;
  unsigned index_{0};
  unsigned size_{0};
};

#endif  // MEGAHIT_PREFETCHING_OFFSET_READER_H
