/**
 * @file contig_info.h
 * @brief ContigInfo Class.
 * @author Yu Peng (ypeng@cs.hku.hk)
 * @version 1.0.0
 * @date 2011-08-26
 */

#ifndef __GRAPH_CONTIG_INFO_H_

#define __GRAPH_CONTIG_INFO_H_

#include "bit_edges.h"

#include <algorithm>
#include <deque>
#include <vector>
#include <istream>
#include <ostream>
#include <string>

class ContigBuilder;

/**
 * @brief It is used to store information of contigs, like k-mer counts,
 * in-edges,
 * out-edges, etc.
 */
class ContigInfo {
  friend class ContigBuilder;

 public:
  ContigInfo() {
    kmer_count_ = 0;
    kmer_size_ = 0;
  }

  ContigInfo(const ContigInfo &contig_info) {
    in_edges_ = contig_info.in_edges_;
    out_edges_ = contig_info.out_edges_;
    kmer_count_ = contig_info.kmer_count_;
    kmer_size_ = contig_info.kmer_size_;
  }

  const ContigInfo &operator=(const ContigInfo &contig_info) {
    in_edges_ = contig_info.in_edges_;
    out_edges_ = contig_info.out_edges_;
    kmer_count_ = contig_info.kmer_count_;
    kmer_size_ = contig_info.kmer_size_;
    return *this;
  }

  const ContigInfo &ReverseComplement() {
    std::swap(in_edges_, out_edges_);
    return *this;
  }

  BitEdges &in_edges() { return in_edges_; }
  const BitEdges &in_edges() const { return in_edges_; }

  BitEdges &out_edges() { return out_edges_; }
  const BitEdges &out_edges() const { return out_edges_; }

  uint32_t kmer_size() const { return kmer_size_; }
  void set_kmer_size(uint32_t kmer_size) { kmer_size_ = kmer_size; }

  uint32_t kmer_count() const { return kmer_count_; }
  void set_kmer_count(uint32_t kmer_count) { kmer_count_ = kmer_count; }

  void swap(ContigInfo &contig_info) {
    if (this != &contig_info) {
      std::swap(in_edges_, contig_info.in_edges_);
      std::swap(out_edges_, contig_info.out_edges_);
      std::swap(kmer_size_, contig_info.kmer_size_);
      std::swap(kmer_count_, contig_info.kmer_count_);
    }
  }

  void clear() {
    in_edges_ = 0;
    out_edges_ = 0;
    kmer_size_ = 0;
    kmer_count_ = 0;
  }

 private:
  BitEdges in_edges_;
  BitEdges out_edges_;
  uint16_t kmer_size_;
  uint32_t kmer_count_;
};

namespace std {
template <>
inline void swap(ContigInfo &x, ContigInfo &y) {
  x.swap(y);
}
}  // namespace std

#endif
