/**
 * @file hash_graph.h
 * @brief HashGraph Class.
 * @author Yu Peng (ypeng@cs.hku.hk)
 * @version 1.0.0
 * @date 2011-08-05
 */

#ifndef __GRAPH_HASH_GRAPH_H_

#define __GRAPH_HASH_GRAPH_H_

#include <deque>
#include <istream>
#include <ostream>

#include "bit_operation.h"
#include "idba/contig_info.h"
#include "idba/hash_graph_vertex.h"
#include "idba/hash_table.h"
#include "idba/kmer.h"
#include "idba/sequence.h"
#include "utils/histgram.h"

class IdbaKmer;
class Sequence;

/**
 * @brief It is a hash table based de Bruijn graph implementation.
 */
class HashGraph {
 public:
  typedef HashTableST<HashGraphVertex, IdbaKmer> vertex_table_type;

  explicit HashGraph(uint32_t kmer_size = 0) { set_kmer_size(kmer_size); }
  ~HashGraph() {}

  /**
   * @param rev_comp the reverse complement of kmer
   */
  HashGraphVertexAdaptor FindVertexAdaptor(const IdbaKmer &kmer,
                                           const IdbaKmer &rev_comp) {
    const bool is_reverse = rev_comp < kmer;
    auto p = vertex_table_.find(is_reverse ? rev_comp : kmer);
    return ((p != vertex_table_.end()) ? HashGraphVertexAdaptor(&*p, is_reverse)
                                       : HashGraphVertexAdaptor(NULL));
  }

  int64_t InsertKmers(const Sequence &seq);
  int64_t InsertUncountKmers(const Sequence &seq);

  void ClearStatus() {
    ClearStatusFunc func;
    vertex_table_.for_each(func);
  }

  int64_t Assemble(std::deque<Sequence> &contigs,
                   std::deque<ContigInfo> &contig_infos);

  void reserve(uint64_t capacity) { vertex_table_.reserve(capacity); }

  uint32_t kmer_size() const { return kmer_size_; }
  void set_kmer_size(uint32_t kmer_size) { kmer_size_ = kmer_size; }

  Histgram<int, NullMutex> coverage_histgram() {
    CoverageHistgramFunc func;
    vertex_table_.for_each(func);
    return func.histgram();
  }

  void swap(HashGraph &hash_graph) {
    if (this != &hash_graph) {
      vertex_table_.swap(hash_graph.vertex_table_);
      std::swap(kmer_size_, hash_graph.kmer_size_);
    }
  }

  uint64_t num_vertices() const { return vertex_table_.size(); }
  void clear() { vertex_table_.clear(); }

 private:
#if __cplusplus >= 201103L
  HashGraph(const HashGraph &) = delete;
  const HashGraph &operator=(const HashGraph &) = delete;
#else
  HashGraph(const HashGraph &);
  const HashGraph &operator=(const HashGraph &);
#endif

  class ClearStatusFunc {
   public:
    ClearStatusFunc() {}

    void operator()(HashGraphVertex &vertex) { vertex.status().clear(); }
  };

  class AssembleFunc {
   public:
    AssembleFunc(HashGraph *hash_graph) : hash_graph_(hash_graph) {}
    ~AssembleFunc() {}

    void operator()(HashGraphVertex &vertex);

    std::deque<Sequence> &contigs() { return contigs_; }
    std::deque<ContigInfo> &contig_infos() { return contig_infos_; }

   private:
    HashGraph *hash_graph_;
    std::deque<Sequence> contigs_;
    std::deque<ContigInfo> contig_infos_;
  };

  class CoverageHistgramFunc {
   public:
    void operator()(HashGraphVertex &vertex) {
      histgram_.insert(vertex.count());
    }

    const Histgram<int, NullMutex> &histgram() { return histgram_; }

   private:
    Histgram<int, NullMutex> histgram_;
  };

  vertex_table_type vertex_table_;
  uint32_t kmer_size_;
};

namespace std {
inline void swap(HashGraph &x, HashGraph &y) { x.swap(y); }
}  // namespace std

#endif
