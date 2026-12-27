//
// Created by vout on 11/21/18.
//

#include "contig_output.h"
#include <cassert>
#include <vector>
#include "definitions.h"
#include "unitig_graph.h"

namespace {

inline char Complement(char c) {
  if (c >= 0 && c < 4) {
    return 3 - c;
  }
  switch (c) {
    case 'A':
      return 'T';
    case 'C':
      return 'G';
    case 'G':
      return 'C';
    case 'T':
      return 'A';
    default:
      assert(false);
  }
  return 0;
}

inline void ReverseComplement(std::string &s) {
  int i, j;
  for (i = 0, j = s.length() - 1; i < j; ++i, --j) {
    std::swap(s[i], s[j]);
    s[i] = Complement(s[i]);
    s[j] = Complement(s[j]);
  }
  if (i == j) {
    s[i] = Complement(s[i]);
  }
}

void FoldPalindrome(std::string &s, unsigned kmer_k, bool is_loop) {
  if (is_loop) {
    for (unsigned i = 1; i + kmer_k <= s.length(); ++i) {
      std::string rc = s.substr(i, kmer_k);
      ReverseComplement(rc);
      if (rc == s.substr(i - 1, kmer_k)) {
        assert(i <= s.length() / 2);
        s = s.substr(i, s.length() / 2);
        break;
      }
    }
  } else {
    int num_edges = s.length() - kmer_k;
    assert(num_edges % 2 == 1);
    s.resize((num_edges - 1) / 2 + kmer_k + 1);
  }
}

}  // namespace

void OutputContigs(UnitigGraph &graph, ContigWriter *contig_writer,
                   ContigWriter *final_contig_writer, bool change_only,
                   uint32_t min_standalone) {
  assert(!(change_only && final_contig_writer != nullptr));  // if output
                                                             // changed contigs,
                                                             // must not output
                                                             // final contigs
  struct Record {
    std::string sequence;
    ContigWriter *writer{nullptr};
    int flag{0};
    double multi{0.0};
  };
  constexpr UnitigGraph::size_type kOutputBlockSize = 1024;
  for (UnitigGraph::size_type first = 0; first < graph.size();
       first += kOutputBlockSize) {
    const auto last = std::min(first + kOutputBlockSize, graph.size());
    std::vector<Record> records(last - first);

#pragma omp parallel for
    for (UnitigGraph::size_type i = first; i < last; ++i) {
      auto adapter = graph.MakeVertexAdapter(i);
      if (change_only && !adapter.IsChanged()) {
        continue;
      }
      auto &record = records[i - first];
      record.multi = change_only ? 1
                                 : std::min(static_cast<double>(kMaxMul),
                                            adapter.GetAvgDepth());
      record.sequence = graph.VertexToDNAString(adapter);

      if (adapter.IsLoop()) {
        record.flag = contig_flag::kLoop | contig_flag::kStandalone;
        record.writer = contig_writer;

        if (adapter.IsPalindrome()) {
          FoldPalindrome(record.sequence, graph.k(), adapter.IsLoop());
          record.flag = contig_flag::kStandalone;
        }

        if (final_contig_writer != nullptr) {
          if (record.sequence.length() < min_standalone) {
            record.writer = nullptr;
            continue;
          } else {
            record.writer = final_contig_writer;
          }
        }
      } else {
        record.writer = contig_writer;

        if (adapter.IsStandalone() ||
            (graph.InDegree(adapter) == 0 && graph.OutDegree(adapter) == 0)) {
          if (adapter.IsPalindrome()) {
            FoldPalindrome(record.sequence, graph.k(), adapter.IsLoop());
          }
          record.flag = contig_flag::kStandalone;
          if (final_contig_writer != nullptr) {
            if (record.sequence.length() < min_standalone) {
              record.writer = nullptr;
              continue;
            } else {
              record.writer = final_contig_writer;
            }
          }
        }
      }
    }

    for (UnitigGraph::size_type i = first; i < last; ++i) {
      auto &record = records[i - first];
      if (record.writer != nullptr) {
        record.writer->WriteContig(record.sequence, graph.k(), i, record.flag,
                                   record.multi);
      }
    }
  }
}
