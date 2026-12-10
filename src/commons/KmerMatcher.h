#ifndef METABULI_KMERMATCHER_H
#define METABULI_KMERMATCHER_H
#include "BitManipulateMacros.h"
#include "FileUtil.h"
#include "LocalParameters.h"
#include "Match.h"
#include "Mmap.h"
#include "TaxonomyWrapper.h"
#include "common.h"
#include "unordered_map"
#include "DeltaIdxReader.h"
#include "MetamerPattern.h"

#include <string>
#include <vector>
#include <unistd.h>
#include <cstdint>
#include <algorithm>

using namespace std;

struct QueryKmerSplit {
  QueryKmerSplit(size_t start, size_t end, 
                 const DiffIdxSplit &diffIdxSplit)
      : start(start), end(end), diffIdxSplit(diffIdxSplit) {}
  size_t start; // start idx in query k-mer list
  size_t end;   // end idx in query k-mer list
  DiffIdxSplit diffIdxSplit; // index in target k-mer list from where the
                             // search begins.

  void print() {
    std::cout << start << "\t" << end << "\t" << diffIdxSplit.ADkmer << "\t"
              << diffIdxSplit.diffIdxOffset << "\t"
              << diffIdxSplit.infoIdxOffset << std::endl;
  }
};

class KmerMatcher {
protected:
  const LocalParameters &par;
  TaxonomyWrapper *taxonomy = nullptr;
  const MetamerPattern *metamerPattern = nullptr;
  int kmerFormat;
  int kmerLen;
  
  size_t threads;
  std::string dbDir;
  //   MmapedData<DiffIdxSplit> diffIdxSplits;
  uint64_t DNA_MASK; // ignore DNA encoding
  uint64_t AA_MASK;  // ignore AA encoding
  // uint64_t MARKER;
  int bitsForCodon = 3;
  uint8_t hammingMargin;
  size_t totalMatchCnt;
  size_t lastMatchCnt = 0;

  unordered_map<TaxID, TaxID> taxId2speciesId;
  // unordered_map<TaxID, TaxID> taxId2genusId;

  inline size_t AminoAcidPart(size_t kmer) const {
    if (kmerFormat == 3 || kmerFormat == 4) {
        return kmer;
    }
    return kmer & DNA_MASK;
  }
  
  void filterCandidates(
    Kmer qKmer,
    const std::vector<Kmer> &candidates,
    std::vector<Match> &filteredMatches,
    std::vector<uint8_t> & hammings
  );

  void filterCandidates(
    Kmer qKmer,
    const std::vector<Kmer> &candidates,
    std::vector<MatchWithPos> &filteredMatches,
    std::vector<uint8_t> & hammings
  );

  void loadTaxIdList();

  // Fill taxId2speciesId/taxId2genusId from one taxID_list file (IDs are
  // internal; entries accumulate across calls, which is what multi-sub-DB
  // search needs since all lists share one numbering).
  void addTaxIdList(const std::string & fileName);

  // Load <dir>/taxID_list of every selected sub-DB.
  void loadTaxIdLists(const std::vector<std::string> & dbDirs);

  std::vector<QueryKmerSplit> makeQueryKmerSplits(
    const Buffer<Kmer> * queryKmerBuffer,
    const string & dbDir);
 

public:
  KmerMatcher(const LocalParameters &par, int kmerFormat);

  KmerMatcher(const LocalParameters &par,
    TaxonomyWrapper *taxonomy,
    const MetamerPattern *metamerPattern,
    const std::vector<std::string> &taxIdListDirs = std::vector<std::string>());

  virtual ~KmerMatcher();
  
  bool matchKmers(const Buffer<Kmer> *queryKmerBuffer,
                  Buffer<Match> *matchBuffer,
                  const string &db);

  bool matchKmersWithPos(const Buffer<Kmer> *queryKmerBuffer,
                  Buffer<MatchWithPos> *matchBuffer,
                  const string &db);

  bool matchKmers_AA(const Buffer<Kmer> *queryKmerBuffer,
                     Buffer<Match_AA> *matchBuffer,
                     const string &db);

  void sortMatches(Buffer<Match> *matchBuffer);

  static size_t countQueryKmerBlanks(const Buffer<Kmer> *qKmers);

  static size_t countQueryKmers(const Buffer<Kmer> *qKmers) {
    return qKmers->startIndexOfReserve - countQueryKmerBlanks(qKmers);
  }

  // Getters
  size_t getTotalMatchCnt() const { return totalMatchCnt; }
  size_t getLastMatchCnt() const { return lastMatchCnt; }

  unordered_map<TaxID, TaxID> &getTaxId2SpeciesId() {
    return taxId2speciesId;
  }
};

#endif // METABULI_KMERMATCHER_H