#include "Taxonomer.h"
#include "BitManipulateMacros.h"
#include "Match.h"
#include "NcbiTaxonomy.h"
#include "common.h"
#include "printBinary.h"
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <sys/types.h>
#include <unordered_map>

#ifdef OPENMP
#include <omp.h>
#endif

template <typename MatchType>
std::vector<uint8_t> Taxonomer<MatchType>::makePriorityTaxonLookup(
    const LocalParameters &par,
    TaxonomyWrapper *taxonomy)
{
    std::vector<uint8_t> lookup;
    if (par.priorityTaxa.empty()) {
        return lookup;
    }

    std::vector<std::string> taxaStr = Util::split(par.priorityTaxa, ",");
    lookup.assign(static_cast<size_t>(taxonomy->getMaxTaxID()) + 1, 0);
    const std::unordered_map<TaxID, std::vector<TaxID>> parentToChildren = taxonomy->getParentToChildren();
    std::vector<TaxID> stack;

    for (const std::string &taxIdStr : taxaStr) {
        if (taxIdStr.empty()) {
            std::cerr << "Error: Empty tax ID in --priority-taxid." << std::endl;
            EXIT(EXIT_FAILURE);
        }

        errno = 0;
        char *parseEnd = nullptr;
        const long long parsedTaxId = std::strtoll(taxIdStr.c_str(), &parseEnd, 10);
        if (errno == ERANGE
            || parseEnd == taxIdStr.c_str()
            || *parseEnd != '\0'
            || parsedTaxId < 0
            || parsedTaxId > std::numeric_limits<TaxID>::max()) {
            std::cerr << "Error: Invalid tax ID in --priority-taxid: " << taxIdStr << std::endl;
            EXIT(EXIT_FAILURE);
        }
        TaxID externalTaxId = static_cast<TaxID>(parsedTaxId);

        TaxID taxId = taxonomy->getInternalTaxID(externalTaxId);
        if (taxId < 0
            || static_cast<size_t>(taxId) >= lookup.size()
            || !taxonomy->nodeExists(taxId)) {
            std::cerr << "Error: Tax ID " << externalTaxId << " in --priority-taxid was not found in the taxonomy database." << std::endl;
            EXIT(EXIT_FAILURE);
        }

        stack.push_back(taxId);
        lookup[taxId] = 1;
        while (!stack.empty()) {
            TaxID currentTaxId = stack.back();
            stack.pop_back();

            auto it = parentToChildren.find(currentTaxId);
            if (it == parentToChildren.end()) {
                continue;
            }

            for (TaxID childTaxId : it->second) {
                if (childTaxId >= 0
                    && static_cast<size_t>(childTaxId) < lookup.size()
                    && lookup[childTaxId] == 0) {
                    lookup[childTaxId] = 1;
                    stack.push_back(childTaxId);
                }
            }
        }
    }

    return lookup;
}

template <typename MatchType>
Taxonomer<MatchType>::Taxonomer(
    const LocalParameters &par,
    TaxonomyWrapper *taxonomy,
    const MetamerPattern *metamerPattern,
    const std::vector<uint8_t> *priorityTaxonLookup) :
    par(par), 
    taxonomy(taxonomy), 
    metamerPattern(metamerPattern), 
    kmerLen(metamerPattern->kmerLen), 
    windowSize(metamerPattern->windowSize),
    windowMask((1U << windowSize) - 1)
{
    // Parameters
    eukaryotaTaxId = taxonomy->getEukaryotaTaxID();


    dnaShift = 3;
    maxCodonShift = 1; // 1 by default when NO sycmer AND NO spacing
    if (par.syncmer && (kmerLen != windowSize)) {
        // Both syncmer AND spacing
        maxCodonShift = getFirstOneAfterFirstZero(metamerPattern->spaceMask) * 2;
        dnaShift = (kmerLen - par.smerLen) * 3;
        bitPerCodon = (static_cast<const SpacedPattern*>(metamerPattern))->bitPerCodon;
        bitPerAA = (static_cast<const SpacedPattern*>(metamerPattern))->bitPerAA;
    } else if (par.syncmer && (kmerLen == windowSize)) {
        // Only syncmer
        maxCodonShift = (kmerLen - par.smerLen);
        dnaShift = maxCodonShift * 3;
    } else if (kmerLen != windowSize) {
        // Only spacing
        maxCodonShift = getFirstOneAfterFirstZero(metamerPattern->spaceMask);
        bitPerCodon = (static_cast<const SpacedPattern*>(metamerPattern))->bitPerCodon;
        bitPerAA = (static_cast<const SpacedPattern*>(metamerPattern))->bitPerAA;
    }

    if (par.maxShift != 1) {
        maxCodonShift = par.maxShift;
        dnaShift = maxCodonShift * 3;
    }

    if (par.minAaMatch == kmerLen) {
        minKmerMatchNum = 1;
    } else {
        minKmerMatchNum = 2;
    }

    if (par.seqMode == 1 || par.seqMode == 2) {
        denominator = 100;
    } else {
        denominator = 1000;
    }
    longReadMode = (par.seqMode == 3);

    // chooseBestTaxon
    taxCnt.reserve(4096);

    // getBestSpeciesMatches
    matchPaths.reserve(4096);
    combinedMatchPaths.reserve(4096);
    maxSpecies.reserve(4096);
    sp2score.reserve(4096);
    tiedIndices.reserve(4096);
    tempPrioritySpecies.reserve(4096);
    tempPriorityIndices.reserve(4096);

    // lowerRankClassification
    cladeCnt.reserve(4096);

    // filterRedundantMatches
    arraySize_filterRedundantMatches = 4096;
    bestMatchForQuotient = new const MatchType*[arraySize_filterRedundantMatches]();
    bestMatchTaxIdForQuotient = new TaxID[arraySize_filterRedundantMatches]();
    minHammingForQuotient = new uint8_t[arraySize_filterRedundantMatches]();
    touchedQuotients.reserve(4096);

    // Output
    taxCounts.reserve(4096);

    if (par.maxEValue > 0) {
        logMaxEValue = std::log(par.maxEValue);
        useEvalueFilter = true;
    } else {
        useEvalueFilter = false;
    }

    if (priorityTaxonLookup != nullptr) {
        this->priorityTaxonLookup = priorityTaxonLookup;
    } else {
        ownedPriorityTaxonLookup = makePriorityTaxonLookup(par, taxonomy);
        this->priorityTaxonLookup = &ownedPriorityTaxonLookup;
    }
}

template <typename MatchType>
Taxonomer<MatchType>::~Taxonomer() {
    delete[] bestMatchForQuotient;
    delete[] bestMatchTaxIdForQuotient;
    delete[] minHammingForQuotient;
    delete evaluer;
}

template <typename MatchType>
void Taxonomer<MatchType>::chooseBestTaxonFromCandidates(
    const CandidateDBEntry &candidateEntry,
    Query &query)
{
    query = Query(static_cast<int>(candidateEntry.queryLength), 0, candidateEntry.queryName);
    query.speciesCandidates = candidateEntry.candidates;
    query.topSpeciesId = 0;

    if (candidateEntry.candidates.empty()) {
        query.classification = 0;
        query.idScore = 0.0f;
        query.subScore = 0.0f;
        query.eValue = 1.0f;
        return;
    }

    MatchScore bestSpScore;
    size_t bestCandidateIdx = candidateEntry.candidates.size();
    size_t meaningfulSpecies = 0;
    for (size_t i = 0; i < candidateEntry.candidates.size(); ++i) {
        const SpeciesCandidate &candidate = candidateEntry.candidates[i];
        MatchScore score(candidate.idScore, candidate.subScore);
        score.logE = candidate.logE;
        if (score.idScore < par.minScore || (useEvalueFilter && score.logE > logMaxEValue)) {
            continue;
        }

        if (score.idScore > 0.0f) {
            meaningfulSpecies++;
        }
        if (score.isLargerThan(bestSpScore, par.scoreMode)) {
            bestSpScore = score;
            bestCandidateIdx = i;
        }
    }

    if (meaningfulSpecies == 0 || bestCandidateIdx == candidateEntry.candidates.size()) {
        query.classification = 0;
        query.idScore = 0.0f;
        query.subScore = 0.0f;
        query.eValue = 1.0f;
        return;
    }

    maxSpecies.clear();
    tiedIndices.clear();

    const float myTieRatio = tieMarginFactor(bestSpScore.idScore, par.tieRatio);
    MatchScore tiedScore;
    for (size_t i = 0; i < candidateEntry.candidates.size(); ++i) {
        const SpeciesCandidate &candidate = candidateEntry.candidates[i];
        MatchScore score(candidate.idScore, candidate.subScore);
        score.logE = candidate.logE;
        if (score.idScore < par.minScore || (useEvalueFilter && score.logE > logMaxEValue)) {
            continue;
        }

        if (score.isLargerThan(bestSpScore * myTieRatio, par.scoreMode)) {
            maxSpecies.push_back(candidate.speciesId);
            tiedIndices.push_back(i);
            tiedScore += score;
        }
    }

    // Genuine sole winner: the tie set held exactly one species BEFORE any
    // priority/--exp-tiebreak restriction. A read whose mixed tie was resolved
    // to one species below is neither an LCA read nor a sole winner, and is
    // excluded from the breadth statistics.
    const bool soleTop = maxSpecies.size() == 1;

    const std::vector<uint8_t> &priorityLookup = *priorityTaxonLookup;
    if (maxSpecies.size() > 1 && !priorityLookup.empty()) {
        tempPrioritySpecies.clear();
        tempPriorityIndices.clear();
        MatchScore priorityScore;

        for (size_t i = 0; i < maxSpecies.size(); ++i) {
            TaxID speciesId = maxSpecies[i];
            if (speciesId >= 0
                && static_cast<size_t>(speciesId) < priorityLookup.size()
                && priorityLookup[speciesId] != 0) {
                tempPrioritySpecies.push_back(maxSpecies[i]);
                tempPriorityIndices.push_back(tiedIndices[i]);

                const SpeciesCandidate &candidate = candidateEntry.candidates[tiedIndices[i]];
                MatchScore score(candidate.idScore, candidate.subScore);
                score.logE = candidate.logE;
                priorityScore += score;
            }
        }

        if (!tempPrioritySpecies.empty()) {
            maxSpecies.assign(tempPrioritySpecies.begin(), tempPrioritySpecies.end());
            tiedIndices.assign(tempPriorityIndices.begin(), tempPriorityIndices.end());
            tiedScore = priorityScore;
        }
    }

    if (maxSpecies.size() > 1) {
        query.classification = taxonomy->LCA(maxSpecies)->taxId;
        query.idScore = tiedScore.idScore / maxSpecies.size();
        query.subScore = tiedScore.subScore / maxSpecies.size();
        query.eValue = std::exp(bestSpScore.logE);
        query.hammingDist = 0;
        query.topSpeciesId = query.classification;
        return;
    }

    if (maxSpecies.empty()) {
        query.classification = 0;
        query.idScore = 0.0f;
        query.subScore = 0.0f;
        query.eValue = 1.0f;
        return;
    }

    const SpeciesCandidate &selectedCandidate = candidateEntry.candidates[tiedIndices[0]];
    query.topSpeciesId = selectedCandidate.speciesId;
    query.idScore = selectedCandidate.idScore;
    query.subScore = selectedCandidate.subScore;
    query.eValue = std::exp(selectedCandidate.logE);
    query.hammingDist = 0;

    // Aggregate genome coverage for the winning species using its stored k-mer
    // positions (mirrors chooseBestTaxon's bin marking, giving classify-candidates
    // coverage parity with the position-aware classify path). Only the single
    // winner contributes; the LCA/empty branches above return without marking.
    if (par.storeKmerPos) {
        sp2totalReadLength[selectedCandidate.speciesId] += candidateEntry.queryLength;
        std::vector<uint8_t> &speciesBins = sp2coverage[selectedCandidate.speciesId];
        if (speciesBins.empty()) {
            speciesBins.resize(65536, 0);
        }
        uint8_t *bins = speciesBins.data();
        for (const uint16_t pos : selectedCandidate.kmerPositions) {
            if (bins[pos] < 255) {
                bins[pos]++;
            }
        }
        // Breadth: genuine sole winners only, one locus per read.
        if (soleTop) {
            const uint16_t locus = coverageLocus(selectedCandidate.kmerPositions);
            if (locus != 0) {
                sp2lociReads[selectedCandidate.speciesId] += 1;
                sp2breadthWindows[selectedCandidate.speciesId].set(locus >> 8);
            }
        }
    }

    // --exp-tiebreak: a read resolved to a species that failed the true-species
    // gate (a "relative") keeps the read but only at genus resolution: classify
    // it at the species' genus (nearest rank at or above genus if the lineage
    // has no genus node). Coverage/breadth marking above stays with the species
    // (same precedent as the --min-sp-score demotion below).
    if (par.expTieBreak && !priorityLookup.empty()) {
        const TaxID sp = selectedCandidate.speciesId;
        if (sp < 0 || static_cast<size_t>(sp) >= priorityLookup.size() || priorityLookup[sp] == 0) {
            const TaxID genusId = taxonomy->getTaxIdAtRank(sp, "genus");
            query.classification = genusId != 0 ? genusId : sp;
            return;
        }
    }

    taxCnt.clear();
    for (const auto &taxCount : selectedCandidate.taxCnt) {
        taxCnt[taxCount.first] = taxCount.second;
        query.taxCnt[taxCount.first] = static_cast<int>(taxCount.second);
    }

    // Same species-confidence gate as chooseBestTaxon: long reads (--seq-mode 3,
    // recorded in the candidate DB) use the span-normalized score. Pre-v4 records
    // have coveredSpan 0 and fall back to idScore.
    const float spConfidence = longReadMode
        ? spanNormalizedScore(selectedCandidate.idScore,
                              static_cast<int>(candidateEntry.queryLength),
                              static_cast<int>(selectedCandidate.coveredSpan))
        : selectedCandidate.idScore;
    if (spConfidence < par.minSpScore) {
        query.classification = taxonomy->taxonNode(
            taxonomy->getTaxIdAtRank(selectedCandidate.speciesId, "species"))->parentTaxId;
        return;
    }

    if (!par.em) {
        query.classification = lowerRankClassification(
            taxCnt,
            selectedCandidate.speciesId,
            static_cast<int>(candidateEntry.queryLength));
    } else {
        query.classification = selectedCandidate.speciesId;
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::chooseBestTaxon(
    uint32_t currentQuery,
    size_t offset,
    size_t end,
    const MatchType *matchList,
    vector<Query> & queryList) 
{
    // cout << "Current query: " << currentQuery << endl;
    // for (size_t i = offset; i < end+1; i ++) {
    //     matchList[i].printMatch();
    // }
    TaxonScore speciesScore;
    std::pair<size_t, size_t> bestSpeciesRange;
    speciesScore = getBestSpeciesMatches(bestSpeciesRange,
                                         matchList,
                                         end,
                                         offset,                        
                                         queryList[currentQuery]);
    
    // If there is no proper species for current query, it is un-classified.
    if (speciesScore.score.idScore == 0 || speciesScore.score.idScore < par.minScore) {
        queryList[currentQuery].classification = 0;
        queryList[currentQuery].idScore = speciesScore.score.idScore;
        queryList[currentQuery].eValue = std::exp(speciesScore.score.logE);
        queryList[currentQuery].hammingDist = speciesScore.hammingDist;
        return;
    }

    // If there are two or more good species level candidates, find the LCA.
    if (speciesScore.LCA) {
        queryList[currentQuery].classification = speciesScore.taxId;
        queryList[currentQuery].idScore = speciesScore.score.idScore;
        queryList[currentQuery].eValue = std::exp(speciesScore.score.logE);
        queryList[currentQuery].hammingDist = speciesScore.hammingDist;
        return;
    }

    // Filter redundant matches
    taxCnt.clear();
    filterRedundantMatches(matchList,
                           bestSpeciesRange,
                           taxCnt,
                           queryList[currentQuery].queryLength + queryList[currentQuery].queryLength2);
    for (auto & tax : taxCnt) {
      queryList[currentQuery].taxCnt[tax.first] = tax.second;    
    }    


    if (par.printLog) cout << "#" << currentQuery << " " << taxonomy->getOriginalTaxID(speciesScore.taxId) << endl;
    if constexpr (std::is_same<MatchType, MatchWithPos>::value) {
        sp2totalReadLength[speciesScore.taxId] += queryList[currentQuery].queryLength + queryList[currentQuery].queryLength2;
        auto & speciesBins = sp2coverage[speciesScore.taxId];
        if (speciesBins.empty()) { speciesBins.resize(65536, 0); }
        uint8_t * bins = speciesBins.data();
        breadthPositions.clear(); // read's positions for its one breadth locus
        for (size_t i = speciesScore.matchPathRange.first; i < speciesScore.matchPathRange.second; i ++) {
            const vector<const MatchType*> & currentChain = combinedMatchPaths[i].chain;
            for (size_t j = 0; j < currentChain.size(); j ++) {
                const uint16_t binId = currentChain[j]->posId;
                if (par.printLog) cout << binId << " ";
                if (bins[binId] < 255) {
                    bins[binId]++;
                }
                breadthPositions.push_back(binId);
            }
                if (par.printLog) cout << endl;
        }
        // Breadth: this path is only reached for a single winning species
        // (LCA reads returned above), one coverageLocus per read.
        if (!breadthPositions.empty()) {
            std::sort(breadthPositions.begin(), breadthPositions.end());
            breadthPositions.erase(
                std::unique(breadthPositions.begin(), breadthPositions.end()),
                breadthPositions.end());
            const uint16_t locus = coverageLocus(breadthPositions);
            if (locus != 0) {
                sp2lociReads[speciesScore.taxId] += 1;
                sp2breadthWindows[speciesScore.taxId].set(locus >> 8);
            }
        }
    }

    // if constexpr (std::is_same_v<MatchType, MatchWithPos>) {
    //     auto & speciesBins = sp2coverage[speciesScore.taxId];
    //     if (speciesBins.empty()) { speciesBins.resize(65536, 0); }
    //     uint8_t * bins = speciesBins.data();
    //     uint16_t minPos = 65535;
    //     for (size_t i = speciesScore.matchPathRange.first; i < speciesScore.matchPathRange.second; i ++) {
    //         // const vector<const MatchType*> & currentChain = combinedMatchPaths[i].chain;
    //         uint16_t currStartPos = combinedMatchPaths[i].startMatch->posId;
    //         if (currStartPos < minPos) {
    //             minPos = currStartPos;
    //         }
    //         // for (size_t j = 0; j < currentChain.size(); j ++) {
    //         //     const uint16_t binId = currentChain[j]->posId; 
    //         //     if (bins[binId] < 255) {
    //         //         bins[binId]++;
    //         //     }
    //         // }
    //     }
    //     bins[minPos]++;

    // }


    // If score is not enough, classify to the parent of the selected species.
    // Long reads (--seq-mode 3) gate on the span-normalized score: idScore is
    // normalized by the full read length, so read regions the database cannot
    // cover would otherwise demote confident partial matches.
    const float spConfidence = longReadMode
        ? spanNormalizedScore(speciesScore.score.idScore,
                              queryList[currentQuery].queryLength + queryList[currentQuery].queryLength2,
                              speciesScore.coveredSpan)
        : speciesScore.score.idScore;
    if (spConfidence < par.minSpScore) {
      queryList[currentQuery].classification = taxonomy->taxonNode(
              taxonomy->getTaxIdAtRank(speciesScore.taxId, "species"))->parentTaxId;
      queryList[currentQuery].idScore = speciesScore.score.idScore;
    //   queryList[currentQuery].subScore = speciesScore.score.subScore;
      queryList[currentQuery].eValue = std::exp(speciesScore.score.logE);
      queryList[currentQuery].hammingDist = speciesScore.hammingDist;
      return;
    }
    // Store classification results
    queryList[currentQuery].idScore = speciesScore.score.idScore;
    // queryList[currentQuery].subScore = speciesScore.score.subScore;
    queryList[currentQuery].eValue = std::exp(speciesScore.score.logE);
    queryList[currentQuery].hammingDist = speciesScore.hammingDist;

    if (!par.em) {
        queryList[currentQuery].classification
            = lowerRankClassification(
                taxCnt,
                speciesScore.taxId,
                queryList[currentQuery].queryLength + queryList[currentQuery].queryLength2);
    } else {
        queryList[currentQuery].classification = speciesScore.taxId;
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::collectSpeciesCandidates(
    uint32_t currentQuery,
    size_t offset,
    size_t end,
    const MatchType *matchList,
    vector<Query> & queryList)
{
    // Score every species (populates sp2score / combinedMatchPaths), then
    // materialize the top-N candidate list. We deliberately skip the rest of
    // chooseBestTaxon (redundant-match filtering, lower-rank classification, LCA
    // resolution) so this is a pure multi-mapping step.
    std::pair<size_t, size_t> bestSpeciesRange;
    getBestSpeciesMatches(bestSpeciesRange,
                          matchList,
                          end,
                          offset,
                          queryList[currentQuery]);
    buildSpeciesCandidates(matchList, queryList[currentQuery]);
}

template <typename MatchType>
void Taxonomer<MatchType>::buildSpeciesCandidates(
    const MatchType *matchList,
    Query & query)
{
    query.speciesCandidates.clear();
    if (par.topSpecies <= 0 || sp2score.empty()) {
        return;
    }

    const int queryLength = query.queryLength + query.queryLength2;

    // Rank the scored species best-first (ties broken by taxId for determinism).
    std::vector<size_t> candidateIndices(sp2score.size());
    std::iota(candidateIndices.begin(), candidateIndices.end(), 0);
    std::sort(candidateIndices.begin(), candidateIndices.end(),
              [this](size_t lhs, size_t rhs) {
                  const MatchScore &lhsScore = sp2score[lhs].score;
                  const MatchScore &rhsScore = sp2score[rhs].score;
                  if (lhsScore.isLargerThan(rhsScore, par.scoreMode)) {
                      return true;
                  }
                  if (rhsScore.isLargerThan(lhsScore, par.scoreMode)) {
                      return false;
                  }
                  return sp2score[lhs].taxId < sp2score[rhs].taxId;
              });

    const MatchScore &topScore = sp2score[candidateIndices[0]].score;
    const MatchScore tieThreshold = topScore * tieMarginFactor(topScore.idScore, par.tieRatio);
    size_t tieCnt = 1; // candidates are sorted best-first, so ties form a prefix
    while (tieCnt < candidateIndices.size()
           && sp2score[candidateIndices[tieCnt]].score.isLargerThan(tieThreshold, par.scoreMode)) {
        ++tieCnt;
    }
    size_t candidateLimit = std::min(candidateIndices.size(), tieCnt + static_cast<size_t>(par.topSpecies));
    // Relative score floor (--min-score-ratio): a below-tie candidate is stored
    // only while its idScore is at least this fraction of the top idScore. The
    // tie prefix is always kept; best-first order makes the floor a cut point.
    if (par.minScoreRatio > 0.0f) {
        const float scoreFloor = topScore.idScore * par.minScoreRatio;
        while (candidateLimit > tieCnt
               && sp2score[candidateIndices[candidateLimit - 1]].score.idScore < scoreFloor) {
            --candidateLimit;
        }
    }
    query.speciesCandidates.reserve(candidateLimit);
    for (size_t candidateIdx = 0; candidateIdx < candidateLimit; ++candidateIdx) {
        const SpeciesScoreCandidate &candidate = sp2score[candidateIndices[candidateIdx]];
        SpeciesCandidate storedCandidate;
        storedCandidate.speciesId = candidate.taxId;
        storedCandidate.idScore = candidate.score.idScore;
        storedCandidate.subScore = candidate.score.subScore;
        storedCandidate.logE = candidate.score.logE;
        storedCandidate.coveredSpan = candidate.coveredSpan > 0
            ? static_cast<uint32_t>(candidate.coveredSpan) : 0;

        taxCnt.clear();
        filterRedundantMatches(matchList, candidate.speciesRange, taxCnt, queryLength);
        storedCandidate.taxCnt.reserve(taxCnt.size());
        for (const auto &taxCount : taxCnt) {
            storedCandidate.taxCnt.emplace_back(taxCount.first, taxCount.second);
        }
        std::sort(storedCandidate.taxCnt.begin(), storedCandidate.taxCnt.end());

        // Record the unique genome bins (posId) this read touched for this
        // species (Option 2: one entry per bin per read, deduplicated). Only
        // possible when matches carry positions (MatchWithPos) and the DB
        // stores k-mer positions.
        if constexpr (std::is_same<MatchType, MatchWithPos>::value) {
            if (par.storeKmerPos) {
                std::vector<uint16_t> &positions = storedCandidate.kmerPositions;
                for (size_t p = candidate.matchPathRange.first; p < candidate.matchPathRange.second; ++p) {
                    for (const MatchType *m : combinedMatchPaths[p].chain) {
                        positions.push_back(m->posId);
                    }
                }
                std::sort(positions.begin(), positions.end());
                positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
            }
        }

        query.speciesCandidates.push_back(std::move(storedCandidate));
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::filterRedundantMatches(
    const MatchType *matchList,
    const std::pair<size_t, size_t> & bestSpeciesRange,
    unordered_map<TaxID, unsigned int> & taxCnt,
    int queryLength) 
{    
    // Determine the maximum quotient we need to handle
    size_t maxQuotient = (queryLength + 3) / dnaShift;
    
    ensureArraySize(maxQuotient + 1);
    touchedQuotients.clear();

    for (size_t i = bestSpeciesRange.first; i < bestSpeciesRange.second; i ++) {
        size_t currQuotient = matchList[i].qKmer.qInfo.pos / dnaShift;
        uint8_t hamming = metamerPattern->hammingDistSum(matchList[i].qKmer.value, matchList[i].tKmer.value);

        if (bestMatchForQuotient[currQuotient] == nullptr) {
            touchedQuotients.push_back(currQuotient);
            bestMatchForQuotient[currQuotient] = matchList + i;
            bestMatchTaxIdForQuotient[currQuotient] = matchList[i].tKmer.tInfo.taxId;
            minHammingForQuotient[currQuotient] = hamming;
        } else {
            if (hamming < minHammingForQuotient[currQuotient]) {
                bestMatchForQuotient[currQuotient] = matchList + i;
                bestMatchTaxIdForQuotient[currQuotient] = matchList[i].tKmer.tInfo.taxId;
                minHammingForQuotient[currQuotient] = hamming;
            } else if (hamming == minHammingForQuotient[currQuotient]) {
                bestMatchTaxIdForQuotient[currQuotient] = taxonomy->LCA(
                    bestMatchTaxIdForQuotient[currQuotient], matchList[i].tKmer.tInfo.taxId);
            }
        }
    }

    for (size_t quotient : touchedQuotients) {
        if (bestMatchTaxIdForQuotient[quotient] != 0) {
            taxCnt[bestMatchTaxIdForQuotient[quotient]]++;
        }
        bestMatchForQuotient[quotient] = nullptr;
        bestMatchTaxIdForQuotient[quotient] = 0;
        minHammingForQuotient[quotient] = std::numeric_limits<uint8_t>::max();
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::printSpeciesMatches(
    const MatchType *matchList,
    const std::pair<size_t, size_t> & bestSpeciesRange) 
{
    for (size_t i = bestSpeciesRange.first; i < bestSpeciesRange.second; i ++) {
        matchList[i].printMatch();
    }
}

template <typename MatchType>
TaxID Taxonomer<MatchType>::lowerRankClassification(const unordered_map<TaxID, unsigned int> & taxCnt, TaxID spTaxId, int queryLength) {
    int minSubSpeciesMatch = ((queryLength - 1)/denominator) + (kmerLen > 8) - (par.syncmer == 1);
    if (minSubSpeciesMatch < 0) {
        minSubSpeciesMatch = 0;
    }
    cladeCnt.clear();
    getSpeciesCladeCounts(taxCnt, cladeCnt, spTaxId);
    // Databases built when Metabuli still supported accession-level
    // classification contain one "accession"-rank taxon per sequence. The
    // feature was removed, so such nodes are always pruned; normal databases
    // have none and are unaffected.
    for (auto it = cladeCnt.begin(); it != cladeCnt.end(); it++) {
        TaxonNode const * taxon = taxonomy->taxonNode(it->first);
        if (strcmp(taxonomy->getString(taxon->rankIdx), "accession") == 0) {
            // Remove current node from its parent's children list
            cladeCnt[taxon->parentTaxId].children.erase(find(cladeCnt[taxon->parentTaxId].children.begin(),
                                                             cladeCnt[taxon->parentTaxId].children.end(),
                                                             it->first));
        }
    }
    return BFS(cladeCnt, spTaxId, minSubSpeciesMatch);
}

template <typename MatchType>
void Taxonomer<MatchType>::getSpeciesCladeCounts(const unordered_map<TaxID, unsigned int> &taxCnt,
                                                 unordered_map<TaxID, TaxonCounts> & cladeCount,
                                                 TaxID speciesTaxID) {
    for (auto it = taxCnt.begin(); it != taxCnt.end(); ++it) {
        TaxonNode const * taxon = taxonomy->taxonNode(it->first);
        cladeCount[taxon->taxId].taxCount = it->second;
        cladeCount[taxon->taxId].cladeCount += it->second;
        while (taxon->taxId != speciesTaxID) {
            if (find(cladeCount[taxon->parentTaxId].children.begin(),
                     cladeCount[taxon->parentTaxId].children.end(),
                     taxon->taxId) == cladeCount[taxon->parentTaxId].children.end()) {
                cladeCount[taxon->parentTaxId].children.push_back(taxon->taxId);
            }
            cladeCount[taxon->parentTaxId].cladeCount += it->second;
            taxon = taxonomy->taxonNode(taxon->parentTaxId);
        }
    }
}

template <typename MatchType>
TaxID Taxonomer<MatchType>::BFS(const unordered_map<TaxID, TaxonCounts> & cladeCnt, TaxID root, unsigned int maxCnt) {
    unsigned int maxCnt2 = maxCnt;
    if (cladeCnt.at(root).children.empty()) { // root is a leaf
        return root;
    }
    unsigned int currentCnt;
    vector<TaxID> bestChildren;
    for (auto it = cladeCnt.at(root).children.begin(); it != cladeCnt.at(root).children.end(); it++) {
        currentCnt = cladeCnt.at(*it).cladeCount;
        if (currentCnt > maxCnt) {
            bestChildren.clear();
            bestChildren.push_back(*it);
            maxCnt = currentCnt;
        } else if (currentCnt == maxCnt) {
            bestChildren.push_back(*it);
        }
    }
    if (bestChildren.size() == 1) {
        return BFS(cladeCnt, bestChildren[0], maxCnt2);
    } else {
        return root;
    }
}

template <typename MatchType>
TaxonScore Taxonomer<MatchType>::getBestSpeciesMatches(
    std::pair<size_t, size_t> & bestSpeciesRange,
    const MatchType *matchList,
    size_t end,
    size_t offset,
    Query & query) 
{
    matchPaths.clear();
    combinedMatchPaths.clear();
    pair<size_t, size_t> bestMatchPathRange;
    sp2score.clear();
    int queryLength = query.queryLength + query.queryLength2;
    if (par.printLog==1) {
        cout << "## " << query.name << " ##" << endl;
    }
    TaxonScore bestScore;
    MatchScore bestSpScore;
    size_t i = offset;
    size_t meaningfulSpecies = 0;
    if (par.printLog==1) {
        cout << "## " << query.name << " ##" << endl;
        for (size_t j = offset; j < end + 1; j++) {
            metamerPattern->printDNA(matchList[j].qKmer.value);
            cout << " " ;
            metamerPattern->printAA(matchList[j].qKmer.value);
            cout << " | " ;
            metamerPattern->printDNA(matchList[j].tKmer.value);
            cout << " " ;
            metamerPattern->printAA(matchList[j].tKmer.value);
            cout << " | " << taxonomy->getOriginalTaxID(matchList[j].tKmer.tInfo.taxId) << " " << taxonomy->getOriginalTaxID(matchList[j].tKmer.tInfo.speciesId) << " ";
            cout << (int) matchList[j].qKmer.qInfo.frame << " " << (int) matchList[j].qKmer.qInfo.pos << endl;
        }
    }
    while (i  < end + 1) {
        TaxID currentSpecies = matchList[i].tKmer.tInfo.speciesId;
        size_t speciesStart = i;
        size_t previousPathSize = matchPaths.size();
        // For current species
        while ((i < end + 1) && currentSpecies == matchList[i].tKmer.tInfo.speciesId) {
            uint8_t curFrame = matchList[i].qKmer.qInfo.frame;
            size_t frameStart = i;
            // For current frame
            while ((i < end + 1) && currentSpecies == matchList[i].tKmer.tInfo.speciesId && curFrame == matchList[i].qKmer.qInfo.frame) {
                i ++;
            }
            if (i - frameStart >= static_cast<size_t>(minKmerMatchNum)) {
                if (windowSize == kmerLen) {
                    getMatchPaths(matchList + frameStart, i - frameStart, matchPaths, currentSpecies);
                } else {
                    getSpacedMatchPaths(matchList + frameStart, i - frameStart, matchPaths, currentSpecies);
                }
            }
        }
        size_t pathSize = matchPaths.size();
        // Combine MatchPaths
        if (par.printLog==1) {
            if (pathSize > previousPathSize) {
                cout << "Current species: " << taxonomy->getOriginalTaxID(currentSpecies) << " " << currentSpecies << endl;
                for (size_t kk = previousPathSize; kk < matchPaths.size(); kk++) {
                    matchPaths[kk].printMatchPath();
                }
            }
        }
        if (pathSize > previousPathSize) {
            size_t spStart = combinedMatchPaths.size();
            int coveredSpan = 0;
            MatchScore score = combineMatchPaths(matchPaths, previousPathSize, combinedMatchPaths, combinedMatchPaths.size(), queryLength, coveredSpan);
            size_t spEnd = combinedMatchPaths.size();
            // if (par.printLog==1) {
            //     cout << "Combined score: " << score.idScore << " " << score.subScore << endl;
            // }
            score.idScore = score.idScore / queryLength;
            score.idScore = min(score.idScore, 1.0f);
            if ((score.idScore < par.minScore) || (useEvalueFilter && score.logE > logMaxEValue)) {
                continue;
            }

            sp2score.emplace_back(currentSpecies,
                                  score,
                                  make_pair(speciesStart, i),
                                  make_pair(spStart, spEnd),
                                  coveredSpan);
            if (score.idScore > 0.f) {
                meaningfulSpecies++;
            }
            if (score.isLargerThan(bestSpScore, par.scoreMode)) {
                bestSpScore = score;
                bestSpeciesRange = sp2score.back().speciesRange;
                bestMatchPathRange = sp2score.back().matchPathRange;
            }
        }
    }
    
    // If there are no meaningful species
    if (meaningfulSpecies == 0) {
        bestScore.score = {0.0f, 0.0f};
        return bestScore;
    }

    // (Top-N candidate list construction lives in buildSpeciesCandidates, called
    // by collectSpeciesCandidates, so this function stays scoring-only.)

    // if (par.em && !sp2score.empty()) {
    //     sort(sp2score.begin(), sp2score.end(),
    //          [](const pair<TaxID, float> &a, const pair<TaxID, float> &b) {
    //              return a.second > b.second;
    //          });
    //     query.topSpeciesId = sp2score[0].taxId;
    //     for (size_t i = 0; i < 10 && i < sp2score.size(); i++) {
    //         query.species2Score.emplace_back(sp2score[i].taxId, sp2score[i].score * sp2score[i].score);
    //     }
    // }

    maxSpecies.clear();
    tiedIndices.clear();

    const float diff = 0.09f;
    const float myTieRatio = (par.tieRatio - diff) + (bestSpScore.idScore * diff);
    // const float myTieRatio = (windowSize == kmerLen) 
    //                         ? par.tieRatio 
    //                         : (par.tieRatio - diff) + (bestSpScore.idScore * diff);
    
    for (size_t i = 0; i < sp2score.size(); i++) {
        if (sp2score[i].score.isLargerThan(bestSpScore * myTieRatio, par.scoreMode)) {
            maxSpecies.push_back(sp2score[i].taxId);
            tiedIndices.push_back(i);
            bestScore.score += sp2score[i].score;
        }
    }

    const std::vector<uint8_t> &priorityLookup = *priorityTaxonLookup;
    if (maxSpecies.size() > 1 && !priorityLookup.empty()) {
        tempPrioritySpecies.clear();
        tempPriorityIndices.clear();
        TaxonScore tempBestScore; 
        
        for (size_t i = 0; i < maxSpecies.size(); ++i) {
            TaxID speciesId = maxSpecies[i];
            if (speciesId >= 0
                && static_cast<size_t>(speciesId) < priorityLookup.size()
                && priorityLookup[speciesId] != 0) {
                tempPrioritySpecies.push_back(maxSpecies[i]);
                tempPriorityIndices.push_back(tiedIndices[i]);
                tempBestScore.score += sp2score[tiedIndices[i]].score;
            }
        }
        
        if (!tempPrioritySpecies.empty()) {
            maxSpecies.assign(tempPrioritySpecies.begin(), tempPrioritySpecies.end());
            tiedIndices.assign(tempPriorityIndices.begin(), tempPriorityIndices.end());
            bestScore.score = tempBestScore.score;
        }
    }

    if (maxSpecies.size() > 1) {
        bestScore.taxId = taxonomy->LCA(maxSpecies)->taxId;
        bestScore.LCA = true;
        bestScore.score.idScore /= maxSpecies.size();
    } else if (maxSpecies.size() == 1) {
        const SpeciesScoreCandidate &selectedCandidate = sp2score[tiedIndices[0]];
        bestScore.taxId = selectedCandidate.taxId;
        bestScore.LCA = false;
        bestSpeciesRange = selectedCandidate.speciesRange;
        bestMatchPathRange = selectedCandidate.matchPathRange;
        bestScore.matchPathRange = bestMatchPathRange;
        bestScore.coveredSpan = selectedCandidate.coveredSpan;
    }
    
    bestScore.score.logE = bestSpScore.logE;
    return bestScore;                                 
}

template <typename MatchType>
void Taxonomer<MatchType>::sortMatchPath(std::vector<MatchPath<MatchType>> & matchPaths, size_t i) {
    if (par.scoreMode == 0) {
        sort(matchPaths.begin() + i, matchPaths.end(),
         [](const MatchPath<MatchType> &a, const MatchPath<MatchType> &b) {
           if (a.score.idScore != b.score.idScore) {
             return a.score.idScore > b.score.idScore;
           }
           if (a.coveredPosCnt != b.coveredPosCnt) {
             return a.coveredPosCnt < b.coveredPosCnt;
           }
           return a.start > b.start;
         });
    } else if (par.scoreMode == 1) {
        sort(matchPaths.begin() + i, matchPaths.end(),
         [](const MatchPath<MatchType> &a, const MatchPath<MatchType> &b) {
           if (a.score.subScore != b.score.subScore) {
             return a.score.subScore > b.score.subScore;
           }
           if (a.coveredPosCnt != b.coveredPosCnt) {
             return a.coveredPosCnt < b.coveredPosCnt;
           }
           return a.start > b.start;
         });
    } else {
        sort(matchPaths.begin() + i, matchPaths.end(),
         [](const MatchPath<MatchType> &a, const MatchPath<MatchType> &b) {
           float aTotal = a.score.idScore + a.score.subScore;
           float bTotal = b.score.idScore + b.score.subScore;
           if (aTotal != bTotal) {
             return aTotal > bTotal;
           }
           if (a.coveredPosCnt != b.coveredPosCnt) {
             return a.coveredPosCnt < b.coveredPosCnt;
           }
           return a.start > b.start;
         });
    }
}

template <typename MatchType>
MatchScore Taxonomer<MatchType>::combineMatchPaths(
    vector<MatchPath<MatchType>> & matchPaths,
    size_t matchPathStart,
    vector<MatchPath<MatchType>> & combinedMatchPaths,
    size_t combMatchPathStart,
    int queryLength,
    int & coveredSpan)
{
    // Combine matchPaths
    // 1. Add the matchPath with the highest score to combinedMatchPaths
    // 2. Add the matchPath with the highest score that is not overlapped with the matchPath in combinedMatchPaths
    // 3. Repeat 2 until no matchPath can be added
    sortMatchPath(matchPaths, matchPathStart);

    // Print matchPaths
    if (par.printLog) {
        cout << "Sorted matchPaths: " << endl;
        for (size_t i = matchPathStart; i < matchPaths.size(); i++) {
            matchPaths[i].printMatchPath();
        }
    }
    MatchScore score;
    int spanLength = 0;
    for (size_t i = matchPathStart; i < matchPaths.size(); i++) {  
        if (combMatchPathStart == combinedMatchPaths.size()) {
            score += matchPaths[i].score;
            spanLength += matchPaths[i].end - matchPaths[i].start + 1;
            score.logE = computeLEM_logE(
                queryLength,
                matchPaths[i].end - matchPaths[i].start + 1,
                par.dbTotalLength,
                score.logP);
            combinedMatchPaths.push_back(std::move(matchPaths[i]));
            if (par.printLog) {
                cout << combinedMatchPaths.size() << " ";
                combinedMatchPaths.back().printMatchPath();
            }
        } else {
            bool isOverlapped = false;
            for (size_t j = combMatchPathStart; j < combinedMatchPaths.size(); j++) {
                if (isMatchPathOverlapped(matchPaths[i], combinedMatchPaths[j])) { // overlap!
                    int overlappedLength = min(matchPaths[i].end, combinedMatchPaths[j].end) 
                                            - max(matchPaths[i].start, combinedMatchPaths[j].start) + 1;
                    if (overlappedLength == matchPaths[i].end - matchPaths[i].start + 1) { // Current path is completely overlapped
                        isOverlapped = true;
                        break;
                    }

                    if (windowSize == kmerLen) {
                        bool trimmed = trimMatchPath(matchPaths[i], combinedMatchPaths[j], overlappedLength);
                        if (!trimmed) {
                            isOverlapped = true;
                            break;
                        }
                    } else {
                        bool trimmed = trimSpacedMatchPath(matchPaths[i], combinedMatchPaths[j], overlappedLength);
                        if (!trimmed) {
                            isOverlapped = true;
                            break;
                        }
                    }
                } 
            }
            if (!isOverlapped && ((matchPaths[i].end - matchPaths[i].start + 1) > 14)) {
                score += matchPaths[i].score;
                spanLength += matchPaths[i].end - matchPaths[i].start + 1;
                combinedMatchPaths.push_back(std::move(matchPaths[i]));
                if (par.printLog) {
                    cout << combinedMatchPaths.size() << ": ";
                    combinedMatchPaths.back().printMatchPath();
                }
            }
        }
    }

    coveredSpan = spanLength;
    return score;
}

template <typename MatchType>
bool Taxonomer<MatchType>::isMatchPathOverlapped(
    const MatchPath<MatchType> & matchPath1,
    const MatchPath<MatchType> & matchPath2) {
    return !((matchPath1.end < matchPath2.start) || (matchPath2.end < matchPath1.start));                                       
}


template <typename MatchType>
bool Taxonomer<MatchType>::trimSpacedMatchPath(
    MatchPath<MatchType> & newPath, 
    const MatchPath<MatchType> & existingPath, 
    int overlapLength) 
{
    int overlapAaNum = 0;
    if (overlapLength >= windowSize * 3) {
        overlapAaNum = windowSize;
    } else {
        overlapAaNum = overlapLength / 3;
    }
    int extraPanelty = overlapLength - overlapAaNum * 3;

    uint32_t baseMask = (1U << overlapAaNum) - 1;
    if (newPath.start < existingPath.start) { 
        // Trim right end of newPath
        if (newPath.rightEndTrimmed) return false; 
        newPath.rightEndTrimmed = true;

        newPath.end = existingPath.start - 1;
        uint32_t validPosMask = newPath.endMatch->qKmer.qInfo.frame < 3
            ? (newPath.lastHistoryMask & baseMask)
            : (newPath.lastHistoryMask & (baseMask << (windowSize - overlapAaNum)));
            
        newPath.score -= metamerPattern->calMatchScore(
            newPath.lastAAs,
            newPath.lastCodons_t,
            newPath.lastCodons_q,
            validPosMask);
        
        // newPath.score.idScore -= overlapLength % 3;
        newPath.score.idScore -= extraPanelty;
        
    } else {
        // Trim left end of newPath
        if (newPath.leftEndTrimmed) return false;
        newPath.leftEndTrimmed = true;
        
        newPath.start = existingPath.end + 1;
        uint32_t validPosMask = newPath.startMatch->qKmer.qInfo.frame < 3
            ? (newPath.firstHistoryMask & (baseMask << (windowSize - overlapAaNum)))
            : (newPath.firstHistoryMask & baseMask);

        newPath.score -= metamerPattern->calMatchScore(
            newPath.firstAAs,
            newPath.firstCodons_t,
            newPath.firstCodons_q,
            validPosMask);

        // newPath.score.idScore -= overlapLength % 3;
        newPath.score.idScore -= extraPanelty;
    }

    newPath.score.idScore = max(0.0f, newPath.score.idScore);
    
    return true;
}

template <typename MatchType>
bool Taxonomer<MatchType>::trimMatchPath(
    MatchPath<MatchType> & newPath, 
    const MatchPath<MatchType> & existingPath, 
    int overlapLength) 
{
    int overlapAaNum = 0;
    if (overlapLength >= windowSize * 3) {
        overlapAaNum = windowSize;
    } else {
        overlapAaNum = overlapLength / 3;
    }
    int extraPanelty = overlapLength - overlapAaNum * 3;

    bool trimFromRight = (newPath.endMatch->qKmer.qInfo.frame < 3) ^ (newPath.start >= existingPath.start);

    if (newPath.start < existingPath.start) { 
        if (newPath.rightEndTrimmed) return false;
        newPath.rightEndTrimmed = true;

        newPath.end = existingPath.start - 1;
        newPath.score -= metamerPattern->calMatchScore(
            newPath.endMatch->qKmer.value,
            newPath.endMatch->tKmer.value,
            overlapAaNum,
            trimFromRight);            
    } else {
        if (newPath.leftEndTrimmed) return false;
        newPath.leftEndTrimmed = true;

        newPath.start = existingPath.end + 1;
        newPath.score -= metamerPattern->calMatchScore(
            newPath.startMatch->qKmer.value,
            newPath.startMatch->tKmer.value,
            overlapAaNum,
            trimFromRight);
    }
    newPath.score.idScore -= extraPanelty;
    newPath.score.idScore = max(0.0f, newPath.score.idScore);

    return true;
}

template <typename MatchType>
MatchPath<MatchType> Taxonomer<MatchType>::makeMatchPath(
    const MatchType * match) 
{
    return MatchPath<MatchType>(
        match, 
        metamerPattern->calMatchScore(
            match->qKmer.value, 
            match->tKmer.value, 
            metamerPattern->windowSize, 
            true),
        kmerLen,
        metamerPattern->windowSize * 3);
}

template <typename MatchType>
void Taxonomer<MatchType>::addTerminalMatchPath(
    size_t pathIdx,
    const MatchType * matchList,
    vector<MatchPath<MatchType>> & filteredMatchPaths)
{
    MatchPath<MatchType> &path = localMatchPaths[pathIdx];
    if (par.storeKmerPos) {
        path.chain.clear();
        uint64_t currIdx = pathIdx;
        while (currIdx != UINT64_MAX) {
            path.chain.push_back(matchList + currIdx);
            currIdx = localMatchPaths[currIdx].prevMatchIdx;
        }
        std::reverse(path.chain.begin(), path.chain.end());
    }
    filteredMatchPaths.push_back(std::move(path));
}

template <typename MatchType>
void Taxonomer<MatchType>::getMatchPaths_lookbackDP(
    const MatchType * matchList,
    size_t matchNum,
    vector<MatchPath<MatchType>> & filteredMatchPaths,
    TaxID speciesId) 
{
    bool isForward = matchList[0].qKmer.qInfo.frame < 3;
    int MIN_COVERED_POS = taxonomy->IsAncestor(eukaryotaTaxId, speciesId) ? 
                          (int) par.minAaMatchEuk : (int) par.minAaMatch;

    connectedToNext.resize(matchNum);
    localMatchPaths.resize(matchNum);

    for (size_t i = 0; i < matchNum; i++) {
        localMatchPaths[i] = makeMatchPath(matchList + i);
        connectedToNext[i] = false;
    }
    
    for (size_t i = 1; i < matchNum; ++i) {
        uint32_t currentPos = matchList[i].qKmer.qInfo.pos;

        int bestParentIdx = -1;
        MatchScore bestScore;

        for (int j = i - 1; j >= 0; --j) {
            uint32_t prevPos = matchList[j].qKmer.qInfo.pos;
            int shift = (currentPos - prevPos) / 3;
            if (shift > maxCodonShift) {
                break;
            }
            if (shift <= 0) {
                continue;
            }

            auto tKmerPrev = isForward ? matchList[j].tKmer.value : matchList[i].tKmer.value;
            auto tKmerCurr = isForward ? matchList[i].tKmer.value : matchList[j].tKmer.value;
            if (metamerPattern->checkOverlap(tKmerPrev, tKmerCurr, shift)) {
                connectedToNext[j] = true;
                MatchScore newScore = localMatchPaths[j].score +
                    metamerPattern->calMatchScore(
                        matchList[i].qKmer.value, 
                        matchList[i].tKmer.value, 
                        shift,
                        isForward);

                if (newScore.isLargerThan(bestScore, par.scoreMode)) {
                    bestScore = newScore;
                    bestParentIdx = j;
                }
            }
        }

        if (bestParentIdx != -1) {
            int shift = (currentPos - matchList[bestParentIdx].qKmer.qInfo.pos) / 3;

            // Update the current node's path data using the best parent
            localMatchPaths[i].start = localMatchPaths[bestParentIdx].start;
            localMatchPaths[i].score = bestScore;                
            localMatchPaths[i].coveredPosCnt = localMatchPaths[bestParentIdx].coveredPosCnt + shift;
            localMatchPaths[i].startMatch = localMatchPaths[bestParentIdx].startMatch;
            localMatchPaths[i].prevMatchIdx = bestParentIdx;   
        }
    }

    // 4. Harvest Terminal Paths
    for (size_t i = 0; i < matchNum; ++i) {
        if (!connectedToNext[i] && localMatchPaths[i].coveredPosCnt >= MIN_COVERED_POS) {
            addTerminalMatchPath(i, matchList, filteredMatchPaths);
        }
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::getMatchPaths(
    const MatchType * matchList,
    size_t matchNum,
    vector<MatchPath<MatchType>> & filteredMatchPaths,
    TaxID speciesId) 
{
    size_t i = 0;
    size_t currPos = matchList[0].qKmer.qInfo.pos;  
    uint64_t frame = matchList[0].qKmer.qInfo.frame;
    int MIN_COVERED_POS = (int) par.minAaMatch;
    if (taxonomy->IsAncestor(eukaryotaTaxId, speciesId)) {
        MIN_COVERED_POS = (int) par.minAaMatchEuk;
    }
        
    connectedToNext.resize(matchNum);
    fill(connectedToNext.begin(), connectedToNext.end(), false);
    localMatchPaths.clear();
    localMatchPaths.resize(matchNum);

    // Track frame direction once to eliminate the massive duplicate if/else branches
    bool isForward = (frame < 3);

    size_t curPosMatchStart = i;        
    while (i < matchNum && matchList[i].qKmer.qInfo.pos == currPos) {
        localMatchPaths[i] = makeMatchPath(matchList + i);
        ++ i;
    }
    size_t curPosMatchEnd = i; // exclusive

    while (i < matchNum) {
        uint32_t nextPos = matchList[i].qKmer.qInfo.pos;
        size_t nextPosMatchStart = i;
        while (i < matchNum  && nextPos == matchList[i].qKmer.qInfo.pos) {
            localMatchPaths[i] = makeMatchPath(matchList + i);
            ++ i;
        }
        size_t nextPosMatchEnd = i; // exclusive

        // Check if current position and next position are consecutive
        int shift = (nextPos - currPos) / 3;
        if (shift > 0 && shift <= maxCodonShift) {
            // Compare curPosMatches and nextPosMatches.
            for (size_t nextIdx = nextPosMatchStart; nextIdx < nextPosMatchEnd; nextIdx++) {
                const MatchPath<MatchType> * bestPath = nullptr;
                uint64_t bestParentIdx = UINT64_MAX;
                MatchScore bestScore;
                for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {
                    
                    // Conditionally swap arguments based on frame direction
                    bool isOverlap = isForward 
                        ? metamerPattern->checkOverlap(matchList[curIdx].tKmer.value, matchList[nextIdx].tKmer.value, shift)
                        : metamerPattern->checkOverlap(matchList[nextIdx].tKmer.value, matchList[curIdx].tKmer.value, shift);

                    if (isOverlap) {
                        connectedToNext[curIdx] = true;
                        if (localMatchPaths[curIdx].score.isLargerThan(bestScore, par.scoreMode)) {
                            bestPath = &localMatchPaths[curIdx];
                            bestScore = localMatchPaths[curIdx].score;
                            bestParentIdx = curIdx;
                        }
                    }
                }
                if (bestPath != nullptr) {
                    localMatchPaths[nextIdx].start = bestPath->start;                        
                    localMatchPaths[nextIdx].score = bestPath->score +
                        metamerPattern->calMatchScore(
                            matchList[nextIdx].qKmer.value, 
                            matchList[nextIdx].tKmer.value, 
                            shift,
                            isForward); // Pass the boolean flag dynamically here

                    localMatchPaths[nextIdx].coveredPosCnt = bestPath->coveredPosCnt + shift;
                    localMatchPaths[nextIdx].startMatch = bestPath->startMatch;
                    localMatchPaths[nextIdx].prevMatchIdx = bestParentIdx;
                }
            }
        } 
        
        for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {
            if (!connectedToNext[curIdx] && localMatchPaths[curIdx].coveredPosCnt >= MIN_COVERED_POS) {
                addTerminalMatchPath(curIdx, matchList, filteredMatchPaths);
            }
        }

        curPosMatchStart = nextPosMatchStart;
        curPosMatchEnd = nextPosMatchEnd;
        currPos = nextPos;    
    }
    
    for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {
        if (localMatchPaths[curIdx].coveredPosCnt >= MIN_COVERED_POS) {
            addTerminalMatchPath(curIdx, matchList, filteredMatchPaths);
        }
    }
}


template <typename MatchType>
void Taxonomer<MatchType>::makeSpacedMatchPath(
    const MatchType * match,
    size_t index)
{
    localMatchPaths[index] = MatchPath<MatchType>(match, kmerLen, metamerPattern->windowSize * 3);
    localMatchPaths[index].score = metamerPattern->calMatchScore(
                                        match->qKmer.value, 
                                        match->tKmer.value);
 
    localMatchPaths[index].lastHistoryMask  = metamerPattern->spaceMask;
    localMatchPaths[index].lastAAs = disperseBits(
        match->tKmer.value >> metamerPattern->totalDNABits,
        metamerPattern->spaceMask,
        bitPerAA);
    localMatchPaths[index].lastCodons_t = disperseBits(
        match->tKmer.value & metamerPattern->dnaMask,
        metamerPattern->spaceMask,
        bitPerCodon);
    localMatchPaths[index].lastCodons_q = disperseBits(
        match->qKmer.value & metamerPattern->dnaMask,
        metamerPattern->spaceMask,
        bitPerCodon);

                                                
    localMatchPaths[index].firstHistoryMask = localMatchPaths[index].lastHistoryMask;
    localMatchPaths[index].firstAAs         = localMatchPaths[index].lastAAs;
    localMatchPaths[index].firstCodons_t    = localMatchPaths[index].lastCodons_t;
    localMatchPaths[index].firstCodons_q    = localMatchPaths[index].lastCodons_q;
}

template <typename MatchType>
void Taxonomer<MatchType>::getSpacedMatchPaths_lookbackDP(
    const MatchType * matchList,
    size_t matchNum,
    vector<MatchPath<MatchType>> & filteredMatchPaths,
    TaxID speciesId) 
{
    if (matchNum == 0) return;

    uint64_t frame = matchList[0].qKmer.qInfo.frame;
    bool isForward = (frame < 3); 
    
    int MIN_COVERED_POS = taxonomy->IsAncestor(eukaryotaTaxId, speciesId) ? 
                          (int) par.minAaMatchEuk : (int) par.minAaMatch;

    connectedToNext.assign(matchNum, false);
    localMatchPaths.clear();
    localMatchPaths.resize(matchNum);

    // 1. Initialize all match paths sequentially
    for (size_t i = 0; i < matchNum; ++i) {
        makeSpacedMatchPath(matchList + i, i); 
    }

    // 2. Lookback Dynamic Programming
    for (size_t i = 1; i < matchNum; ++i) {
        uint32_t currentPos = matchList[i].qKmer.qInfo.pos;

        int bestParentIdx = -1;
        MatchScore bestScore;
        uint32_t bestHistoryMask = 0;
        int newCoveredPosCnt = 0;

        for (int j = i - 1; j >= 0; --j) {
            uint32_t prevPos = matchList[j].qKmer.qInfo.pos;
            int shift = (currentPos - prevPos) / 3;
            
            if (shift > maxCodonShift) {
                break;
            }
            if (shift <= 0) {
                continue;
            }

            // The overlap check arguments swap order depending on the strand
            bool isOverlap = isForward ? 
                metamerPattern->checkOverlap(matchList[j].tKmer.value, matchList[i].tKmer.value, shift) :
                metamerPattern->checkOverlap(matchList[i].tKmer.value, matchList[j].tKmer.value, shift);

            if (isOverlap) {
                connectedToNext[j] = true;

                uint32_t shiftedHistoryMask = isForward ? 
                    ((localMatchPaths[j].lastHistoryMask << shift) & windowMask) : 
                    (localMatchPaths[j].lastHistoryMask >> shift);
                
                uint32_t validPosMask = metamerPattern->spaceMask & (~shiftedHistoryMask);
                
                MatchScore totalScore = localMatchPaths[j].score + 
                    metamerPattern->calMatchScore(
                        matchList[i].qKmer.value, 
                        matchList[i].tKmer.value, 
                        validPosMask);

                if (totalScore.isLargerThan(bestScore, par.scoreMode)) {
                    bestScore = totalScore;
                    bestParentIdx = j;
                    bestHistoryMask = shiftedHistoryMask | metamerPattern->spaceMask;
                    newCoveredPosCnt = __builtin_popcount(static_cast<unsigned int>(validPosMask));
                }
            }
        }

        // 3. Update the best path found for node i
        if (bestParentIdx != -1) {
            int shift = (currentPos - matchList[bestParentIdx].qKmer.qInfo.pos) / 3;

            localMatchPaths[i].start = localMatchPaths[bestParentIdx].start;                        
            localMatchPaths[i].score = bestScore;
            localMatchPaths[i].hammingDist = localMatchPaths[bestParentIdx].hammingDist + 
                metamerPattern->hammingDistSum(
                    matchList[i].qKmer.value, 
                    matchList[i].tKmer.value, 
                    shift,
                    isForward); 

            localMatchPaths[i].coveredPosCnt = localMatchPaths[bestParentIdx].coveredPosCnt + newCoveredPosCnt;
            localMatchPaths[i].startMatch = localMatchPaths[bestParentIdx].startMatch;
            localMatchPaths[i].lastHistoryMask = bestHistoryMask;
            localMatchPaths[i].prevMatchIdx = bestParentIdx;   
        }
    }

    // 4. Harvest Terminal Paths (Safely outside the main loop)
    for (size_t i = 0; i < matchNum; ++i) {
        if (!connectedToNext[i] && localMatchPaths[i].coveredPosCnt >= MIN_COVERED_POS) {
            addTerminalMatchPath(i, matchList, filteredMatchPaths);
        }
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::getSpacedMatchPaths(
    const MatchType * matchList,
    size_t matchNum,
    vector<MatchPath<MatchType>> & filteredMatchPaths,
    TaxID speciesId) 
{
    if (matchNum == 0) return;

    size_t i = 0;
    size_t currPos = matchList[0].qKmer.qInfo.pos;  
    uint64_t frame = matchList[0].qKmer.qInfo.frame;
    bool isForward = (frame < 3);

    int MIN_COVERED_POS = taxonomy->IsAncestor(eukaryotaTaxId, speciesId) ? 
                          (int) par.minAaMatchEuk : (int) par.minAaMatch;
        
    connectedToNext.assign(matchNum, false); 
    localMatchPaths.clear();
    localMatchPaths.resize(matchNum);

    size_t curPosMatchStart = i;        
    while (i < matchNum && matchList[i].qKmer.qInfo.pos == currPos) {
        makeSpacedMatchPath(matchList + i, i);
        ++i;
    }
    size_t curPosMatchEnd = i; // exclusive

    while (i < matchNum) {
        uint32_t nextPos = matchList[i].qKmer.qInfo.pos;
        size_t nextPosMatchStart = i;
        while (i < matchNum  && nextPos == matchList[i].qKmer.qInfo.pos) {
            makeSpacedMatchPath(matchList + i, i);
            ++i;
        }
        size_t nextPosMatchEnd = i; // exclusive

        // Check if current position and next position are consecutive
        int shift = (nextPos - currPos) / 3;
        if (shift > 0 && shift <= maxCodonShift) {
            for (size_t nextIdx = nextPosMatchStart; nextIdx < nextPosMatchEnd; nextIdx++) {
                const MatchPath<MatchType> * bestPath = nullptr;
                MatchScore bestScore;
                uint32_t bestHistoryMask = 0;
                uint64_t bestLastCodons = 0;
                uint64_t bestParentIdx = UINT64_MAX;
                int newCoveredPosCnt = 0;
                
                for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {

                    uint32_t shiftedHistoryMask = isForward ? 
                        ((localMatchPaths[curIdx].lastHistoryMask << shift) & windowMask) : 
                        (localMatchPaths[curIdx].lastHistoryMask >> shift);
                    
                    uint32_t checkPos = shiftedHistoryMask & metamerPattern->spaceMask;
                    uint64_t checkPosExtended = stretchBits(checkPos, bitPerCodon);
                    
                    uint64_t shiftedLastCodons = isForward ? 
                        (localMatchPaths[curIdx].lastCodons_t << (shift * bitPerCodon)) : 
                        (localMatchPaths[curIdx].lastCodons_t >> (shift * bitPerCodon));
                    
                    uint64_t shiftedLastCodons_masked = shiftedLastCodons & checkPosExtended;
                    uint64_t currentCodons_masked = localMatchPaths[nextIdx].lastCodons_t & checkPosExtended;
                    
                    if (shiftedLastCodons_masked == currentCodons_masked) {
                        connectedToNext[curIdx] = true;
                        const uint32_t validPosMask = metamerPattern->spaceMask & (~shiftedHistoryMask);
                        const MatchScore totalScore = localMatchPaths[curIdx].score +
                            metamerPattern->calMatchScore(
                                matchList[nextIdx].qKmer.value, 
                                matchList[nextIdx].tKmer.value, 
                                validPosMask);

                        if (totalScore.isLargerThan(bestScore, par.scoreMode)) {
                            bestParentIdx = curIdx;
                            bestPath = &localMatchPaths[curIdx];
                            bestScore = totalScore;
                            bestLastCodons = shiftedLastCodons | localMatchPaths[nextIdx].lastCodons_t;
                            bestHistoryMask = shiftedHistoryMask | metamerPattern->spaceMask;
                            newCoveredPosCnt = __builtin_popcount(static_cast<unsigned int>(validPosMask));
                        }
                    }
                }
                
                if (bestPath != nullptr) {
                    // Store left end of the path
                    int depth = (localMatchPaths[nextIdx].start - bestPath->start) / 3;
                    if (depth < windowSize) {
                        uint32_t shiftedFirstHistroyMask = isForward ? 
                            (localMatchPaths[nextIdx].firstHistoryMask >> depth) :
                            (localMatchPaths[nextIdx].firstHistoryMask << depth);
                        localMatchPaths[nextIdx].firstHistoryMask = shiftedFirstHistroyMask | bestPath->firstHistoryMask;

                        uint64_t shiftedFirstCodons_t = isForward ? 
                            (localMatchPaths[nextIdx].firstCodons_t >> (depth * bitPerCodon)) :
                            (localMatchPaths[nextIdx].firstCodons_t << (depth * bitPerCodon));
                        localMatchPaths[nextIdx].firstCodons_t = shiftedFirstCodons_t | bestPath->firstCodons_t;

                        uint64_t shiftedFirstCodons_q = isForward ? 
                            (localMatchPaths[nextIdx].firstCodons_q >> (depth * bitPerCodon)) :
                            (localMatchPaths[nextIdx].firstCodons_q << (depth * bitPerCodon));
                        localMatchPaths[nextIdx].firstCodons_q = shiftedFirstCodons_q | bestPath->firstCodons_q;

                        uint64_t shiftedFirstAAs = isForward ? 
                            (localMatchPaths[nextIdx].firstAAs >> (depth * bitPerAA)) :
                            (localMatchPaths[nextIdx].firstAAs << (depth * bitPerAA));
                        localMatchPaths[nextIdx].firstAAs = shiftedFirstAAs | bestPath->firstAAs;
                    }
                    localMatchPaths[nextIdx].start = bestPath->start;  
                    localMatchPaths[nextIdx].startMatch = bestPath->startMatch;
                    
                    // Store right end of the path
                    localMatchPaths[nextIdx].lastHistoryMask = bestHistoryMask;
                    localMatchPaths[nextIdx].lastCodons_t = bestLastCodons;

                    uint64_t shiftedLastCodons_q = isForward ? 
                        (bestPath->lastCodons_q << (shift * bitPerCodon)) :
                        (bestPath->lastCodons_q >> (shift * bitPerCodon));
                    localMatchPaths[nextIdx].lastCodons_q = shiftedLastCodons_q | localMatchPaths[nextIdx].lastCodons_q;

                    uint64_t shiftedLastAAs = isForward ? 
                        (bestPath->lastAAs << (shift * bitPerAA)) :
                        (bestPath->lastAAs >> (shift * bitPerAA));
                    localMatchPaths[nextIdx].lastAAs = shiftedLastAAs | localMatchPaths[nextIdx].lastAAs;

                    // Update scores
                    localMatchPaths[nextIdx].score = bestScore;
                    localMatchPaths[nextIdx].coveredPosCnt = bestPath->coveredPosCnt + newCoveredPosCnt; 
                    localMatchPaths[nextIdx].prevMatchIdx = bestParentIdx;                   
                }
            }
        } 
        
        for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {
            if (!connectedToNext[curIdx] && localMatchPaths[curIdx].coveredPosCnt >= MIN_COVERED_POS) {
                if (par.gapPenalty) {
                    float gapPenalty =
                        (localMatchPaths[curIdx].end - localMatchPaths[curIdx].start + 1) // spanned bases
                        - localMatchPaths[curIdx].coveredPosCnt * 3; // AA-matched bases
                    localMatchPaths[curIdx].score.idScore = max(0.0f, localMatchPaths[curIdx].score.idScore - gapPenalty);
                }

                addTerminalMatchPath(curIdx, matchList, filteredMatchPaths);
            }
        }
        
        curPosMatchStart = nextPosMatchStart;
        curPosMatchEnd = nextPosMatchEnd;
        currPos = nextPos;    
    }

    for (size_t curIdx = curPosMatchStart; curIdx < curPosMatchEnd; ++curIdx) {
        if (localMatchPaths[curIdx].coveredPosCnt >= MIN_COVERED_POS) {
            if (par.gapPenalty) {
                float gapPenalty =
                    (localMatchPaths[curIdx].end - localMatchPaths[curIdx].start + 1) // spanned bases
                    - localMatchPaths[curIdx].coveredPosCnt * 3; // AA-matched bases
                localMatchPaths[curIdx].score.idScore = max(0.0f, localMatchPaths[curIdx].score.idScore - gapPenalty);
            }

            addTerminalMatchPath(curIdx, matchList, filteredMatchPaths);
        }
    }
}

template <typename MatchType>
void Taxonomer<MatchType>::ensureArraySize(size_t newSize) {
    if (newSize > arraySize_filterRedundantMatches) {
        delete[] bestMatchForQuotient;
        delete[] bestMatchTaxIdForQuotient;
        delete[] minHammingForQuotient;
        bestMatchForQuotient = new const MatchType*[newSize]();
        bestMatchTaxIdForQuotient = new TaxID[newSize]();
        minHammingForQuotient = new uint8_t[newSize];
        arraySize_filterRedundantMatches = newSize;
    }
}

template class Taxonomer<Match>;
template class Taxonomer<MatchWithPos>;
