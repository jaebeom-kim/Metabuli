#include "LocalParameters.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "common.h"
#include "CandidateDBReader.h"
#include "CandidateDBWriter.h"
#include "DBReader.h"

#include <algorithm>
#include <atomic>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#ifdef OPENMP
#include <omp.h>
#endif

namespace {

constexpr size_t COVERAGE_BIN_COUNT = 65536;
constexpr size_t MAX_REPORT_ROWS = 50;
// Fraction-based gates are unreliable on thin evidence; species below these
// read counts are exempt from the loci-frac / uniq-evenness gates.
constexpr uint64_t LOCI_FRAC_MIN_READS = 10;
constexpr uint64_t UNIQ_EVENNESS_MIN_READS = 10;
// Significance guard for the breadth gates: a species is only removed when its
// window deficit is also statistically significant, so species with very few
// reads (e.g. a single read: log10P = 0) can never be condemned by breadth.
constexpr double BREADTH_LOG10P_GUARD = -4.0;

// Number of distinct species in a read's tie set: the top candidate plus any
// candidate within its tie margin. Mirrors chooseBestTaxonFromCandidates
// (score-dependent margin), so we can predict whether classify-candidates
// would resolve the read to a single species (size 1) or an LCA of >=2 species.
// Approximation: uses idScore only (not subScore/priority taxa), so callers
// should use the same --tie-ratio / --min-score they pass to classify-candidates.
size_t tieSetDistinctSpecies(const std::vector<SpeciesCandidate> &cands,
                             float tieRatio, float minScore,
                             bool useEvalue, float logMaxE) {
    float best = -1.0f;
    for (const SpeciesCandidate &c : cands) {          // candidates are best-first
        if (c.idScore >= minScore && !(useEvalue && c.logE > logMaxE)) { best = c.idScore; break; }
    }
    if (best < 0.0f) {
        return 0;
    }
    const float threshold = best * tieMarginFactor(best, tieRatio);
    std::unordered_set<TaxID> tied;
    for (const SpeciesCandidate &c : cands) {
        if (c.idScore < minScore || (useEvalue && c.logE > logMaxE)) continue;
        if (c.idScore >= threshold) tied.insert(c.speciesId);
        else break;                                    // best-first: the rest are lower
    }
    return tied.size();
}

// ---------------------------------------------------------------------------
// Species gating. Decides which candidate species survive in two phases,
// iterated jointly to a fixpoint:
//
//   Phase 1 (top/tie gates): converge { credit reads -> credited gates }
//     (no-reads, avg-score, count, loci-frac, breadth; the DB-re-reading
//     evenness gate runs only on converged assignments). These judge whether
//     the evidence a species claims is sound in absolute terms, and are
//     insensitive to which other species survive.
//   Phase 2 (uniqueness gates): unique-ratio / unique-top / unique-avg-score /
//     unique-breadth, then the DB-re-reading uniq-evenness gate. These are
//     RELATIVE metrics -- they ask whether a species holds exclusive evidence
//     among the survivors -- so they are judged only on phase-1-converged
//     assignments, where absolute-evidence junk is already gone and every tie
//     it held has resolved. (A species' unique-read set only grows as others
//     are removed, so judging at convergence means judging on the fullest
//     evidence.) Any phase-2 removal reshuffles crediting -> back to phase 1.
//
// Kept species therefore satisfy all active thresholds simultaneously under
// one final assignment.
//
// Crediting: each read credits its top surviving candidate plus every
// candidate within the score tie margin (--tie-ratio); crediting near-ties
// keeps a real species from being dropped when it narrowly loses reads to a
// near-identical sibling. A read whose tie set exceeds the tie cap credits no
// score/count (conserved-region read, anti-inflation), but still counts in
// the uniqueness denominator (being tied IS the signal) and in the
// distribution gates' stats (breadth/evenness judge shape, which capping
// would distort rather than protect).
//
// All per-species state is dense-indexed (TaxID -> [0, S)) so the per-round
// loop touches flat arrays instead of hash maps; per-read candidate lists are
// one flat CSR array.
class SpeciesFilter {
public:
    SpeciesFilter(CandidateDBReader &reader,
                  size_t entryCount,
                  const std::unordered_map<TaxID, uint64_t> &sp2genomeSize,
                  const LocalParameters &par)
        : reader(reader), entryCount(entryCount), par(par),
          useEvalue(par.maxEValue > 0),
          logMaxE(useEvalue ? static_cast<float>(std::log(par.maxEValue)) : 0.0f),
          tieCap(par.maxTieCredit <= 0 ? 0 : static_cast<size_t>(par.maxTieCredit)) {
        loadHits(sp2genomeSize);
    }

    std::unordered_set<TaxID> run() {
        while (true) {
            // Phase 1: top/tie gates to a fixpoint.
            while (true) {
                creditReads();
                if (applyCreditedGates()) {
                    ++creditedRounds;
                    continue;
                }
                if (par.minAdjEvenness > 0.0f && applyCoverageGate()) {
                    ++coverageRounds;
                    continue;
                }
                break;
            }
            // Phase 2: uniqueness gates, judged on the converged assignment.
            if (applyUniquenessGates()) {
                ++uniquenessRounds;
                continue;
            }
            if (par.minUniqAdjEvenness > 0.0f && applyUniqEvennessGate()) {
                ++uniqEvennessRounds;
                continue;
            }
            break;
        }
        printSummary();
        std::unordered_set<TaxID> kept;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (alive[s]) kept.insert(spTaxId[s]);
        }
        return kept;
    }

private:
    struct Hit {
        uint32_t sp;    // dense species index
        float score;    // idScore
        uint16_t locus; // coverageLocus of the candidate's position bins (0 = none)
    };

    uint32_t speciesCount() const { return static_cast<uint32_t>(spTaxId.size()); }

    bool candidatePasses(const SpeciesCandidate &c) const {
        return c.idScore >= par.minScore && !(useEvalue && c.logE > logMaxE);
    }

    // Load each read's candidates (best-first) into one flat CSR array, keyed
    // by dense species indices. Only the E-value cut is applied here, matching
    // the candidates classify-candidates will consider. Full k-mer positions
    // are not retained (one coverageLocus per candidate feeds the breadth
    // gates); the evenness gates re-read the DB when they run.
    void loadHits(const std::unordered_map<TaxID, uint64_t> &sp2genomeSize) {
        readOffset.resize(entryCount + 1, 0);
        bool anyPositions = false;
        CandidateDBEntry entry;
        for (size_t i = 0; i < entryCount; ++i) {
            readOffset[i] = hits.size();
            if (!reader.getByIndex(i, entry, 0)) {
                continue;
            }
            for (const SpeciesCandidate &candidate : entry.candidates) {
                if (!candidatePasses(candidate)) {
                    continue;
                }
                const uint16_t locus = coverageLocus(candidate.kmerPositions);
                anyPositions = anyPositions || (locus != 0);
                auto ins = spIndex.emplace(candidate.speciesId, speciesCount());
                if (ins.second) {
                    spTaxId.push_back(candidate.speciesId);
                }
                hits.push_back({ins.first->second, candidate.idScore, locus});
            }
        }
        readOffset[entryCount] = hits.size();

        const uint32_t S = speciesCount();
        distinctSpecies = S;
        alive.assign(S, 1);
        spWindowCnt.assign(S, 0);
        spGenomeSize.assign(S, 0);
        for (uint32_t s = 0; s < S; ++s) {
            const auto it = sp2genomeSize.find(spTaxId[s]);
            if (it != sp2genomeSize.end() && it->second > 0) {
                spGenomeSize[s] = it->second;
                spWindowCnt[s] = genomeWindowCount(it->second);
            }
        }
        scoreSum.resize(S);
        creditCnt.resize(S);
        tieAwareCnt.resize(S);
        uniqueCnt.resize(S);
        uniqueScoreSum.resize(S);
        lociCnt.resize(S);
        uniqueLoci.resize(S);
        uniqueWindows.resize(S);
        creditedLoci.resize(S);
        creditedWindows.resize(S);

        useLociFracGate = par.minLociFrac > 0.0f && anyPositions;
        if (par.minLociFrac > 0.0f && !anyPositions) {
            std::cout << "Note: --min-loci-frac ignored (candidate DB carries no k-mer positions)." << std::endl;
        }
    }

    // One crediting round under the current survivor set.
    void creditReads() {
        const uint32_t S = speciesCount();
        std::fill(scoreSum.begin(), scoreSum.end(), 0.0);
        std::fill(creditCnt.begin(), creditCnt.end(), 0);
        std::fill(tieAwareCnt.begin(), tieAwareCnt.end(), 0);
        std::fill(uniqueCnt.begin(), uniqueCnt.end(), 0);
        std::fill(uniqueScoreSum.begin(), uniqueScoreSum.end(), 0.0);
        std::fill(lociCnt.begin(), lociCnt.end(), 0);
        std::fill(uniqueLoci.begin(), uniqueLoci.end(), 0);
        std::fill(uniqueWindows.begin(), uniqueWindows.end(), std::bitset<256>());
        std::fill(creditedLoci.begin(), creditedLoci.end(), 0);
        std::fill(creditedWindows.begin(), creditedWindows.end(), std::bitset<256>());
        (void)S;

        for (size_t i = 0; i < entryCount; ++i) {
            const Hit *begin = hits.data() + readOffset[i];
            const Hit *end = hits.data() + readOffset[i + 1];

            // Pass 1: top surviving hit and the size of its tie set.
            // Same scaled tie margin as classify-candidates'
            // chooseBestTaxonFromCandidates, so "unique top here" matches
            // "resolves to one species there".
            const Hit *top = nullptr;
            float tieThreshold = 0.0f;
            size_t withinMargin = 0;
            for (const Hit *h = begin; h < end; ++h) {   // hits are best-first
                if (!alive[h->sp]) {
                    continue;                            // dropped species do not contribute
                }
                if (top == nullptr) {
                    top = h;
                    tieThreshold = h->score * tieMarginFactor(h->score, par.tieRatio);
                } else if (h->score <= tieThreshold) {
                    break;                               // the rest are below the margin
                }
                ++withinMargin;
            }
            if (withinMargin == 0) {
                continue;
            }
            // Tie-capped read: credits no score/count (anti-inflation), but
            // still counts toward the uniqueness denominator (being tied IS
            // the signal) and toward the DISTRIBUTION stats (breadth): shape
            // evidence cannot be inflated, only filled in truthfully, and
            // excluding capped reads would let the breadth gate judge a
            // tie-heavy species on the few divergent regions it wins alone --
            // killing it before phase 2 removes the tie partners that caused
            // the capping. Re-evaluated per round: as species are removed, the
            // tie set can shrink below the cap and the read regains its full
            // vote.
            if (tieCap > 0 && withinMargin > tieCap) {
                size_t counted = 0;
                for (const Hit *h = begin; h < end; ++h) {
                    if (!alive[h->sp]) {
                        continue;
                    }
                    tieAwareCnt[h->sp] += 1;
                    if (par.minBreadthRatio > 0.0f && h->locus != 0) {
                        creditedLoci[h->sp] += 1;
                        creditedWindows[h->sp].set(h->locus >> 8);
                    }
                    if (++counted == withinMargin) {
                        break;
                    }
                }
                continue;
            }
            // Pass 2: credit the top hit and every near-tie above the margin.
            size_t credited = 0;
            for (const Hit *h = begin; h < end; ++h) {
                if (!alive[h->sp]) {
                    continue;
                }
                scoreSum[h->sp] += h->score;
                creditCnt[h->sp] += 1;
                if (tieCap > 0) {
                    tieAwareCnt[h->sp] += 1;
                }
                if (h->locus != 0) {
                    lociCnt[h->sp] += 1;
                    if (par.minBreadthRatio > 0.0f) {
                        creditedLoci[h->sp] += 1;
                        creditedWindows[h->sp].set(h->locus >> 8);
                    }
                }
                if (++credited == withinMargin) {
                    break;
                }
            }
            // Unique top: exactly one surviving species is within the tie
            // margin. A genome-subset "shadow" species is always tied with its
            // true species, so it wins reads but almost never uniquely -> a
            // near-zero unique fraction flags it.
            if (withinMargin == 1) {
                uniqueCnt[top->sp] += 1;
                uniqueScoreSum[top->sp] += top->score;
                if (par.minUniqueBreadthRatio > 0.0f && top->locus != 0) {
                    uniqueLoci[top->sp] += 1;
                    uniqueWindows[top->sp].set(top->locus >> 8);
                }
            }
        }
    }

    // Phase-1 gates: judge the credited (top hit + within-margin ties)
    // evidence of each species over the current round's stats (conjunctive).
    // Returns true when any species was removed (caller re-credits).
    bool applyCreditedGates() {
        bool removedAny = false;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s]) {
                continue;
            }
            const uint64_t c = creditCnt[s];
            if (c == 0) {                       // no longer any read's top hit
                alive[s] = 0;
                ++removed.noReads;
                removedAny = true;
                continue;
            }
            if (par.minAvgScore > 0.0f
                && scoreSum[s] / static_cast<double>(c) < static_cast<double>(par.minAvgScore)) {
                alive[s] = 0;
                ++removed.score;
                removedAny = true;
                continue;
            }
            if (par.minCount > 0 && c < static_cast<uint64_t>(par.minCount)) {
                alive[s] = 0;
                ++removed.count;
                removedAny = true;
                continue;
            }
            // Positioned fraction: a truly present organism always hits the
            // shared backbone of its representative genome at some rate
            // (positions exist only on the representative). A species whose
            // credited reads are (almost) all position-less matched exclusively
            // non-representative strain content -- another organism's sequence
            // in that assembly (contamination/HGT/mislabel). Observed floor for
            // true species is ~0.07, so thresholds of 0.02-0.05 are safe.
            if (useLociFracGate && c >= LOCI_FRAC_MIN_READS
                && static_cast<double>(lociCnt[s]) / static_cast<double>(c)
                       < static_cast<double>(par.minLociFrac)) {
                alive[s] = 0;
                ++removed.lociFrac;
                removedAny = true;
                continue;
            }
            // Credited breadth (noise gate): contamination-/shared-region-type
            // species pile their reads into a few genome regions regardless of
            // score; a species with a biological signal (true or relative)
            // spreads over the genome. One locus per credited read.
            if (par.minBreadthRatio > 0.0f) {
                const double ratio = breadthRatio(
                    spWindowCnt[s], static_cast<int>(creditedWindows[s].count()), creditedLoci[s]);
                if (ratio >= 0.0 && ratio < static_cast<double>(par.minBreadthRatio)
                    && breadthLog10P(spWindowCnt[s],
                                     static_cast<int>(creditedWindows[s].count()),
                                     creditedLoci[s]) < BREADTH_LOG10P_GUARD) {
                    alive[s] = 0;
                    ++removed.breadth;
                    removedAny = true;
                    continue;
                }
            }
        }
        return removedAny;
    }

    // Phase-2 gates: judge each species' exclusive evidence among the
    // survivors, on stats from the phase-1-converged assignment (conjunctive).
    // Returns true when any species was removed (caller re-enters phase 1).
    bool applyUniquenessGates() {
        bool removedAny = false;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s]) {
                continue;
            }
            // Uniqueness ratio: judged only with enough reads (the fraction is
            // unreliable on thin evidence). With the tie cap on, the
            // denominator (and the exemption) includes capped reads so
            // tie-heavy species cannot look artificially unique.
            const uint64_t cAll = tieCap > 0 ? tieAwareCnt[s] : creditCnt[s];
            if (par.minUniqueRatio > 0.0f
                && cAll >= static_cast<uint64_t>(std::max(par.uniqGateMinReads, 0))
                && static_cast<double>(uniqueCnt[s]) / static_cast<double>(cAll)
                       < static_cast<double>(par.minUniqueRatio)) {
                alive[s] = 0;
                ++removed.uniqueRatio;
                removedAny = true;
                continue;
            }
            // Absolute unique-evidence floor: a species nobody ever picks as
            // the sole best explanation of a read has no exclusive evidence.
            if (par.minUniqueTop > 0 && uniqueCnt[s] < static_cast<uint64_t>(par.minUniqueTop)) {
                alive[s] = 0;
                ++removed.uniqueTop;
                removedAny = true;
                continue;
            }
            // Anchor quality: mean idScore of the reads this species wins as
            // the sole candidate. High-scoring ties cannot prop this up, so a
            // species whose only exclusive evidence is junk fails here even
            // when its credited average passes. Not evaluable without unique
            // reads.
            if (par.minUniqueAvgScore > 0.0f && uniqueCnt[s] > 0
                && uniqueScoreSum[s] / static_cast<double>(uniqueCnt[s])
                       < static_cast<double>(par.minUniqueAvgScore)) {
                alive[s] = 0;
                ++removed.uniqueAvg;
                removedAny = true;
                continue;
            }
            // Unique-top breadth: does the species' exclusive evidence spread
            // over its own genome? A shadow's unique reads pile into a few
            // divergent regions. Species with no unique loci or no genome size
            // are not evaluable here (the gates above decide them).
            if (par.minUniqueBreadthRatio > 0.0f) {
                const double ratio = breadthRatio(
                    spWindowCnt[s], static_cast<int>(uniqueWindows[s].count()), uniqueLoci[s]);
                if (ratio >= 0.0 && ratio < static_cast<double>(par.minUniqueBreadthRatio)
                    && breadthLog10P(spWindowCnt[s],
                                     static_cast<int>(uniqueWindows[s].count()),
                                     uniqueLoci[s]) < BREADTH_LOG10P_GUARD) {
                    alive[s] = 0;
                    ++removed.uniqueBreadth;
                    removedAny = true;
                    continue;
                }
            }
        }
        return removedAny;
    }

    // Outer gate: adjusted evenness of unique-top reads. Full k-mer positions
    // are not retained in RAM, so re-read the DB on the current survivors: for
    // each read whose tie set is exactly one surviving species, accumulate the
    // winner's positions and judge the evenness of that exclusive evidence.
    bool applyUniqEvennessGate() {
        const uint32_t S = speciesCount();
        std::vector<std::vector<uint8_t>> bins(S);
        std::vector<uint64_t> readCnt(S, 0);
        std::vector<uint64_t> readLen(S, 0);

        CandidateDBEntry entry;
        for (size_t i = 0; i < entryCount; ++i) {
            if (!reader.getByIndex(i, entry, 0)) {
                continue;
            }
            // Top surviving candidate and its tie-set size.
            const SpeciesCandidate *top = nullptr;
            uint32_t topIdx = 0;
            float tieThreshold = 0.0f;
            size_t withinMargin = 0;
            for (const SpeciesCandidate &candidate : entry.candidates) {
                const auto it = spIndex.find(candidate.speciesId);
                if (it == spIndex.end() || !alive[it->second] || !candidatePasses(candidate)) {
                    continue;
                }
                if (top == nullptr) {
                    top = &candidate;
                    topIdx = it->second;
                    tieThreshold = candidate.idScore
                        * tieMarginFactor(candidate.idScore, par.tieRatio);
                } else if (candidate.idScore <= tieThreshold) {
                    break;
                }
                ++withinMargin;
            }
            if (top == nullptr || withinMargin != 1 || top->kmerPositions.empty()) {
                continue; // not a positioned sole winner
            }
            if (bins[topIdx].empty()) {
                bins[topIdx].resize(COVERAGE_BIN_COUNT, 0);
            }
            for (const uint16_t pos : top->kmerPositions) {
                if (bins[topIdx][pos] < 255) {
                    bins[topIdx][pos]++;
                }
            }
            readCnt[topIdx] += 1;
            readLen[topIdx] += entry.queryLength;
        }

        bool removedAny = false;
        for (uint32_t s = 0; s < S; ++s) {
            if (!alive[s] || readCnt[s] < UNIQ_EVENNESS_MIN_READS || spGenomeSize[s] == 0) {
                continue; // too little exclusive evidence (or no genome size) to judge
            }
            const CovMetric metric =
                computeCoverageMetric(bins[s], readCnt[s], readLen[s], spGenomeSize[s]);
            if (metric.adjustedEvenness < static_cast<double>(par.minUniqAdjEvenness)) {
                alive[s] = 0;
                ++removed.uniqEvenness;
                removedAny = true;
            }
        }
        return removedAny;
    }

    // Phase-1 outer gate (DB re-read, converged assignments only): adjusted
    // evenness of genome coverage over the top surviving hit + within-margin
    // ties per read, so a species' coverage cannot be padded by positions of
    // reads it would never win. Tie-capped reads DO contribute: like the
    // breadth gate, this judges the shape of the evidence, which capping
    // would distort rather than protect (see creditReads).
    bool applyCoverageGate() {
        const uint32_t S = speciesCount();
        std::vector<std::vector<uint8_t>> bins(S);
        std::vector<uint64_t> readCnt(S, 0);
        std::vector<uint64_t> readLen(S, 0);

        CandidateDBEntry entry;
        for (size_t i = 0; i < entryCount; ++i) {
            if (!reader.getByIndex(i, entry, 0)) {
                continue;
            }
            // Pass 1: tie-set size among the surviving candidates.
            float tieThreshold = 0.0f;
            size_t withinMargin = 0;
            for (const SpeciesCandidate &candidate : entry.candidates) {
                const auto it = spIndex.find(candidate.speciesId);
                if (it == spIndex.end() || !alive[it->second] || !candidatePasses(candidate)) {
                    continue;
                }
                if (withinMargin == 0) {
                    tieThreshold = candidate.idScore
                        * tieMarginFactor(candidate.idScore, par.tieRatio);
                } else if (candidate.idScore <= tieThreshold) {
                    break;
                }
                ++withinMargin;
            }
            if (withinMargin == 0) {
                continue;
            }
            // Pass 2: accumulate the within-margin candidates' positions.
            size_t credited = 0;
            for (const SpeciesCandidate &candidate : entry.candidates) {
                const auto it = spIndex.find(candidate.speciesId);
                if (it == spIndex.end() || !alive[it->second] || !candidatePasses(candidate)) {
                    continue;
                }
                if (!candidate.kmerPositions.empty()) {
                    const uint32_t s = it->second;
                    if (bins[s].empty()) {
                        bins[s].resize(COVERAGE_BIN_COUNT, 0);
                    }
                    for (const uint16_t pos : candidate.kmerPositions) {
                        if (bins[s][pos] < 255) {
                            bins[s][pos]++;
                        }
                    }
                    readCnt[s] += 1;
                    readLen[s] += entry.queryLength;
                }
                if (++credited == withinMargin) {
                    break;
                }
            }
        }

        bool removedAny = false;
        for (uint32_t s = 0; s < S; ++s) {
            if (!alive[s] || readCnt[s] == 0 || spGenomeSize[s] == 0) {
                continue; // no positions / no genome size -> not evaluable
            }
            const CovMetric metric =
                computeCoverageMetric(bins[s], readCnt[s], readLen[s], spGenomeSize[s]);
            if (metric.adjustedEvenness < static_cast<double>(par.minAdjEvenness)) {
                alive[s] = 0;
                ++removed.evenness;
                removedAny = true;
            }
        }
        return removedAny;
    }

    void printSummary() const {
        std::cout << "Distinct species       : " << distinctSpecies << std::endl;
        std::cout << "Credited gate rounds   : " << creditedRounds << std::endl;
        if (par.minAdjEvenness > 0.0f) {
            std::cout << "Coverage gate rounds   : " << coverageRounds << std::endl;
        }
        std::cout << "Uniqueness rounds      : " << uniquenessRounds << std::endl;
        if (par.minUniqAdjEvenness > 0.0f) {
            std::cout << "Uniq-evenness rounds   : " << uniqEvennessRounds << std::endl;
        }
        std::cout << "Species removed (score)     : " << removed.score << std::endl;
        std::cout << "Species removed (count)     : " << removed.count << std::endl;
        std::cout << "Species removed (uniqueness): " << removed.uniqueRatio << std::endl;
        std::cout << "Species removed (unique-top): " << removed.uniqueTop << std::endl;
        std::cout << "Species removed (uniq-score): " << removed.uniqueAvg << std::endl;
        std::cout << "Species removed (loci-frac) : " << removed.lociFrac << std::endl;
        std::cout << "Species removed (uniq-even) : " << removed.uniqEvenness << std::endl;
        std::cout << "Species removed (uniq-breadth): " << removed.uniqueBreadth << std::endl;
        std::cout << "Species removed (no reads)  : " << removed.noReads << std::endl;
        std::cout << "Species removed (breadth)   : " << removed.breadth << std::endl;
        std::cout << "Species removed (evenness)  : " << removed.evenness << std::endl;

        std::vector<uint32_t> survivors;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (alive[s]) survivors.push_back(s);
        }
        std::cout << "Species kept                : " << survivors.size() << std::endl;

        // Per-species report of survivors under the final assignment.
        std::sort(survivors.begin(), survivors.end(), [this](uint32_t a, uint32_t b) {
            return creditCnt[a] != creditCnt[b] ? creditCnt[a] > creditCnt[b]
                                                : spTaxId[a] < spTaxId[b];
        });
        std::cout << "species\ttopHitReads\tavgScore\tuniqueTop\tuniqueRatio" << std::endl;
        for (size_t r = 0; r < survivors.size() && r < MAX_REPORT_ROWS; ++r) {
            const uint32_t s = survivors[r];
            const uint64_t c = creditCnt[s];
            // Same uniqueness denominator the gate used: capped reads included
            // when the tie cap is on.
            const uint64_t cAll = tieCap > 0 ? tieAwareCnt[s] : c;
            std::cout << spTaxId[s] << '\t' << c << '\t'
                      << (c > 0 ? scoreSum[s] / static_cast<double>(c) : 0.0) << '\t'
                      << uniqueCnt[s] << '\t'
                      << (cAll > 0 ? static_cast<double>(uniqueCnt[s]) / static_cast<double>(cAll) : 0.0)
                      << std::endl;
        }
        if (survivors.size() > MAX_REPORT_ROWS) {
            std::cout << "... (" << (survivors.size() - MAX_REPORT_ROWS) << " more kept species)" << std::endl;
        }
    }

    CandidateDBReader &reader;
    const size_t entryCount;
    const LocalParameters &par;
    const bool useEvalue;
    const float logMaxE;
    const size_t tieCap; // --max-tie-credit, 0 = off
    bool useLociFracGate = false;

    // Per-read candidate hits, best-first, as one flat CSR array.
    std::vector<Hit> hits;
    std::vector<uint64_t> readOffset; // entryCount + 1 offsets into hits

    // Species tables (dense index <-> TaxID).
    std::unordered_map<TaxID, uint32_t> spIndex;
    std::vector<TaxID> spTaxId;
    std::vector<uint64_t> spGenomeSize; // 0 = unknown
    std::vector<int> spWindowCnt;       // genomeWindowCount, 0 = unknown
    std::vector<uint8_t> alive;
    size_t distinctSpecies = 0;

    // Per-round crediting stats (rebuilt by creditReads).
    std::vector<double> scoreSum;        // idScore sum over credited reads
    std::vector<uint64_t> creditCnt;     // credited reads (top hit + ties)
    std::vector<uint64_t> tieAwareCnt;   // creditCnt + tie-capped reads (uniqueness denominator)
    std::vector<uint64_t> uniqueCnt;     // reads where sp is the sole top (no tie)
    std::vector<double> uniqueScoreSum;  // idScore sum over those sole-winner reads
    std::vector<uint64_t> lociCnt;       // credited reads whose hit carries a position
    std::vector<uint32_t> uniqueLoci;            // positioned sole-winner reads (n)
    std::vector<std::bitset<256>> uniqueWindows; // windows their loci occupy (k)
    std::vector<uint32_t> creditedLoci;            // positioned credited reads (n)
    std::vector<std::bitset<256>> creditedWindows; // windows their loci occupy (k)

    struct {
        size_t noReads = 0, score = 0, count = 0, uniqueRatio = 0, uniqueTop = 0;
        size_t uniqueAvg = 0, lociFrac = 0, uniqueBreadth = 0;
        size_t breadth = 0, uniqEvenness = 0, evenness = 0;
    } removed;
    size_t creditedRounds = 0, coverageRounds = 0;      // phase 1
    size_t uniquenessRounds = 0, uniqEvennessRounds = 0; // phase 2
};

} // namespace

// filter-candidates
//
// Reads a species-candidate DB (produced by "create-candidates") and writes a NEW
// candidate DB with low-quality species removed (see SpeciesFilter). The input DB
// is left untouched.
int filterCandidates(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();

    par.minAvgScore = 0.25f;
    par.minAdjEvenness = 0.5f;
    par.minCount = 0;
    par.minUniqueRatio = 0.001f;
    par.uniqGateMinReads = 10;
    par.minBreadthRatio = 0.2f;
    par.minUniqueTop = 3;
    par.minUniqueAvgScore = 0.4f;
    par.minLociFrac = 0.05f;
    par.minUniqAdjEvenness = 0.4f;
    par.minUniqueBreadthRatio = 0.1f;
    par.dropEmptied = 1;
    par.tieRatio = 0.99;
    par.minScore = 0.1f;
    par.maxEValue = 0.1;
    par.maxTieCredit = 50;

    setCpuThreadDefault(par);
    par.threads = std::min(par.threads, 64); // filtering gains little past 64 threads

    par.parseParameters(argc, argv, command, true, Parameters::PARSE_ALLOW_EMPTY, 0);

    const std::string inputDb = par.filenames[0];
    const std::string dbDir = par.filenames[1];
    const std::string outputDb = par.filenames[2];

    // Validate input candidate DB (data + index)
    if (!FileUtil::fileExists(inputDb.c_str())) {
        std::cerr << "Error: candidate DB " << inputDb << " is not found." << std::endl;
        return 1;
    }
    const std::string inputIndex = inputDb + ".index";
    if (!FileUtil::fileExists(inputIndex.c_str())) {
        std::cerr << "Error: candidate DB index " << inputIndex << " is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::directoryExists(dbDir.c_str())) {
        std::cerr << "Error: database directory " << dbDir << " is not found." << std::endl;
        return 1;
    }
    if (inputDb == outputDb) {
        std::cerr << "Error: output DB must differ from the input DB." << std::endl;
        return 1;
    }

    // Make sure the output directory exists
    const std::string outParent = FileUtil::dirName(outputDb);
    if (!outParent.empty() && !FileUtil::directoryExists(outParent.c_str())) {
        FileUtil::makeDir(outParent.c_str());
    }

    const int threadCount = par.threads <= 0 ? 1 : par.threads;
#ifdef OPENMP
    omp_set_num_threads(threadCount);
#endif

    CandidateDBReader reader(inputDb, threadCount);
    if (!reader.open(DBReader<unsigned int>::SORT_BY_ID)) {
        std::cerr << "Error: failed to open candidate DB " << inputDb << std::endl;
        return 1;
    }
    const size_t entryCount = reader.size();
    std::cout << "Candidate DB entries   : " << entryCount << std::endl;

    // --- Decide which species to keep ---
    const std::unordered_map<TaxID, uint64_t> sp2genomeSize = loadSpeciesGenomeSizes(dbDir);
    const std::unordered_set<TaxID> keptSpecies =
        SpeciesFilter(reader, entryCount, sp2genomeSize, par).run();

    // --- Pass 2: write the filtered candidate DB ---
    CandidateDBWriter writer(outputDb, static_cast<unsigned int>(threadCount), 0);
    writer.open();

    // How to handle a read whose candidate species are all removed:
    //   --drop-emptied 1 : leave it empty -> unclassified (blunt, loses higher-rank recall)
    //   --drop-emptied 0 : keep it at its higher-rank LCA if it had >=2 tied species
    //                      (rescue), but discard it if it was uniquely mapped to a single
    //                      removed species (no honest fallback -> unclassified).
    const bool useEvalue = par.maxEValue > 0;
    const float logMaxE = useEvalue ? static_cast<float>(std::log(par.maxEValue)) : 0.0f;

    std::atomic<size_t> keptCandidateCnt{0};
    std::atomic<size_t> removedCandidateCnt{0};
    std::atomic<size_t> resolvedQueryCnt{0};  // >=1 kept candidate -> resolves among kept
    std::atomic<size_t> rescuedQueryCnt{0};   // all removed but kept at higher-rank LCA
    std::atomic<size_t> discardedQueryCnt{0}; // all removed, no fallback -> unclassified

    if (entryCount > 0) {
#ifdef OPENMP
#pragma omp parallel default(none) shared(par, reader, writer, entryCount, keptSpecies, \
        keptCandidateCnt, removedCandidateCnt, resolvedQueryCnt, rescuedQueryCnt, \
        discardedQueryCnt, useEvalue, logMaxE)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            CandidateDBEntry entry;
            size_t keptLocal = 0, removedLocal = 0;
            size_t resolvedLocal = 0, rescuedLocal = 0, discardedLocal = 0;

            // Same per-candidate cut the gating phase used (--min-score + E-value),
            // so the written DB holds exactly the candidates that were judged.
            const auto passes = [&](const SpeciesCandidate &c) {
                return c.idScore >= par.minScore && !(useEvalue && c.logE > logMaxE);
            };

#ifdef OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
            for (size_t i = 0; i < entryCount; ++i) {
                if (!reader.getByIndex(i, entry, threadIdx)) {
                    continue;
                }

                // Rebuild a Query so we can reuse CandidateDBWriter's serializer.
                Query query;
                query.name = entry.queryName;
                query.queryLength = static_cast<int>(entry.queryLength);
                query.queryLength2 = 0;

                bool anyKept = false;
                for (const SpeciesCandidate &c : entry.candidates) {
                    if (keptSpecies.count(c.speciesId) != 0 && passes(c)) { anyKept = true; break; }
                }

                if (anyKept) {
                    // Case 1: keep the surviving candidates; the read resolves among them.
                    query.speciesCandidates.reserve(entry.candidates.size());
                    for (SpeciesCandidate &c : entry.candidates) {
                        if (keptSpecies.count(c.speciesId) != 0 && passes(c)) {
                            query.speciesCandidates.push_back(std::move(c));
                            ++keptLocal;
                        } else {
                            ++removedLocal;
                        }
                    }
                    ++resolvedLocal;
                } else {
                    // Every candidate was removed (or failed the E-value cut).
                    removedLocal += entry.candidates.size();
                    bool rescue = false;
                    if (par.dropEmptied == 0 && !entry.candidates.empty()) {
                        // Case 2 only when >=2 tied species would form a real higher-rank
                        // LCA; a unique hit to one removed species (Case 3) is discarded.
                        rescue = tieSetDistinctSpecies(entry.candidates, par.tieRatio,
                                                       par.minScore, useEvalue, logMaxE) >= 2;
                    }
                    if (rescue) {
                        query.speciesCandidates.reserve(entry.candidates.size());
                        for (SpeciesCandidate &c : entry.candidates) {
                            if (passes(c)) {
                                query.speciesCandidates.push_back(std::move(c));
                                ++keptLocal;
                                --removedLocal; // written after all, not dropped
                            }
                        }
                        ++rescuedLocal;
                    } else {
                        ++discardedLocal; // Case 3 (or --drop-emptied): unclassified
                    }
                }

                writer.writeQuery(entry.queryId, query, threadIdx, entry.seqMode);
            }

            keptCandidateCnt += keptLocal;
            removedCandidateCnt += removedLocal;
            resolvedQueryCnt += resolvedLocal;
            rescuedQueryCnt += rescuedLocal;
            discardedQueryCnt += discardedLocal;
        }
    }

    writer.close();
    reader.close();

    std::cout << "Candidates kept        : " << keptCandidateCnt.load() << std::endl;
    std::cout << "Candidates removed     : " << removedCandidateCnt.load() << std::endl;
    std::cout << "Reads resolved to kept : " << resolvedQueryCnt.load() << std::endl;
    std::cout << "Reads kept at LCA      : " << rescuedQueryCnt.load()
              << (par.dropEmptied != 0 ? " (disabled by --drop-emptied)" : " (>=2 tied removed species)") << std::endl;
    std::cout << "Reads discarded        : " << discardedQueryCnt.load()
              << " (uniquely mapped to a removed species)" << std::endl;
    std::cout << "Filtered candidate DB written to: " << outputDb << std::endl;
    return 0;
}
