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
#include <cstdlib>
#include <fstream>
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

// Genome sizes come from loadSpeciesGenomeSizes (common.cpp), which checks the
// DB top level and each kmer-lists/<name>/ directory.

// Number of distinct species in a read's tie set: the top candidate plus any
// candidate within its tie margin. Mirrors chooseBestTaxonFromCandidates
// (score-dependent myTieRatio), so we can predict whether classify-candidates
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

// -------- Iterative top-hit average score + read count + genome coverage --------
//
// Iterative because removing a species reshuffles which species is each read's top hit.
// Each round assigns every read to its best surviving candidate -- plus any survivor
// whose idScore ties with it within --tie-ratio -- and scores each species over the
// reads it wins or ties for the top (not an average over all candidate occurrences).
// Crediting near-ties keeps a real species from being dropped when it narrowly loses
// reads to a near-identical sibling; --tie-ratio 1.0 restores strict top-hit-only
// scoring. A species is dropped when no read counts toward it, when its mean idScore
// over those reads is below --min-avg-score, when it counts for fewer than --min-count
// reads, or when its unique-top fraction (reads it wins as the sole top / reads it
// wins) is below --min-unique-ratio -- which removes genome-subset "shadow" species
// that are only ever tied with a true species and would otherwise force genus-level
// LCAs. The uniqueness gate is applied only to species with at least
// --min-unique-count top hits, since the fraction is unreliable on thin evidence.
// --min-unique-top is an absolute floor on sole-winner reads, and
// --min-unique-breadth-ratio additionally requires those sole-winner reads to
// spread over the species' genome (k/E with the same log10P guard as the
// credited-read breadth gate). --max-tie-credit excludes reads whose tie set
// spans more than K surviving species from ALL crediting (score, count,
// uniqueness, breadth): such conserved-region reads carry no species-level
// information yet would inflate every tied species' metrics.
// All active gates are conjunctive (AND). Reads whose winner is dropped are
// rescued onto their next-best survivor. The loop repeats to a fixpoint. Coverage/evenness
// (--min-adj-evenness, needs k-mer positions + genome sizes) is a coarser outer gate:
// after score+count converge it is evaluated once on the survivors, and if it removes
// any species the score+count loop is re-converged. Kept species therefore satisfy all
// active thresholds simultaneously under one consistent assignment.
std::unordered_set<TaxID> filterByScoreAndCoverage(
    CandidateDBReader &reader,
    size_t entryCount,
    const std::unordered_map<TaxID, uint64_t> &sp2genomeSize,
    const LocalParameters &par)
{
    const float minAvgScore = par.minAvgScore;
    const bool useEvalueFilter = par.maxEValue > 0;
    const float logMaxEValue = useEvalueFilter ? static_cast<float>(std::log(par.maxEValue)) : 0.0f;
    const float minAdjEvenness = par.minAdjEvenness;
    const uint64_t minCount = par.minCount < 0 ? 0 : static_cast<uint64_t>(par.minCount);
    const bool useAllHits = par.covUseAllHits != 0;
    const float tieRatio = par.tieRatio; // credit near-ties within this margin (1.0 = strict top hit)
    const float minUniqueRatio = par.minUniqueRatio; // min unique-top fraction (0 = disabled)
    const uint64_t minUniqueCount = par.minUniqueCount < 0 ? 0 : static_cast<uint64_t>(par.minUniqueCount); // min top hits before the ratio gate applies
    const float minBreadthRatio = par.minBreadthRatio; // noise gate: min k/E window breadth of credited reads (0 disables)
    const uint64_t minUniqueTop = par.minUniqueTop < 0 ? 0 : static_cast<uint64_t>(par.minUniqueTop); // min sole-winner reads (0 disables)
    const float minUniqueAvgScore = par.minUniqueAvgScore; // min mean idScore of sole-winner reads (0 disables)
    const float minUniqueBreadthRatio = par.minUniqueBreadthRatio; // min k/E breadth of unique-top reads (0 disables)
    const size_t maxTieCredit = par.maxTieCredit <= 0 ? 0 : static_cast<size_t>(par.maxTieCredit); // reads with a larger tie set credit nothing (0 = off)
    const float minLociFrac = par.minLociFrac; // min positioned fraction of credited reads (0 = off)
    constexpr uint64_t LOCI_FRAC_MIN_READS = 10; // species with fewer credited reads are exempt
    const float minUniqAdjEvenness = par.minUniqAdjEvenness; // min adjusted evenness of unique-top reads (outer gate, 0 = off)
    constexpr uint64_t UNIQ_EVENNESS_MIN_READS = 10; // species with fewer positioned unique-top reads are exempt
    const float minStrongBreadthRatio = par.minStrongBreadthRatio; // min k/E breadth of strong credited reads (0 = off)
    const float strongScoreThr = par.strongScore; // credited read counts as strong at/above this score
    // Significance guard for the breadth gate: a species is only removed when its
    // window deficit is also statistically significant, so species with very few
    // reads (e.g. a single read: log10P = 0) can never be condemned by breadth.
    constexpr double BREADTH_LOG10P_GUARD = -4.0;

    std::cout << "Max. E-value           : " << par.maxEValue
              << (useEvalueFilter ? "" : " (E-value filter disabled)") << std::endl;
    std::cout << "Min. average score     : " << minAvgScore
              << (minAvgScore <= 0.0f ? " (score filter disabled)" : "") << std::endl;
    std::cout << "Min. top-hit reads     : " << minCount
              << (minCount == 0 ? " (count filter disabled)" : "") << std::endl;
    std::cout << "Min. unique-top ratio  : " << minUniqueRatio
              << (minUniqueRatio <= 0.0f ? " (uniqueness filter disabled)" : "") << std::endl;
    if (minUniqueRatio > 0.0f) {
        std::cout << "Min. reads for uniq gate: " << minUniqueCount
                  << " (species with fewer top hits are exempt)" << std::endl;
    }
    std::cout << "Min. unique-top reads  : " << minUniqueTop
              << (minUniqueTop == 0 ? " (unique-top count filter disabled)" : "") << std::endl;
    std::cout << "Min. unique avg score  : " << minUniqueAvgScore
              << (minUniqueAvgScore <= 0.0f ? " (unique-score gate disabled)" : "") << std::endl;
    std::cout << "Min. unique breadth    : " << minUniqueBreadthRatio
              << (minUniqueBreadthRatio <= 0.0f ? " (unique-breadth gate disabled)" : " (with log10P < -4)") << std::endl;
    std::cout << "Min. adjusted evenness : " << minAdjEvenness
              << (minAdjEvenness <= 0.0f ? " (coverage filter disabled)" : "") << std::endl;
    std::cout << "Min. breadth ratio     : " << minBreadthRatio
              << (minBreadthRatio <= 0.0f ? " (breadth gate disabled)" : " (with log10P < -4)") << std::endl;
    std::cout << "Min. uniq adj evenness : " << minUniqAdjEvenness
              << (minUniqAdjEvenness <= 0.0f ? " (uniq-evenness gate disabled)" : " (>=10 positioned unique reads only)") << std::endl;
    std::cout << "Min. strong breadth    : " << minStrongBreadthRatio
              << (minStrongBreadthRatio <= 0.0f ? " (strong-breadth gate disabled)" : " (with log10P < -4)") << std::endl;
    if (minStrongBreadthRatio > 0.0f) {
        std::cout << "Strong score threshold : " << strongScoreThr << std::endl;
    }
    std::cout << "Min. positioned frac   : " << minLociFrac
              << (minLociFrac <= 0.0f ? " (loci-frac gate disabled)" : " (>=10 credited reads only)") << std::endl;
    std::cout << "Max. tie-set to credit : " << maxTieCredit
              << (maxTieCredit == 0 ? " (no tie-set cap)" : " (larger tie sets credit no species)") << std::endl;
    std::cout << "Score tie ratio        : " << tieRatio
              << (tieRatio >= 1.0f ? " (top hit per read only)" : " (credit hits within margin of the top)") << std::endl;
    std::cout << "Coverage aggregation   : " << (useAllHits ? "all candidate hits" : "top hit per read only") << std::endl;

    // --- Load each read's candidate (speciesId, idScore, locus) list once, best-first ---
    // Score and count are then iterated in RAM; the single locus per candidate
    // feeds the breadth (noise) gate. Full k-mer positions are not retained;
    // coverage/evenness is recomputed by re-reading the DB only when its gate runs.
    struct CandidateHit {
        TaxID sp;
        float score;
        uint16_t locus; // coverageLocus of the candidate's position bins (0 = none)
        bool strong;    // score (span-normalized for --seq-mode 3 records) >= --strong-score
    };
    std::vector<std::vector<CandidateHit>> reads(entryCount);
    std::unordered_set<TaxID> alive;
    bool anyPositions = false; // auto-disables the loci-frac gate on position-less DBs
    {
        CandidateDBEntry entry;
        for (size_t i = 0; i < entryCount; ++i) {
            if (!reader.getByIndex(i, entry, 0)) {
                continue;
            }
            std::vector<CandidateHit> &r = reads[i];
            r.reserve(entry.candidates.size());
            for (const SpeciesCandidate &candidate : entry.candidates) {
                if (useEvalueFilter && candidate.logE > logMaxEValue) {
                    continue; // same E-value cut classify-candidates applies
                }
                const uint16_t locus = coverageLocus(candidate.kmerPositions);
                anyPositions = anyPositions || (locus != 0);
                const float strongBasis = entry.seqMode == 3
                    ? spanNormalizedScore(candidate.idScore,
                                          static_cast<int>(entry.queryLength),
                                          static_cast<int>(candidate.coveredSpan))
                    : candidate.idScore;
                r.push_back({candidate.speciesId, candidate.idScore, locus,
                             strongBasis >= strongScoreThr});
                alive.insert(candidate.speciesId);
            }
        }
    }
    const bool useLociFracGate = minLociFrac > 0.0f && anyPositions;
    if (minLociFrac > 0.0f && !anyPositions) {
        std::cout << "Note: --min-loci-frac ignored (candidate DB carries no k-mer positions)." << std::endl;
    }
    const size_t distinctSpecies = alive.size();

    // Per-species score/count from the most recent assignment (kept for reporting).
    std::unordered_map<TaxID, double> speciesScoreSum;
    std::unordered_map<TaxID, uint64_t> speciesScoreCount;
    std::unordered_map<TaxID, uint64_t> speciesUniqueCount; // reads where sp is the sole top (no tie)
    std::unordered_map<TaxID, double> speciesUniqueScoreSum; // idScore sum over those sole-winner reads
    std::unordered_map<TaxID, uint64_t> speciesLociCount; // credited reads whose hit carries a position
    std::unordered_map<TaxID, uint32_t> speciesStrongLoci;           // strong credited reads with a position
    std::unordered_map<TaxID, std::bitset<256>> speciesStrongWindows; // windows their loci occupy
    // Unique-top breadth (--min-unique-breadth-ratio): one locus per sole-winner read.
    std::unordered_map<TaxID, uint32_t> speciesUniqueLoci;
    std::unordered_map<TaxID, std::bitset<256>> speciesUniqueWindows;
    size_t removedByScore = 0, removedByCount = 0, removedByNoReads = 0, removedByEvenness = 0, removedByUniqueRatio = 0;
    size_t removedByBreadth = 0, removedByUniqueTop = 0, removedByUniqueBreadth = 0;
    size_t removedByUniqueAvg = 0;
    size_t removedByLociFrac = 0;
    size_t removedByStrongBreadth = 0, removedByUniqEvenness = 0;
    size_t uniqEvennessRounds = 0;
    size_t scoreRounds = 0, coverageRounds = 0, breadthRounds = 0;

    // Iterate to a fixpoint: reassign each read to its best surviving candidate,
    // rescore, and drop species below threshold. Coverage/evenness is a coarser
    // outer gate that re-converges the score+count loop whenever it removes a
    // species (removal reshuffles which species is each read's top hit).
    while (true) {
        // ---- Inner loop: top-hit score + count to a fixpoint ----
        while (true) {
            speciesScoreSum.clear();
            speciesScoreCount.clear();
            speciesUniqueCount.clear();
            speciesUniqueScoreSum.clear();
            speciesLociCount.clear();
            speciesStrongLoci.clear();
            speciesStrongWindows.clear();
            speciesUniqueLoci.clear();
            speciesUniqueWindows.clear();
            for (const std::vector<CandidateHit> &r : reads) {
                // Pass 1: top surviving hit and the size of its tie set.
                float bestScore = -1.0f;
                float tieThreshold = -1.0f; // bestScore * tieMarginFactor, set once the top is known
                TaxID topSp = 0;
                uint16_t topLocus = 0;
                size_t withinMargin = 0;
                for (const CandidateHit &hit : r) {
                    if (alive.count(hit.sp) == 0) {
                        continue; // dropped species do not contribute
                    }
                    if (bestScore < 0.0f) {
                        bestScore = hit.score; // best-first: first survivor is the top hit
                        topSp = hit.sp;
                        topLocus = hit.locus;
                        // Same scaled tie margin as classify-candidates' chooseBestTaxonFromCandidates,
                        // so "unique top here" matches "resolves to one species there".
                        tieThreshold = bestScore * tieMarginFactor(bestScore, tieRatio);
                    } else if (hit.score <= tieThreshold) {
                        // best-first: this and all later survivors are outside the tie margin.
                        break;
                    }
                    ++withinMargin;
                }
                // --max-tie-credit: a read tied across more than K surviving species
                // carries no species-level information and credits nobody. Evaluated
                // per round: as species are removed, a capped read's tie set can
                // shrink below K and the read regains its vote.
                if (withinMargin == 0
                    || (maxTieCredit > 0 && withinMargin > maxTieCredit)) {
                    continue;
                }
                // Pass 2: credit the top hit plus any near-tie above the margin, so a
                // real species is not dropped for narrowly losing reads to a
                // near-identical sibling.
                size_t credited = 0;
                for (const CandidateHit &hit : r) {
                    if (alive.count(hit.sp) == 0) {
                        continue;
                    }
                    speciesScoreSum[hit.sp] += hit.score;
                    speciesScoreCount[hit.sp] += 1;
                    if (hit.locus != 0) {
                        speciesLociCount[hit.sp] += 1;
                        if (minStrongBreadthRatio > 0.0f && hit.strong) {
                            speciesStrongLoci[hit.sp] += 1;
                            speciesStrongWindows[hit.sp].set(hit.locus >> 8);
                        }
                    }
                    if (++credited == withinMargin) {
                        break;
                    }
                }
                // Unique top: exactly one surviving species is within the tie margin,
                // i.e. the top hit has no tie. A genome-subset "shadow" species is
                // always tied with its true species, so it wins reads but almost
                // never uniquely -> a near-zero unique fraction flags it.
                if (withinMargin == 1) {
                    speciesUniqueCount[topSp] += 1;
                    speciesUniqueScoreSum[topSp] += bestScore;
                    if (minUniqueBreadthRatio > 0.0f && topLocus != 0) {
                        speciesUniqueLoci[topSp] += 1;
                        speciesUniqueWindows[topSp].set(topLocus >> 8);
                    }
                }
            }

            std::vector<TaxID> toRemove;
            for (const TaxID sp : alive) {
                const auto cntIt = speciesScoreCount.find(sp);
                const uint64_t c = (cntIt == speciesScoreCount.end()) ? 0 : cntIt->second;
                if (c == 0) {                       // no longer any read's top hit
                    toRemove.push_back(sp);
                    ++removedByNoReads;
                    continue;
                }
                const double avg = speciesScoreSum[sp] / static_cast<double>(c);
                if (minAvgScore > 0.0f && avg < static_cast<double>(minAvgScore)) {
                    toRemove.push_back(sp);
                    ++removedByScore;
                    continue;
                }
                if (minCount > 0 && c < minCount) {
                    toRemove.push_back(sp);
                    ++removedByCount;
                    continue;
                }
                // Only judge uniqueness with enough top hits; the unique fraction is
                // unreliable on thin evidence, so species with fewer are exempt.
                if (minUniqueRatio > 0.0f && c >= minUniqueCount) {
                    const auto uIt = speciesUniqueCount.find(sp);
                    const uint64_t u = (uIt == speciesUniqueCount.end()) ? 0 : uIt->second;
                    const double uniqueFraction = static_cast<double>(u) / static_cast<double>(c);
                    if (uniqueFraction < static_cast<double>(minUniqueRatio)) {
                        toRemove.push_back(sp);
                        ++removedByUniqueRatio;
                        continue;
                    }
                }
                // Absolute unique-evidence floor: a species nobody ever picks as the
                // sole best explanation of a read has no exclusive evidence at all.
                if (minUniqueTop > 0) {
                    const auto uIt = speciesUniqueCount.find(sp);
                    const uint64_t u = (uIt == speciesUniqueCount.end()) ? 0 : uIt->second;
                    if (u < minUniqueTop) {
                        toRemove.push_back(sp);
                        ++removedByUniqueTop;
                        continue;
                    }
                }
                // Anchor quality: the mean idScore of the reads this species wins as
                // the sole candidate. High-scoring ties cannot prop this up, so a
                // species whose only exclusive evidence is junk fails here even when
                // its credited average passes. Batch-safe: removals only convert
                // high-scoring ties into unique reads, so a survivor's unique average
                // can only rise in later rounds. Not evaluable without unique reads.
                if (minUniqueAvgScore > 0.0f) {
                    const auto uIt = speciesUniqueCount.find(sp);
                    if (uIt != speciesUniqueCount.end() && uIt->second > 0) {
                        const double uniqueAvg = speciesUniqueScoreSum[sp] / static_cast<double>(uIt->second);
                        if (uniqueAvg < static_cast<double>(minUniqueAvgScore)) {
                            toRemove.push_back(sp);
                            ++removedByUniqueAvg;
                            continue;
                        }
                    }
                }
                // Positioned fraction: a truly present organism always hits the shared
                // backbone of its representative genome at some rate (positions exist
                // only on the representative). A species whose credited reads are
                // (almost) all position-less matched exclusively non-representative
                // strain content -- another organism's sequence in that assembly
                // (contamination/HGT/mislabel). Observed floor for true species is
                // ~0.07, so thresholds of 0.02-0.05 are safe.
                if (useLociFracGate && c >= LOCI_FRAC_MIN_READS) {
                    const auto lIt = speciesLociCount.find(sp);
                    const uint64_t lc = (lIt == speciesLociCount.end()) ? 0 : lIt->second;
                    if (static_cast<double>(lc) / static_cast<double>(c) < static_cast<double>(minLociFrac)) {
                        toRemove.push_back(sp);
                        ++removedByLociFrac;
                        continue;
                    }
                }
                // Strong-read breadth: a relative of a database-absent organism keeps
                // broad weak coverage while its strong (near-exact) reads collapse
                // into the regions it shares with the absent organism. Same k/E model
                // and log10P guard as the credited-read breadth gate; species with no
                // strong positioned reads are not evaluable here.
                if (minStrongBreadthRatio > 0.0f) {
                    const auto slIt = speciesStrongLoci.find(sp);
                    const auto gsIt = sp2genomeSize.find(sp);
                    if (slIt != speciesStrongLoci.end() && slIt->second > 0
                        && gsIt != sp2genomeSize.end() && gsIt->second > 0) {
                        const int windowCnt = genomeWindowCount(gsIt->second);
                        if (windowCnt >= 2) {
                            const uint32_t sn = slIt->second;
                            const int sk = static_cast<int>(speciesStrongWindows[sp].count());
                            const double ratio = breadthRatio(windowCnt, sk, sn);
                            if (ratio >= 0.0 && ratio < static_cast<double>(minStrongBreadthRatio)
                                && breadthLog10P(windowCnt, sk, sn) < BREADTH_LOG10P_GUARD) {
                                toRemove.push_back(sp);
                                ++removedByStrongBreadth;
                                continue;
                            }
                        }
                    }
                }
                // Unique-top breadth: does the species' exclusive evidence spread over
                // its own genome? A shadow's unique reads pile into a few divergent
                // regions. Same k/E model and log10P guard as the credited-read
                // breadth gate; species with no unique loci or no genome size are
                // not evaluable here (the gates above decide them).
                if (minUniqueBreadthRatio > 0.0f) {
                    const auto ulIt = speciesUniqueLoci.find(sp);
                    const auto gsIt = sp2genomeSize.find(sp);
                    if (ulIt != speciesUniqueLoci.end() && ulIt->second > 0
                        && gsIt != sp2genomeSize.end() && gsIt->second > 0) {
                        const int windowCnt = genomeWindowCount(gsIt->second);
                        if (windowCnt >= 2) {
                            const uint32_t un = ulIt->second;
                            const int uk = static_cast<int>(speciesUniqueWindows[sp].count());
                            const double ratio = breadthRatio(windowCnt, uk, un);
                            if (ratio >= 0.0 && ratio < static_cast<double>(minUniqueBreadthRatio)
                                && breadthLog10P(windowCnt, uk, un) < BREADTH_LOG10P_GUARD) {
                                toRemove.push_back(sp);
                                ++removedByUniqueBreadth;
                                continue;
                            }
                        }
                    }
                }
            }
            if (toRemove.empty()) {
                break;
            }
            for (const TaxID sp : toRemove) {
                alive.erase(sp);
            }
            ++scoreRounds;
        }

        // ---- Outer gate: breadth of credited reads (noise gate) ----
        // Contamination-/shared-region-type species pile their reads into a few
        // genome regions regardless of score; a species with a biological signal
        // (true or relative) spreads over the genome. Remove a species when its
        // credited reads' one-locus-per-read window occupancy is below
        // --min-breadth-ratio of the uniform-placement expectation AND the
        // deficit is significant (log10P guard protects small read counts).
        if (minBreadthRatio > 0.0f) {
            struct BreadthStats {
                uint32_t lociReads = 0;    // credited reads with a locus (n)
                std::bitset<256> windows;  // distinct windows (locus >> 8) they occupy (k)
            };
            std::unordered_map<TaxID, BreadthStats> breadthBySpecies;
            for (const std::vector<CandidateHit> &r : reads) {
                // Same crediting as the score gate: top surviving hit + ties,
                // skipping reads over the --max-tie-credit cap.
                float bestScore = -1.0f;
                float tieThreshold = -1.0f;
                size_t withinMargin = 0;
                for (const CandidateHit &hit : r) {
                    if (alive.count(hit.sp) == 0) {
                        continue;
                    }
                    if (bestScore < 0.0f) {
                        bestScore = hit.score;
                        tieThreshold = bestScore * tieMarginFactor(bestScore, tieRatio);
                    } else if (hit.score <= tieThreshold) {
                        break;
                    }
                    ++withinMargin;
                }
                if (withinMargin == 0
                    || (maxTieCredit > 0 && withinMargin > maxTieCredit)) {
                    continue;
                }
                size_t credited = 0;
                for (const CandidateHit &hit : r) {
                    if (alive.count(hit.sp) == 0) {
                        continue;
                    }
                    if (hit.locus != 0) {
                        BreadthStats &st = breadthBySpecies[hit.sp];
                        st.lociReads += 1;
                        st.windows.set(hit.locus >> 8);
                    }
                    if (++credited == withinMargin) {
                        break;
                    }
                }
            }

            std::vector<TaxID> toRemove;
            for (const TaxID sp : alive) {
                const auto it = breadthBySpecies.find(sp);
                if (it == breadthBySpecies.end()) {
                    continue; // no loci -> breadth not evaluable
                }
                const auto gsIt = sp2genomeSize.find(sp);
                if (gsIt == sp2genomeSize.end() || gsIt->second == 0) {
                    continue; // no genome size -> breadth not evaluable
                }
                const int windowCnt = genomeWindowCount(gsIt->second);
                if (windowCnt < 2) {
                    continue;
                }
                const uint32_t n = it->second.lociReads;
                const int k = static_cast<int>(it->second.windows.count());
                const double W = static_cast<double>(windowCnt);
                const double E = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(n)));
                const double ratio = E > 0.0 ? static_cast<double>(k) / E : 1.0;
                if (ratio < static_cast<double>(minBreadthRatio)
                    && breadthLog10P(windowCnt, k, n) < BREADTH_LOG10P_GUARD) {
                    toRemove.push_back(sp);
                    ++removedByBreadth;
                }
            }
            if (!toRemove.empty()) {
                for (const TaxID sp : toRemove) {
                    alive.erase(sp);
                }
                ++breadthRounds;
                continue; // removals reshuffle top hits -> re-converge score+count
            }
        }

        // ---- Outer gate: adjusted evenness of unique-top reads ----
        // Full k-mer positions are not retained in RAM, so re-read the DB on the
        // current survivors: for each read whose tie set is exactly one surviving
        // species, accumulate the winner's positions and judge the evenness of
        // that exclusive evidence. Removals reshuffle ties -> re-converge.
        if (minUniqAdjEvenness > 0.0f) {
            std::unordered_map<TaxID, std::vector<uint8_t>> uniqBins;
            std::unordered_map<TaxID, uint64_t> uniqReadCnt;
            std::unordered_map<TaxID, uint64_t> uniqReadLen;
            {
                CandidateDBEntry entry;
                for (size_t i = 0; i < entryCount; ++i) {
                    if (!reader.getByIndex(i, entry, 0)) {
                        continue;
                    }
                    // Top surviving candidate and its tie-set size.
                    const SpeciesCandidate *top = nullptr;
                    float tieThreshold = -1.0f;
                    size_t withinMargin = 0;
                    for (const SpeciesCandidate &candidate : entry.candidates) {
                        if (alive.count(candidate.speciesId) == 0
                            || (useEvalueFilter && candidate.logE > logMaxEValue)) {
                            continue;
                        }
                        if (top == nullptr) {
                            top = &candidate;
                            tieThreshold = candidate.idScore
                                * tieMarginFactor(candidate.idScore, tieRatio);
                        } else if (candidate.idScore <= tieThreshold) {
                            break;
                        }
                        ++withinMargin;
                    }
                    if (top == nullptr || withinMargin != 1 || top->kmerPositions.empty()) {
                        continue; // not a positioned sole winner
                    }
                    std::vector<uint8_t> &bins = uniqBins[top->speciesId];
                    if (bins.empty()) {
                        bins.resize(COVERAGE_BIN_COUNT, 0);
                    }
                    for (const uint16_t pos : top->kmerPositions) {
                        if (bins[pos] < 255) {
                            bins[pos]++;
                        }
                    }
                    uniqReadCnt[top->speciesId] += 1;
                    uniqReadLen[top->speciesId] += entry.queryLength;
                }
            }

            std::vector<TaxID> toRemove;
            for (const TaxID sp : alive) {
                const auto binIt = uniqBins.find(sp);
                if (binIt == uniqBins.end() || uniqReadCnt[sp] < UNIQ_EVENNESS_MIN_READS) {
                    continue; // too little exclusive evidence to judge
                }
                const auto gsIt = sp2genomeSize.find(sp);
                if (gsIt == sp2genomeSize.end() || gsIt->second == 0) {
                    continue;
                }
                const CovMetric metric = computeCoverageMetric(
                    binIt->second, uniqReadCnt[sp], uniqReadLen[sp], gsIt->second);
                if (metric.adjustedEvenness < static_cast<double>(minUniqAdjEvenness)) {
                    toRemove.push_back(sp);
                    ++removedByUniqEvenness;
                }
            }
            if (!toRemove.empty()) {
                for (const TaxID sp : toRemove) {
                    alive.erase(sp);
                }
                ++uniqEvennessRounds;
                continue; // removals reshuffle top hits -> re-converge score+count
            }
        }

        // ---- Outer gate: coverage / adjusted evenness on the current survivors ----
        if (minAdjEvenness <= 0.0f) {
            break; // coverage filter disabled
        }

        std::unordered_map<TaxID, std::vector<uint8_t>> sp2bins;
        std::unordered_map<TaxID, uint64_t> sp2readCnt;
        std::unordered_map<TaxID, uint64_t> sp2readLen;
        {
            CandidateDBEntry entry;
            for (size_t i = 0; i < entryCount; ++i) {
                if (!reader.getByIndex(i, entry, 0)) {
                    continue;
                }
                bool topTaken = false;
                for (const SpeciesCandidate &candidate : entry.candidates) {
                    if (alive.count(candidate.speciesId) == 0
                        || (useEvalueFilter && candidate.logE > logMaxEValue)) {
                        continue; // removed / E-value-failing candidates do not contribute
                    }
                    const bool isTop = !topTaken;
                    topTaken = true;
                    if ((useAllHits || isTop) && !candidate.kmerPositions.empty()) {
                        std::vector<uint8_t> &bins = sp2bins[candidate.speciesId];
                        if (bins.empty()) {
                            bins.resize(COVERAGE_BIN_COUNT, 0);
                        }
                        for (const uint16_t pos : candidate.kmerPositions) {
                            if (bins[pos] < 255) {
                                bins[pos]++;
                            }
                        }
                        sp2readCnt[candidate.speciesId] += 1;
                        sp2readLen[candidate.speciesId] += entry.queryLength;
                    }
                    if (!useAllHits) {
                        break; // top surviving candidate only
                    }
                }
            }
        }

        std::vector<TaxID> toRemove;
        for (const TaxID sp : alive) {
            const auto binIt = sp2bins.find(sp);
            if (binIt == sp2bins.end()) {
                continue; // no k-mer positions -> coverage not evaluable
            }
            const auto gsIt = sp2genomeSize.find(sp);
            if (gsIt == sp2genomeSize.end() || gsIt->second == 0) {
                continue; // no genome size -> skip coverage for this species
            }
            const CovMetric metric = computeCoverageMetric(
                binIt->second, sp2readCnt[sp], sp2readLen[sp], gsIt->second);
            if (metric.adjustedEvenness < static_cast<double>(minAdjEvenness)) {
                toRemove.push_back(sp);
                ++removedByEvenness;
            }
        }
        if (toRemove.empty()) {
            break;
        }
        for (const TaxID sp : toRemove) {
            alive.erase(sp);
        }
        ++coverageRounds;
        // Removing species reshuffles top hits -> re-converge score+count.
    }

    // --- Summary ---
    std::cout << "Distinct species       : " << distinctSpecies << std::endl;
    std::cout << "Score/count rounds     : " << scoreRounds << std::endl;
    if (minBreadthRatio > 0.0f) {
        std::cout << "Breadth gate rounds    : " << breadthRounds << std::endl;
    }
    if (minUniqAdjEvenness > 0.0f) {
        std::cout << "Uniq-evenness rounds   : " << uniqEvennessRounds << std::endl;
    }
    if (minAdjEvenness > 0.0f) {
        std::cout << "Coverage gate rounds   : " << coverageRounds << std::endl;
    }
    std::cout << "Species removed (score)     : " << removedByScore << std::endl;
    std::cout << "Species removed (count)     : " << removedByCount << std::endl;
    std::cout << "Species removed (uniqueness): " << removedByUniqueRatio << std::endl;
    std::cout << "Species removed (unique-top): " << removedByUniqueTop << std::endl;
    std::cout << "Species removed (uniq-score): " << removedByUniqueAvg << std::endl;
    std::cout << "Species removed (loci-frac) : " << removedByLociFrac << std::endl;
    std::cout << "Species removed (strong-br) : " << removedByStrongBreadth << std::endl;
    std::cout << "Species removed (uniq-even) : " << removedByUniqEvenness << std::endl;
    std::cout << "Species removed (uniq-breadth): " << removedByUniqueBreadth << std::endl;
    std::cout << "Species removed (no reads)  : " << removedByNoReads << std::endl;
    std::cout << "Species removed (breadth)   : " << removedByBreadth << std::endl;
    std::cout << "Species removed (evenness)  : " << removedByEvenness << std::endl;
    std::cout << "Species kept                : " << alive.size() << std::endl;

    // Per-species report of survivors under the final assignment (capped).
    std::vector<std::pair<TaxID, uint64_t>> survivors;
    survivors.reserve(alive.size());
    for (const TaxID sp : alive) {
        const auto cntIt = speciesScoreCount.find(sp);
        survivors.emplace_back(sp, cntIt == speciesScoreCount.end() ? 0 : cntIt->second);
    }
    std::sort(survivors.begin(), survivors.end(),
              [](const std::pair<TaxID, uint64_t> &a, const std::pair<TaxID, uint64_t> &b) {
                  return a.second > b.second;
              });
    std::cout << "species\ttopHitReads\tavgScore\tuniqueTop\tuniqueRatio" << std::endl;
    for (size_t r = 0; r < survivors.size() && r < MAX_REPORT_ROWS; ++r) {
        const TaxID sp = survivors[r].first;
        const uint64_t c = survivors[r].second;
        const double avg = (c > 0) ? speciesScoreSum[sp] / static_cast<double>(c) : 0.0;
        const auto uIt = speciesUniqueCount.find(sp);
        const uint64_t u = (uIt == speciesUniqueCount.end()) ? 0 : uIt->second;
        const double uRatio = (c > 0) ? static_cast<double>(u) / static_cast<double>(c) : 0.0;
        std::cout << sp << '\t' << c << '\t' << avg << '\t' << u << '\t' << uRatio << std::endl;
    }
    if (survivors.size() > MAX_REPORT_ROWS) {
        std::cout << "... (" << (survivors.size() - MAX_REPORT_ROWS) << " more kept species)" << std::endl;
    }

    return alive;
}

} // namespace

// filter-candidates
//
// Reads a species-candidate DB (produced by "create-candidates") and writes a NEW
// candidate DB with low-quality species removed: iterative top-hit average score,
// read count, uniqueness, and genome-coverage gates (see filterByScoreAndCoverage).
// The input DB is left untouched.
int filterCandidates(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.minAvgScore = 0.0f;
    par.minAdjEvenness = 0.5f;
    par.covUseAllHits = 1;
    par.minCount = 0;
    par.minUniqueRatio = 0.0f;
    par.minUniqueCount = 10;
    par.minBreadthRatio = 0.0f; // noise gate off by default; 0.2 verified safe on benchmark data
    par.minUniqueTop = 0;
    par.minUniqueAvgScore = 0.0f;
    par.minLociFrac = 0.0f;
    par.minUniqAdjEvenness = 0.0f;
    par.minStrongBreadthRatio = 0.0f;
    par.strongScore = 0.9f;
    par.minUniqueBreadthRatio = 0.0f;
    par.dropEmptied = 0;
    par.tieRatio = 0.99;   // matches setClassifyDefaults (classify-candidates)
    par.minScore = 0.0f;   // matches setClassifyDefaults (classify-candidates)
    par.maxEValue = 1;     // matches setClassifyDefaults: filter sees the same candidates classify-candidates will use (-e 0 disables)
    setCpuThreadDefault(par); // default threads = available CPUs (pre-parse so --threads overrides)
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
    std::unordered_set<TaxID> keptSpecies =
        filterByScoreAndCoverage(reader, entryCount, sp2genomeSize, par);

    // --- Pass 2: write the filtered candidate DB (method-agnostic) ---
    CandidateDBWriter writer(outputDb, static_cast<unsigned int>(threadCount), 0);
    writer.open();

    // How to handle a read whose candidate species are all removed:
    //   dropEmptied == 1 : leave it empty -> unclassified (blunt, loses higher-rank recall)
    //   dropEmptied == 0 : keep it at its higher-rank LCA if it had >=2 tied species
    //                      (rescue), but discard it if it was uniquely mapped to a single
    //                      removed species (no honest fallback -> unclassified).
    const bool dropEmptied = par.dropEmptied != 0;
    const float tieRatio = par.tieRatio;
    const float minScore = par.minScore;
    const bool useEvalueFilter = par.maxEValue > 0;
    const float logMaxEValue = useEvalueFilter ? static_cast<float>(std::log(par.maxEValue)) : 0.0f;

    std::atomic<size_t> keptCandidateCnt{0};
    std::atomic<size_t> removedCandidateCnt{0};
    std::atomic<size_t> resolvedQueryCnt{0};  // >=1 kept candidate -> resolves among kept
    std::atomic<size_t> rescuedQueryCnt{0};   // all removed but kept at higher-rank LCA
    std::atomic<size_t> discardedQueryCnt{0}; // all removed, no fallback -> unclassified

    if (entryCount > 0) {
#ifdef OPENMP
#pragma omp parallel default(none) shared(reader, writer, entryCount, keptSpecies, \
        keptCandidateCnt, removedCandidateCnt, resolvedQueryCnt, rescuedQueryCnt, \
        discardedQueryCnt, dropEmptied, tieRatio, minScore, useEvalueFilter, logMaxEValue)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            CandidateDBEntry entry;
            size_t keptLocal = 0, removedLocal = 0;
            size_t resolvedLocal = 0, rescuedLocal = 0, discardedLocal = 0;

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

                auto passes = [&](const SpeciesCandidate &c) {
                    return !(useEvalueFilter && c.logE > logMaxEValue);
                };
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
                    if (!dropEmptied && !entry.candidates.empty()) {
                        // Case 2 only when >=2 tied species would form a real higher-rank
                        // LCA; a unique hit to one removed species (Case 3) is discarded.
                        rescue = tieSetDistinctSpecies(entry.candidates, tieRatio, minScore,
                                                       useEvalueFilter, logMaxEValue) >= 2;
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
              << (dropEmptied ? " (disabled by --drop-emptied)" : " (>=2 tied removed species)") << std::endl;
    std::cout << "Reads discarded        : " << discardedQueryCnt.load()
              << " (uniquely mapped to a removed species)" << std::endl;
    std::cout << "Filtered candidate DB written to: " << outputDb << std::endl;
    return 0;
}
