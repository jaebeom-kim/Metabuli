#include "LocalParameters.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "common.h"
#include "CoverageMetrics.h"
#include "CandidateDBReader.h"
#include "CandidateDBWriter.h"
#include "DBReader.h"
#include "TaxonomyWrapper.h"

#include <algorithm>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#ifdef OPENMP
#include <omp.h>
#endif

namespace {

constexpr size_t MAX_REPORT_ROWS = 50;
// idScore sums are accumulated in 32.32 fixed point: integer sums are
// order-independent, so parallel crediting is bitwise deterministic for any
// thread count (double sums are not: float addition order changes rounding).
// double(float) * 2^32 is exact for scores >= 2^-8, which --min-score ensures.
constexpr double SCORE_FX = 4294967296.0; // 2^32

inline uint64_t scoreToFx(float s) {
    return static_cast<uint64_t>(static_cast<double>(s) * SCORE_FX);
}

inline double secondsSince(const std::chrono::steady_clock::time_point &t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
// Fraction-based gates are unreliable on thin evidence; species below these
// read counts are exempt from the loci-frac / uniq-evenness gates.
constexpr uint64_t LOCI_FRAC_MIN_READS = 10;
constexpr uint64_t UNIQ_EVENNESS_MIN_READS = 10;
// Significance guard for the breadth gates: a species is only removed when its
// window deficit is also statistically significant, so species with very few
// reads (e.g. a single read: log10P = 0) can never be condemned by breadth.
constexpr double BREADTH_LOG10P_GUARD = -4.0;
// Genus-relative uniqueness gate: a genus is only judged when its best species
// holds at least this many unique-top reads (the ratio is noise below that).
constexpr uint64_t GENUS_ANCHOR_MIN_UNIQ = 50;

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
                  const std::unordered_map<TaxID, uint64_t> &sp2genomeSize,
                  const LocalParameters &par,
                  const TaxonomyWrapper *taxonomy = nullptr)
        : reader(reader), entryCount(reader.size()), par(par),
          useEvalue(par.maxEValue > 0),
          logMaxE(useEvalue ? static_cast<float>(std::log(par.maxEValue)) : 0.0f),
          tieCap(par.maxTieCredit <= 0 ? 0 : static_cast<size_t>(par.maxTieCredit)) {
        loadHits(sp2genomeSize);
        buildGenusMap(taxonomy);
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
                if ((par.minBreadthRatio > 0.0f || par.minAdjEvenness > 0.0f
                     || (par.strongScore > 0.0f
                         && (par.minStrongLociFrac > 0.0f || par.minStrongBreadthRatio > 0.0f)))
                    && applyCreditedDistributionGates()) {
                    ++coverageRounds;
                    continue;
                }
                break;
            }
            // Phase 2: the genus-relative gate fires BEFORE the uniqueness
            // gates. Judged early it can only under-remove (the genus
            // champion's unique count is suppressed too, so ratios run high),
            // and the loop catches stragglers later; the uniqueness gates
            // judged early OVER-remove (a species' unique ratio is suppressed
            // while its genus-mates still hold its reads in ties), and
            // removals are irreversible. Killing satellites first releases
            // their reads and rehabilitates the suppressed real species.
            if (par.minGenusUniqRatio > 0.0f && applyGenusUniqGate()) {
                ++genusUniqRounds;
                continue;
            }
            // Phase 3: uniqueness gates, judged on assignments where the
            // genus gate has already had its pass.
            if (applyUniquenessGates()) {
                ++uniquenessRounds;
                continue;
            }
            if ((par.minUniqueBreadthRatio > 0.0f || par.minUniqAdjEvenness > 0.0f
                 || (par.strongScore > 0.0f && par.minStrongUniqBreadthRatio > 0.0f))
                && applyUniqueDistributionGates()) {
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
    // by dense species indices. Only the per-candidate cut is applied here,
    // matching the candidates classify-candidates will consider. Full k-mer
    // positions are not retained (one coverageLocus per candidate feeds the
    // breadth gates); the evenness gates re-read the DB when they run.
    //
    // Parallel over fixed read chunks; deterministic for any thread count:
    // chunk buffers are concatenated in chunk (= read) order, and species get
    // dense indices in sorted-TaxID order rather than first-appearance order.
    void loadHits(const std::unordered_map<TaxID, uint64_t> &sp2genomeSize) {
        const auto t0 = std::chrono::steady_clock::now();
        struct RawHit {
            TaxID sp;
            float score;
            uint16_t locus;
        };
        constexpr size_t CHUNK = 8192;
        const size_t chunkCnt = (entryCount + CHUNK - 1) / CHUNK;
        std::vector<std::vector<RawHit>> chunkHits(chunkCnt);
        readOffset.assign(entryCount + 1, 0); // [i + 1] holds read i's hit count first
        bool anyPositions = false;

#ifdef OPENMP
#pragma omp parallel reduction(||: anyPositions)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            CandidateDBEntry entry;
#ifdef OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (size_t c = 0; c < chunkCnt; ++c) {
                std::vector<RawHit> &out = chunkHits[c];
                const size_t readEnd = std::min(entryCount, (c + 1) * CHUNK);
                for (size_t i = c * CHUNK; i < readEnd; ++i) {
                    if (!reader.getByIndex(i, entry, threadIdx)) {
                        continue;
                    }
                    size_t cnt = 0;
                    for (const SpeciesCandidate &candidate : entry.candidates) {
                        if (!candidatePasses(candidate)) {
                            continue;
                        }
                        const uint16_t locus = coverageLocus(candidate.kmerPositions);
                        anyPositions = anyPositions || (locus != 0);
                        out.push_back({candidate.speciesId, candidate.idScore, locus});
                        ++cnt;
                    }
                    readOffset[i + 1] = cnt;
                }
            }
        }

        // Dense species indices in sorted-TaxID order (thread-count-invariant).
        for (const std::vector<RawHit> &ch : chunkHits) {
            for (const RawHit &h : ch) {
                if (spIndex.emplace(h.sp, 0u).second) {
                    spTaxId.push_back(h.sp);
                }
            }
        }
        std::sort(spTaxId.begin(), spTaxId.end());
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            spIndex[spTaxId[s]] = s;
        }

        // CSR offsets (prefix sum), then place each chunk at its final range.
        for (size_t i = 0; i < entryCount; ++i) {
            readOffset[i + 1] += readOffset[i];
        }
        hits.resize(readOffset[entryCount]);
#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
        for (size_t c = 0; c < chunkCnt; ++c) {
            Hit *dst = hits.data() + readOffset[c * CHUNK];
            for (const RawHit &h : chunkHits[c]) {
                *dst++ = {spIndex.find(h.sp)->second, h.score, h.locus};
            }
            chunkHits[c].clear();
            chunkHits[c].shrink_to_fit();
        }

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

        hasPositions = anyPositions;
        useLociFracGate = par.minLociFrac > 0.0f && anyPositions;
        if (par.minLociFrac > 0.0f && !anyPositions) {
            std::cout << "Note: --min-loci-frac ignored (candidate DB carries no k-mer positions)." << std::endl;
        }
        loadSec = secondsSince(t0);
    }

    // Per-round crediting stats. Everything is an integer or a bitset (scores
    // in 32.32 fixed point), so merging per-thread copies is order-independent
    // and parallel rounds are bitwise deterministic for any thread count.
    struct CreditAccum {
        std::vector<uint64_t> scoreFx;       // fixed-point idScore sum over credited reads
        std::vector<uint64_t> creditCnt;     // credited reads (top hit + ties)
        std::vector<uint64_t> tieAwareCnt;   // creditCnt + tie-capped reads (uniqueness denominator)
        std::vector<uint64_t> uniqueCnt;     // reads where sp is the sole top (no tie)
        std::vector<uint64_t> uniqueScoreFx; // fixed-point idScore sum over sole-winner reads
        std::vector<uint64_t> lociCnt;       // credited reads whose hit carries a position

        void reset(uint32_t S) {
            scoreFx.assign(S, 0);
            creditCnt.assign(S, 0);
            tieAwareCnt.assign(S, 0);
            uniqueCnt.assign(S, 0);
            uniqueScoreFx.assign(S, 0);
            lociCnt.assign(S, 0);
        }

        void mergeFrom(const CreditAccum &o) {
            const size_t S = scoreFx.size();
            for (size_t s = 0; s < S; ++s) {
                scoreFx[s] += o.scoreFx[s];
                creditCnt[s] += o.creditCnt[s];
                tieAwareCnt[s] += o.tieAwareCnt[s];
                uniqueCnt[s] += o.uniqueCnt[s];
                uniqueScoreFx[s] += o.uniqueScoreFx[s];
                lociCnt[s] += o.lociCnt[s];
            }
        }
    };

    // Credit one read into `a` under the current survivor set.
    void creditOne(size_t i, CreditAccum &a) const {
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
            return;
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
                a.tieAwareCnt[h->sp] += 1;
                if (++counted == withinMargin) {
                    break;
                }
            }
            return;
        }
        // Pass 2: credit the top hit and every near-tie above the margin.
        size_t credited = 0;
        for (const Hit *h = begin; h < end; ++h) {
            if (!alive[h->sp]) {
                continue;
            }
            a.scoreFx[h->sp] += scoreToFx(h->score);
            a.creditCnt[h->sp] += 1;
            if (tieCap > 0) {
                a.tieAwareCnt[h->sp] += 1;
            }
            if (h->locus != 0) {
                a.lociCnt[h->sp] += 1;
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
            a.uniqueCnt[top->sp] += 1;
            a.uniqueScoreFx[top->sp] += scoreToFx(top->score);
        }
    }

    // One crediting round under the current survivor set. Parallel over reads
    // with per-thread accumulators; the merge is order-independent (integers
    // and bitsets only), so the result is identical for any thread count.
    void creditReads() {
        const auto t0 = std::chrono::steady_clock::now();
        const uint32_t S = speciesCount();
#ifdef OPENMP
        const int threadCnt = omp_get_max_threads();
#else
        const int threadCnt = 1;
#endif
        if (threadCnt <= 1 || entryCount < 65536) {
            acc.reset(S);
            for (size_t i = 0; i < entryCount; ++i) {
                creditOne(i, acc);
            }
        } else {
#ifdef OPENMP
            std::vector<CreditAccum> locals(threadCnt);
#pragma omp parallel
            {
                CreditAccum &mine = locals[omp_get_thread_num()];
                mine.reset(S);
#pragma omp for schedule(dynamic, 4096)
                for (size_t i = 0; i < entryCount; ++i) {
                    creditOne(i, mine);
                }
            }
            acc.reset(S);
            for (const CreditAccum &local : locals) {
                if (!local.scoreFx.empty()) { // thread may not have run
                    acc.mergeFrom(local);
                }
            }
#endif
        }
        creditSec += secondsSince(t0);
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
            const uint64_t c = acc.creditCnt[s];
            if (c == 0) {                       // no longer any read's top hit
                alive[s] = 0;
                ++removed.noReads;
                removedAny = true;
                continue;
            }
            if (par.minAvgScore > 0.0f
                && static_cast<double>(acc.scoreFx[s]) / (SCORE_FX * static_cast<double>(c))
                       < static_cast<double>(par.minAvgScore)) {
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
                && static_cast<double>(acc.lociCnt[s]) / static_cast<double>(c)
                       < static_cast<double>(par.minLociFrac)) {
                alive[s] = 0;
                ++removed.lociFrac;
                removedAny = true;
                continue;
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
            const uint64_t cAll = tieCap > 0 ? acc.tieAwareCnt[s] : acc.creditCnt[s];
            if (par.minUniqueRatio > 0.0f
                && cAll >= static_cast<uint64_t>(std::max(par.uniqGateMinReads, 0))
                && static_cast<double>(acc.uniqueCnt[s]) / static_cast<double>(cAll)
                       < static_cast<double>(par.minUniqueRatio)) {
                alive[s] = 0;
                ++removed.uniqueRatio;
                removedAny = true;
                continue;
            }
            // Absolute unique-evidence floor: a species nobody ever picks as
            // the sole best explanation of a read has no exclusive evidence.
            if (par.minUniqueTop > 0 && acc.uniqueCnt[s] < static_cast<uint64_t>(par.minUniqueTop)) {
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
            if (par.minUniqueAvgScore > 0.0f && acc.uniqueCnt[s] > 0
                && static_cast<double>(acc.uniqueScoreFx[s])
                           / (SCORE_FX * static_cast<double>(acc.uniqueCnt[s]))
                       < static_cast<double>(par.minUniqueAvgScore)) {
                alive[s] = 0;
                ++removed.uniqueAvg;
                removedAny = true;
                continue;
            }
        }
        return removedAny;
    }

    // Dense species index -> genus TaxID (0 = no genus rank; exempt from the
    // genus gate). Resolved once; only needed when the genus gate is active.
    void buildGenusMap(const TaxonomyWrapper *taxonomy) {
        if (taxonomy == nullptr || par.minGenusUniqRatio <= 0.0f) {
            return;
        }
        spGenus.assign(spTaxId.size(), 0);
        for (size_t s = 0; s < spTaxId.size(); ++s) {
            const TaxID g = taxonomy->getTaxIdAtRank(spTaxId[s], "genus");
            if (g == 0) {
                continue;
            }
            // getTaxIdAtRank returns the first ancestor at or ABOVE the genus
            // rank; accept it only when it is exactly a genus, so lineages
            // without one (common for viruses) are exempt instead of being
            // grouped at family or higher.
            const TaxonNode *node = taxonomy->taxonNode(g, false);
            if (node != nullptr
                && std::string(taxonomy->getString(node->rankIdx)) == "genus") {
                spGenus[s] = g;
            }
        }
    }

    // Genus-relative uniqueness gate (fires before the uniqueness gates; see
    // run()). A reference-vs-strain shadow of
    // a dominant relative collects genome-wide sole-top reads (wherever its
    // reference is locally closer to the sample's strain than the real
    // species' reference), so it passes every absolute gate -- but its unique
    // mass stays a small fraction of the genus' best. Remove a species whose
    // unique-top count is below --min-genus-uniq-ratio x the genus maximum.
    // The genus' best species (and ties for it) is never removed; genera whose
    // best holds < GENUS_ANCHOR_MIN_UNIQ unique reads are skipped; species
    // with < --uniq-gate-min-reads credited reads are exempt like in the other
    // relative gates; species without a genus are exempt.
    bool applyGenusUniqGate() {
        if (spGenus.empty()) {
            return false;
        }
        // The uniq-gap immunity shields rare-but-real co-members here too: a
        // species at a few percent of its genus champion is numerically
        // indistinguishable from a leak, but decisive/unopposed unique wins
        // certify it is not one.
        const bool immunityOn = par.uniqSoleExempt > 0.0f || par.uniqGapExempt > 0.0f;
        if (immunityOn) {
            collectDistributionStats();
        }
        std::unordered_map<TaxID, uint64_t> genusMax;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s] || spGenus[s] == 0) {
                continue;
            }
            uint64_t &m = genusMax[spGenus[s]];
            m = std::max(m, acc.uniqueCnt[s]);
        }
        const uint64_t minReads = static_cast<uint64_t>(std::max(par.uniqGateMinReads, 0));
        bool removedAny = false;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s] || spGenus[s] == 0) {
                continue;
            }
            const uint64_t mx = genusMax[spGenus[s]];
            if (mx < GENUS_ANCHOR_MIN_UNIQ || acc.uniqueCnt[s] == mx) {
                continue;
            }
            const uint64_t cAll = tieCap > 0 ? acc.tieAwareCnt[s] : acc.creditCnt[s];
            if (cAll < minReads) {
                continue;
            }
            if (immunityOn && uniqGapImmune(s)) {
                continue;
            }
            if (static_cast<double>(acc.uniqueCnt[s])
                    < static_cast<double>(par.minGenusUniqRatio) * static_cast<double>(mx)) {
                alive[s] = 0;
                ++removed.genusUniq;
                removedAny = true;
            }
        }
        return removedAny;
    }

    // ---- Distribution gates: breadth/evenness axes on window counts -------
    //
    // Four axes, each a prosecutor/defender pair judged on one-locus-per-read
    // window counts collected straight from the CSR (no DB re-read):
    //   credited breadth : ratio             vs trimmedRatio
    //   credited evenness: evenness2         vs trimmedEvenness
    //   unique breadth   : uniqBreadthRatio  vs trimmedUniqRatio
    //   unique evenness  : uniqEvenness2     vs trimmedUniqEvenness
    // A species is condemned on an axis only when the prosecutor is below its
    // threshold AND the hot-trimmed defender is below --trim-rescue. Hits
    // pulled from relatives pile into a few conserved hot windows, so a
    // genuine victim's residue turns uniform once those are trimmed
    // (defender high -> rescued), while a shadow stays confined.
    //
    // The uniq-gap immunity (--uniq-sole-exempt / --uniq-gap-exempt) does NOT
    // apply here: decisive unique wins rebut the LEAKAGE null (the genus
    // gate's hypothesis) but not the CONFINEMENT null these gates test --
    // reads from a database-unique island (mobile element, contamination) win
    // unopposed yet prove only the island, not the organism. The defender for
    // genuinely present species here is the trim-rescue (pulled-hit victims
    // keep a uniform residue). The immunity shields the genus gate only.
    //
    // Stats are shared atomic counters (relaxed adds commute), so the pass is
    // parallel AND bitwise deterministic for any thread count.

    static constexpr uint64_t EVENNESS_MIN_READS = 10;

    void collectDistributionStats() {
        const auto t0 = std::chrono::steady_clock::now();
        const uint32_t S = speciesCount();
        if (credWinReads.empty()) {
            credWinReads = std::vector<std::atomic<uint32_t>>(static_cast<size_t>(S) * 256);
            uniqWinReads = std::vector<std::atomic<uint32_t>>(static_cast<size_t>(S) * 256);
            gapHist = std::vector<std::atomic<uint32_t>>(static_cast<size_t>(S) * 101);
            uniqSoleCnt = std::vector<std::atomic<uint64_t>>(S);
            uniqTotCnt = std::vector<std::atomic<uint64_t>>(S);
            if (par.strongScore > 0.0f) {
                strongHitCnt = std::vector<std::atomic<uint64_t>>(S);
                strongLociCnt = std::vector<std::atomic<uint64_t>>(S);
                strongWinReads = std::vector<std::atomic<uint32_t>>(static_cast<size_t>(S) * 256);
                strongUniqWinReads = std::vector<std::atomic<uint32_t>>(static_cast<size_t>(S) * 256);
            }
        }
        for (auto &a : credWinReads) a.store(0, std::memory_order_relaxed);
        for (auto &a : uniqWinReads) a.store(0, std::memory_order_relaxed);
        for (auto &a : gapHist) a.store(0, std::memory_order_relaxed);
        for (auto &a : uniqSoleCnt) a.store(0, std::memory_order_relaxed);
        for (auto &a : uniqTotCnt) a.store(0, std::memory_order_relaxed);
        for (auto &a : strongHitCnt) a.store(0, std::memory_order_relaxed);
        for (auto &a : strongLociCnt) a.store(0, std::memory_order_relaxed);
        for (auto &a : strongWinReads) a.store(0, std::memory_order_relaxed);
        for (auto &a : strongUniqWinReads) a.store(0, std::memory_order_relaxed);

#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 4096)
#endif
        for (size_t i = 0; i < entryCount; ++i) {
            const Hit *begin = hits.data() + readOffset[i];
            const Hit *end = hits.data() + readOffset[i + 1];
            // Top surviving hit and its tie-set size (same walk as creditOne).
            const Hit *top = nullptr;
            float tieThreshold = 0.0f;
            size_t withinMargin = 0;
            for (const Hit *h = begin; h < end; ++h) {
                if (!alive[h->sp]) continue;
                if (top == nullptr) {
                    top = h;
                    tieThreshold = h->score * tieMarginFactor(h->score, par.tieRatio);
                } else if (h->score <= tieThreshold) {
                    break;
                }
                ++withinMargin;
            }
            if (withinMargin == 0) continue;
            // Credited window counts: the whole tie set, capped reads
            // INCLUDED (shape evidence cannot be inflated, only filled in).
            size_t counted = 0;
            for (const Hit *h = begin; h < end; ++h) {
                if (!alive[h->sp]) continue;
                if (h->locus != 0) {
                    credWinReads[static_cast<size_t>(h->sp) * 256 + (h->locus >> 8)]
                        .fetch_add(1, std::memory_order_relaxed);
                }
                if (par.strongScore > 0.0f && h->score >= par.strongScore) {
                    strongHitCnt[h->sp].fetch_add(1, std::memory_order_relaxed);
                    if (h->locus != 0) {
                        strongLociCnt[h->sp].fetch_add(1, std::memory_order_relaxed);
                        strongWinReads[static_cast<size_t>(h->sp) * 256 + (h->locus >> 8)]
                            .fetch_add(1, std::memory_order_relaxed);
                    }
                }
                if (++counted == withinMargin) break;
            }
            if (withinMargin != 1) continue;
            // Unique win: window count + runner-up gap structure. The
            // runner-up is the best OTHER stored hit, dead or alive: the gap
            // measures sequence-level decisiveness, and a hit that only wins
            // because a better candidate was removed is rightly not immune.
            uniqTotCnt[top->sp].fetch_add(1, std::memory_order_relaxed);
            if (top->locus != 0) {
                uniqWinReads[static_cast<size_t>(top->sp) * 256 + (top->locus >> 8)]
                    .fetch_add(1, std::memory_order_relaxed);
                if (par.strongScore > 0.0f && top->score >= par.strongScore) {
                    strongUniqWinReads[static_cast<size_t>(top->sp) * 256 + (top->locus >> 8)]
                        .fetch_add(1, std::memory_order_relaxed);
                }
            }
            const Hit *other = (top != begin) ? begin : (begin + 1 < end ? begin + 1 : nullptr);
            if (other == nullptr) {
                uniqSoleCnt[top->sp].fetch_add(1, std::memory_order_relaxed);
            } else {
                int b = static_cast<int>((top->score - other->score) * 100.0f + 0.5f);
                b = b < 0 ? 0 : (b > 100 ? 100 : b);
                gapHist[static_cast<size_t>(top->sp) * 101 + b]
                    .fetch_add(1, std::memory_order_relaxed);
            }
        }
        distStatSec += secondsSince(t0);
    }

    // All breadth/evenness numbers of one axis, from a 256-window count row.
    struct AxisMetrics {
        uint64_t n = 0;
        int k = 0;
        double ratio = -1.0, log10P = 0.0, evenness = -1.0;
        double trimmedRatio = -1.0, trimmedEvenness = -1.0;
    };

    AxisMetrics computeAxis(const std::atomic<uint32_t> *row, int windowCnt) const {
        AxisMetrics m;
        uint32_t counts[256];
        int k = 0;
        uint64_t n = 0;
        const int limit = windowCnt < 256 ? windowCnt : 256;
        for (int w = 0; w < limit; ++w) {
            const uint32_t c = row[w].load(std::memory_order_relaxed);
            if (c == 0) continue;
            counts[k++] = c;
            n += c;
        }
        if (n == 0 || windowCnt < 2) return m;
        m.n = n;
        m.k = k;
        m.ratio = breadthRatio(windowCnt, k, n);
        m.log10P = breadthLog10P(windowCnt, k, n);
        if (k >= 2) {
            double sumClogC = 0.0;
            for (int i = 0; i < k; ++i) {
                sumClogC += static_cast<double>(counts[i]) * std::log2(static_cast<double>(counts[i]));
            }
            const double H = std::log2(static_cast<double>(n)) - sumClogC / static_cast<double>(n);
            m.evenness = std::max(0.0, H) / std::log2(static_cast<double>(k));
        }
        // Hot-trim: remove the smallest set of hottest windows explaining
        // >= --trim-breadth of the reads, then re-measure the residue.
        if (par.trimBreadth > 0.0f) {
            std::sort(counts, counts + k, [](uint32_t a, uint32_t b) { return a > b; });
            const uint64_t target = static_cast<uint64_t>(
                std::ceil(static_cast<double>(par.trimBreadth) * static_cast<double>(n)));
            const int maxTrim = std::min(k, windowCnt - 2);
            int trim = 0;
            uint64_t trimmedReads = 0;
            while (trim < maxTrim && trimmedReads < target) {
                trimmedReads += counts[trim];
                ++trim;
            }
            const uint64_t n2 = n - trimmedReads;
            const int k2 = k - trim;
            const int w2 = windowCnt - trim;
            if (n2 > 0 && k2 > 0 && w2 >= 2) {
                m.trimmedRatio = breadthRatio(w2, k2, n2);
                if (k2 >= 2) {
                    double sumClogC = 0.0;
                    for (int i = trim; i < k; ++i) {
                        sumClogC += static_cast<double>(counts[i]) * std::log2(static_cast<double>(counts[i]));
                    }
                    const double H = std::log2(static_cast<double>(n2)) - sumClogC / static_cast<double>(n2);
                    m.trimmedEvenness = std::max(0.0, H) / std::log2(static_cast<double>(k2));
                }
            }
        }
        return m;
    }

    // Uniq-gap immunity: wins with no stored runner-up, or by a wide median
    // margin, certify real distinctive sequence; skip the distribution axes.
    bool uniqGapImmune(uint32_t s) const {
        const uint64_t tot = uniqTotCnt[s].load(std::memory_order_relaxed);
        if (tot == 0) return false;
        const uint64_t sole = uniqSoleCnt[s].load(std::memory_order_relaxed);
        if (par.uniqSoleExempt > 0.0f
            && static_cast<double>(sole) / static_cast<double>(tot)
                   >= static_cast<double>(par.uniqSoleExempt)) {
            return true;
        }
        if (par.uniqGapExempt > 0.0f && tot > sole) {
            const uint64_t withRunnerUp = tot - sole;
            const uint64_t targetRank = (withRunnerUp - 1) / 2; // lower median
            uint64_t seen = 0;
            for (int b = 0; b <= 100; ++b) {
                seen += gapHist[static_cast<size_t>(s) * 101 + b].load(std::memory_order_relaxed);
                if (seen > targetRank) {
                    return static_cast<double>(b) / 100.0 >= static_cast<double>(par.uniqGapExempt);
                }
            }
        }
        return false;
    }

    bool applyCreditedDistributionGates() {
        collectDistributionStats();
        const bool rescueOn = par.trimRescue > 0.0f && par.trimBreadth > 0.0f;
        bool removedAny = false;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s] || spWindowCnt[s] < 2) continue;
            const AxisMetrics m = computeAxis(&credWinReads[static_cast<size_t>(s) * 256], spWindowCnt[s]);
            if (m.n == 0) continue;
            if (par.minBreadthRatio > 0.0f
                && m.ratio >= 0.0 && m.ratio < static_cast<double>(par.minBreadthRatio)
                && m.log10P < BREADTH_LOG10P_GUARD
                && !(rescueOn && m.trimmedRatio >= static_cast<double>(par.trimRescue))) {
                alive[s] = 0;
                ++removed.breadth;
                removedAny = true;
                continue;
            }
            if (par.minAdjEvenness > 0.0f && m.n >= EVENNESS_MIN_READS
                && m.evenness >= 0.0 && m.evenness < static_cast<double>(par.minAdjEvenness)
                && !(rescueOn && m.trimmedEvenness >= static_cast<double>(par.trimRescue))) {
                alive[s] = 0;
                ++removed.evenness;
                removedAny = true;
                continue;
            }
            if (par.strongScore <= 0.0f) {
                continue;
            }
            // Strong loci fraction: of the strong top/tie hits, how many carry
            // a genome position. High-scoring matches landing exclusively on
            // non-representative content signal contamination/HGT.
            if (par.minStrongLociFrac > 0.0f && hasPositions) {
                const uint64_t sh = strongHitCnt[s].load(std::memory_order_relaxed);
                if (sh >= LOCI_FRAC_MIN_READS
                    && static_cast<double>(strongLociCnt[s].load(std::memory_order_relaxed))
                               / static_cast<double>(sh)
                           < static_cast<double>(par.minStrongLociFrac)) {
                    alive[s] = 0;
                    ++removed.strongLociFrac;
                    removedAny = true;
                    continue;
                }
            }
            // Strong breadth: the species' high-scoring won/tied evidence must
            // spread over its genome; a shadow's strong wins collapse into
            // shared regions even when its overall coverage is broad.
            if (par.minStrongBreadthRatio > 0.0f) {
                const AxisMetrics sm = computeAxis(&strongWinReads[static_cast<size_t>(s) * 256],
                                                   spWindowCnt[s]);
                if (sm.n > 0 && sm.ratio >= 0.0
                    && sm.ratio < static_cast<double>(par.minStrongBreadthRatio)
                    && sm.log10P < BREADTH_LOG10P_GUARD
                    && !(rescueOn && sm.trimmedRatio >= static_cast<double>(par.trimRescue))) {
                    alive[s] = 0;
                    ++removed.strongBreadth;
                    removedAny = true;
                }
            }
        }
        return removedAny;
    }

    bool applyUniqueDistributionGates() {
        collectDistributionStats();
        const bool rescueOn = par.trimRescue > 0.0f && par.trimBreadth > 0.0f;
        bool removedAny = false;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (!alive[s] || spWindowCnt[s] < 2) continue;
            const AxisMetrics m = computeAxis(&uniqWinReads[static_cast<size_t>(s) * 256], spWindowCnt[s]);
            if (m.n == 0) continue;
            if (par.minUniqueBreadthRatio > 0.0f
                && m.ratio >= 0.0 && m.ratio < static_cast<double>(par.minUniqueBreadthRatio)
                && m.log10P < BREADTH_LOG10P_GUARD
                && !(rescueOn && m.trimmedRatio >= static_cast<double>(par.trimRescue))) {
                alive[s] = 0;
                ++removed.uniqueBreadth;
                removedAny = true;
                continue;
            }
            if (par.minUniqAdjEvenness > 0.0f && m.n >= UNIQ_EVENNESS_MIN_READS
                && m.evenness >= 0.0 && m.evenness < static_cast<double>(par.minUniqAdjEvenness)
                && !(rescueOn && m.trimmedEvenness >= static_cast<double>(par.trimRescue))) {
                alive[s] = 0;
                ++removed.uniqEvenness;
                removedAny = true;
                continue;
            }
            // Strong unique breadth: decisive exclusive wins must spread.
            if (par.strongScore > 0.0f && par.minStrongUniqBreadthRatio > 0.0f) {
                const AxisMetrics sm = computeAxis(&strongUniqWinReads[static_cast<size_t>(s) * 256],
                                                   spWindowCnt[s]);
                if (sm.n > 0 && sm.ratio >= 0.0
                    && sm.ratio < static_cast<double>(par.minStrongUniqBreadthRatio)
                    && sm.log10P < BREADTH_LOG10P_GUARD
                    && !(rescueOn && sm.trimmedRatio >= static_cast<double>(par.trimRescue))) {
                    alive[s] = 0;
                    ++removed.strongUniqBreadth;
                    removedAny = true;
                }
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
        if (par.minGenusUniqRatio > 0.0f) {
            std::cout << "Genus-uniq rounds      : " << genusUniqRounds << std::endl;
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
        std::cout << "Species removed (genus-uniq): " << removed.genusUniq << std::endl;
        if (par.strongScore > 0.0f) {
            std::cout << "Species removed (strong-loci-frac): " << removed.strongLociFrac << std::endl;
            std::cout << "Species removed (strong-breadth)  : " << removed.strongBreadth << std::endl;
            std::cout << "Species removed (strong-uniq-br)  : " << removed.strongUniqBreadth << std::endl;
        }

        std::vector<uint32_t> survivors;
        for (uint32_t s = 0; s < speciesCount(); ++s) {
            if (alive[s]) survivors.push_back(s);
        }
        std::cout << "Species kept                : " << survivors.size() << std::endl;
        std::cout << "Gating time            : load " << loadSec
                  << " s, crediting " << creditSec
                  << " s, distribution stats " << distStatSec << " s" << std::endl;

        // Per-species report of survivors under the final assignment.
        std::sort(survivors.begin(), survivors.end(), [this](uint32_t a, uint32_t b) {
            return acc.creditCnt[a] != acc.creditCnt[b] ? acc.creditCnt[a] > acc.creditCnt[b]
                                                        : spTaxId[a] < spTaxId[b];
        });
        std::cout << "species\ttopHitReads\tavgScore\tuniqueTop\tuniqueRatio" << std::endl;
        for (size_t r = 0; r < survivors.size() && r < MAX_REPORT_ROWS; ++r) {
            const uint32_t s = survivors[r];
            const uint64_t c = acc.creditCnt[s];
            // Same uniqueness denominator the gate used: capped reads included
            // when the tie cap is on.
            const uint64_t cAll = tieCap > 0 ? acc.tieAwareCnt[s] : c;
            std::cout << spTaxId[s] << '\t' << c << '\t'
                      << (c > 0 ? static_cast<double>(acc.scoreFx[s]) / (SCORE_FX * static_cast<double>(c)) : 0.0) << '\t'
                      << acc.uniqueCnt[s] << '\t'
                      << (cAll > 0 ? static_cast<double>(acc.uniqueCnt[s]) / static_cast<double>(cAll) : 0.0)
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
    bool hasPositions = false;

    // Per-read candidate hits, best-first, as one flat CSR array.
    std::vector<Hit> hits;
    std::vector<uint64_t> readOffset; // entryCount + 1 offsets into hits

    // Species tables (dense index <-> TaxID).
    std::unordered_map<TaxID, uint32_t> spIndex;
    std::vector<TaxID> spTaxId;
    std::vector<TaxID> spGenus;         // genus TaxID per species, empty when gate off
    std::vector<uint64_t> spGenomeSize; // 0 = unknown
    std::vector<int> spWindowCnt;       // genomeWindowCount, 0 = unknown
    std::vector<uint8_t> alive;
    size_t distinctSpecies = 0;

    // Per-round crediting stats (rebuilt by creditReads).
    CreditAccum acc;

    // Distribution-gate stats (rebuilt by collectDistributionStats; shared
    // atomics so the parallel pass is deterministic).
    std::vector<std::atomic<uint32_t>> credWinReads; // S * 256 window counts
    std::vector<std::atomic<uint32_t>> uniqWinReads; // S * 256, unique wins
    std::vector<std::atomic<uint32_t>> gapHist;      // S * 101, 1% gap bins
    std::vector<std::atomic<uint64_t>> uniqSoleCnt;  // unique wins with no runner-up
    std::vector<std::atomic<uint64_t>> uniqTotCnt;   // unique wins total
    // Strong (top/tie member with idScore >= --strong-score) stats.
    std::vector<std::atomic<uint64_t>> strongHitCnt;  // strong hits, with or without locus
    std::vector<std::atomic<uint64_t>> strongLociCnt; // ... of those, with a locus
    std::vector<std::atomic<uint32_t>> strongWinReads;     // S * 256 window counts
    std::vector<std::atomic<uint32_t>> strongUniqWinReads; // S * 256, strong sole-top wins

    // Wall-clock breakdown of the decision phase.
    double loadSec = 0.0, creditSec = 0.0, distStatSec = 0.0;

    struct {
        size_t noReads = 0, score = 0, count = 0, uniqueRatio = 0, uniqueTop = 0;
        size_t uniqueAvg = 0, lociFrac = 0, uniqueBreadth = 0;
        size_t breadth = 0, uniqEvenness = 0, evenness = 0;
        size_t genusUniq = 0;
        size_t strongLociFrac = 0, strongBreadth = 0, strongUniqBreadth = 0;
    } removed;
    size_t creditedRounds = 0, coverageRounds = 0;      // phase 1
    size_t uniquenessRounds = 0, uniqEvennessRounds = 0; // phase 2
    size_t genusUniqRounds = 0;                          // phase 3
};

} // namespace

// filter-candidates
//
// Reads a species-candidate DB (produced by "create-candidates") and writes a NEW
// candidate DB with low-quality species removed (see SpeciesFilter). The input DB
// is left untouched.
int filterCandidates(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();

    par.minAvgScore = 0.3f;
    par.minAdjEvenness = 0.4f; // Pielou window evenness (evenness2) scale
    par.minCount = 0;
    par.minUniqueRatio = 0.001f;
    par.uniqGateMinReads = 10;
    par.minBreadthRatio = 0.2f;
    par.minUniqueTop = 3;
    par.minUniqueAvgScore = 0.4f;
    par.minLociFrac = 0.05f;
    par.minUniqAdjEvenness = 0.4f;
    par.minUniqueBreadthRatio = 0.1f;
    par.trimBreadth = 0.7f;   // hot-trim mass fraction for the rescue metrics
    par.trimRescue = 0.8f;    // trimmed metric >= this cancels a distribution-gate removal
    par.uniqSoleExempt = 0.5f; // uniq-gap immunity (needs below-tie candidates stored)
    par.uniqGapExempt = 0.2f;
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
    // The genus-relative gate needs species -> genus; load the taxonomy only then.
    std::unique_ptr<TaxonomyWrapper> taxonomy;
    if (par.minGenusUniqRatio > 0.0f) {
        taxonomy.reset(loadTaxonomy(dbDir, par.taxonomyPath));
    }
    const std::unordered_set<TaxID> keptSpecies =
        SpeciesFilter(reader, sp2genomeSize, par, taxonomy.get()).run();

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
