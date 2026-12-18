#include "LocalParameters.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "common.h"
#include "CoverageMetrics.h"
#include "TaxonomyWrapper.h"
#include "CandidateDBReader.h"
#include "DBReader.h"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <dirent.h>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

// inspect-candidates
//
// Compute per-species metrics from a species-candidate DB (from
// "create-candidates" / "filter-candidates") and dump them to a TSV, one row
// per species. A read-level inspector is "view-candidates"; this is the
// species-level counterpart for exploring filter thresholds before running
// "filter-candidates". Metrics use the same per-read accounting as
// filter-candidates' score gate: each read credits its top candidate plus
// every candidate within the tie margin (tieMarginFactor with --tie-ratio).
//
// Metric groups are selected by flags; with no flag, all are computed:
//   --avg-score    : credited reads and their mean idScore
//   --unique-ratio : unique-top reads (no tie), their fraction of credited
//                    reads, and their mean idScore (uniqueAvgScore; the score a
//                    species' sole-winner reads actually carry -- the report's
//                    species-level avg_score tracks this, not the credited avg)
//   --macro-cov    : genome-window occupancy of one locus per credited read
//                    (coverageLocus of the candidate's k-mer position bins):
//                    n (reads with a locus), k (distinct windows, locus >> 8),
//                    W (genomeWindowCount), macroCov = k/W, ratio = k/E with
//                    E = W(1-(1-1/W)^n), and log10 of the uniform-placement
//                    tail bound P(<= k windows) <= C(W,k) * (k/W)^n.
//                    Needs a --kmer-pos DB and genome sizes.
//   --macro-strong-cov <thr> : occupancy of strong matches (ANY candidate with
//                    idScore >= thr, tie-set membership ignored) plus
//                    strongVsAll = strongRatio / ratio. A true
//                    species keeps strongVsAll near 1; a relative of a
//                    database-absent organism keeps broad weak coverage while
//                    its strong reads collapse into shared regions
//                    (strongVsAll << 1). Implies the --macro-cov columns.
//   --unified-score : unified score of the credited reads' full k-mer position
//                    bins (2^H / effective bins, H = Shannon entropy of the
//                    per-bin counts; computeCoverageMetric, the same formula as
//                    the classify report's unified_score column). Needs a
//                    --kmer-pos DB and genome sizes.
//   --unique-breadth : breadth of unique-top reads only (reads the species
//                    wins as the sole candidate within the tie margin):
//                    uniqLociReads, uniqWindows, uniqBreadthRatio (k/E),
//                    uniqLog10P. Excludes breadth borrowed via ties, so it asks
//                    whether the species' exclusive evidence spreads over its
//                    own genome. Implies the --macro-cov columns.
//   --adj-evenness : adjusted evenness (observed bin-count entropy over the
//                    entropy expected from uniform placement) computed twice:
//                    over credited reads (adjEvenness) and over unique-top
//                    reads only (uniqAdjEvenness). Needs a --kmer-pos DB and
//                    genome sizes.
//   --trim-breadth <frac> : hot-window-trimmed breadth. Remove the smallest
//                    set of hottest genome windows (by one-locus-per-read
//                    occupancy) whose reads sum to at least <frac> of the
//                    species' loci reads, then re-evaluate the residual
//                    spread: hotWindows (how many windows that took),
//                    hotFrac (fraction of loci reads removed), trimmedRatio
//                    (k'/E' over the remaining windows), trimmedLog10P, and
//                    trimmedEvenness (Pielou evenness of the surviving
//                    window counts).
//                    A conserved-region/repeat pile-up loses its breadth
//                    entirely (hotFrac ~1), while a genuinely present
//                    low-abundance species keeps a near-uniform residual
//                    spread even after its conserved hot spots are removed.
//                    Implies the --macro-cov columns. 0 disables.

namespace {

struct SpeciesMetrics {
    uint64_t reads = 0;        // credited reads (top hit + within-margin ties)
    uint64_t tieAwareReads = 0; // reads + --max-tie-credit-capped reads (uniqueness denominator)
    double scoreSum = 0.0;     // idScore sum over credited reads
    uint64_t uniqueTop = 0;    // reads where this species is the sole top (no tie)
    double uniqueScoreSum = 0.0; // idScore sum over those unique-top reads
    uint32_t lociReads = 0;    // credited reads with a locus (n)
    std::bitset<256> windows;  // distinct windows (locus >> 8) they occupy (k)
    std::vector<uint32_t> windowReads; // reads per window (trimmed breadth; lazily sized to 256)
    uint32_t uniqueLociReads = 0;    // unique-top reads with a locus
    std::bitset<256> uniqueWindows;  // distinct windows their loci occupy
    uint32_t strongLociReads = 0;    // strong matches with a locus
    std::bitset<256> strongWindows;  // distinct windows their loci occupy
    uint64_t strongHits = 0;         // strong matches total (with or without locus)
    uint32_t strongTieLoci = 0;      // OLD definition: strong AND in the top/tie set, with a locus
    std::bitset<256> strongTieWindows; // distinct windows those loci occupy
    uint64_t strongUniqTotal = 0;    // unique-top reads whose winning score is strong
    uint32_t strongUniqLoci = 0;     // ... of those, with a locus
    std::bitset<256> strongUniqWindows; // distinct windows those loci occupy
    std::bitset<2048> fineWindows;   // locus >> 5; folded for the 512/1024/2048-window breadth
    std::vector<uint8_t> bins;       // full k-mer position histogram (unified score / adj evenness; lazily sized)
    uint64_t binReads = 0;           // credited reads contributing to bins
    uint64_t binReadLen = 0;         // their summed query length
    std::vector<uint8_t> uniqueBins; // same histogram over unique-top reads only (adj evenness)
    uint64_t uniqueBinReads = 0;
    uint64_t uniqueBinReadLen = 0;
    uint64_t uniqSole = 0;           // unique-top reads with no other candidate at all
    std::vector<uint32_t> gapHist;   // winner-minus-runner-up idScore gap, 1% bins (lazily 101)
    std::vector<uint32_t> uniqueWindowReads; // unique-top reads per window (uniqEvenness2; lazily 256)
};

// Number of maximal blocks of consecutive occupied windows in [0, W).
int countWindowRuns(const std::bitset<256> &bm, int W) {
    int runs = 0;
    bool prev = false;
    for (int i = 0; i < W && i < 256; ++i) {
        const bool cur = bm[i];
        if (cur && !prev) ++runs;
        prev = cur;
    }
    return runs;
}

// z-score of the run count under random placement of k occupied among W
// windows: E[R] = k(W-k+1)/W, Var[R] = k(k-1)(W-k)(W-k+1) / (W^2 (W-1)).
// Negative z = fewer runs than random = occupied windows clump into blocks.
// NaN when not evaluable (k < 2 or k = W: variance 0).
double windowRunsZ(int W, int k, int runs) {
    const double w = W, kk = k;
    const double var = kk * (kk - 1.0) * (w - kk) * (w - kk + 1.0) / (w * w * (w - 1.0));
    if (W < 2 || var <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double expected = kk * (w - kk + 1.0) / w;
    return (static_cast<double>(runs) - expected) / std::sqrt(var);
}

} // namespace

int inspectCandidates(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.tieRatio = 0.99;   // matches filter-candidates / classify-candidates
    par.inspectMacroCov = 0;
    par.inspectMacroStrongCov = 0.0f;
    par.inspectAvgScore = 0;
    par.inspectUniqueRatio = 0;
    par.inspectUnifiedScore = 0;
    par.trimBreadth = 0;
    par.uniqueBreadth = 0;
    par.maxTieCredit = 0;
    par.inspectAdjEvenness = 0;
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_ALLOW_EMPTY, 0);

    const std::string inputDb = par.filenames[0];
    const std::string dbDir = par.filenames[1];
    const std::string outputTsv = par.filenames[2];

    if (!FileUtil::fileExists(inputDb.c_str())) {
        std::cerr << "Error: candidate DB " << inputDb << " is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::fileExists((inputDb + ".index").c_str())) {
        std::cerr << "Error: candidate DB index " << inputDb << ".index is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::directoryExists(dbDir.c_str())) {
        std::cerr << "Error: DB directory " << dbDir << " is not found." << std::endl;
        return 1;
    }

    // No metric flag means "all metrics" (the strong stratification stays
    // opt-in: it only makes sense with an explicit threshold).
    const float strongThreshold = par.inspectMacroStrongCov;
    const bool doStrongCov = strongThreshold > 0.0f;
    const bool doMultiBreadth = par.multiBreadth != 0; // opt-in, like strong
    const float trimFrac = par.trimBreadth; // loci-read mass fraction to trim (0 = off)
    const bool doTrimBreadth = trimFrac > 0.0f;
    const bool doWindowRuns = par.windowRuns != 0; // opt-in
    const bool doUniqGap = par.uniqGap != 0;       // opt-in
    const bool doGenusUniq = par.inspectGenusUniqRatio != 0; // opt-in
    const bool doUniqueBreadth = par.uniqueBreadth != 0 || doWindowRuns; // runs need the unique bitmap
    const int maxTieCredit = par.maxTieCredit; // reads with a larger tie set credit nothing (0 = off)
    const bool doAdjEvenness = par.inspectAdjEvenness != 0;
    const bool noFlag = par.inspectMacroCov == 0 && par.inspectAvgScore == 0
                        && par.inspectUniqueRatio == 0 && !doStrongCov
                        && par.inspectUnifiedScore == 0 && !doTrimBreadth
                        && !doUniqueBreadth;
    // The strong/all comparison needs the all-read occupancy as its baseline.
    const bool doMacroCov = noFlag || par.inspectMacroCov != 0 || doStrongCov || doTrimBreadth
                            || doUniqueBreadth || doMultiBreadth;
    const bool doAvgScore = noFlag || par.inspectAvgScore != 0;
    const bool doUniqueRatio = noFlag || par.inspectUniqueRatio != 0;
    const bool doUnifiedScore = noFlag || par.inspectUnifiedScore != 0;
    const float tieRatio = par.tieRatio;

    // Candidate DBs store INTERNAL taxonomy IDs; load the source DB's taxonomy
    // to convert them back to original (external) IDs and names.
    TaxonomyWrapper *taxonomy = loadTaxonomy(dbDir, par.taxonomyPath);

    std::unordered_map<TaxID, uint64_t> sp2genomeSize;
    if (doMacroCov || doUnifiedScore || doAdjEvenness) {
        sp2genomeSize = loadSpeciesGenomeSizes(dbDir);
    }

    const std::string outParent = FileUtil::dirName(outputTsv);
    if (!outParent.empty() && !FileUtil::directoryExists(outParent.c_str())) {
        FileUtil::makeDir(outParent.c_str());
    }
    std::ofstream out(outputTsv);
    if (!out.is_open()) {
        std::cerr << "Error: could not open output file " << outputTsv << std::endl;
        delete taxonomy;
        return 1;
    }

    const int threadCount = par.threads <= 0 ? 1 : par.threads;
    CandidateDBReader reader(inputDb, threadCount);
    if (!reader.open(DBReader<unsigned int>::SORT_BY_ID)) {
        std::cerr << "Error: failed to open candidate DB " << inputDb << std::endl;
        delete taxonomy;
        return 1;
    }
    const size_t entryCount = reader.size();

    // Per-read accounting, identical to filter-candidates' score gate: the
    // first candidate is the top hit (lists are stored best-first), and every
    // candidate above bestScore * tieMarginFactor is credited alongside it.
    std::unordered_map<TaxID, SpeciesMetrics> stats;
    size_t readsWithCandidates = 0;
    // Tie-set size histogram: how many species each read ties for the top
    // (within the tie margin). Large tie sets are conserved-region reads that
    // carry no species-level information yet credit every tied species.
    std::vector<uint64_t> tieSetHist; // index = tie-set size
    uint64_t maxTieSet = 0;
    uint64_t tieExcludedReads = 0; // reads skipped by --max-tie-credit
    CandidateDBEntry entry;
    for (size_t i = 0; i < entryCount; ++i) {
        if (!reader.getByIndex(i, entry, 0)) {
            continue;
        }
        if (entry.candidates.empty()) {
            continue;
        }
        ++readsWithCandidates;

        const float bestScore = entry.candidates[0].idScore;
        const float tieThreshold = bestScore * tieMarginFactor(bestScore, tieRatio);
        // Pre-scan the tie-set size (candidates are best-first, ties form a prefix).
        size_t tieCnt = 1;
        while (tieCnt < entry.candidates.size()
               && entry.candidates[tieCnt].idScore > tieThreshold) {
            ++tieCnt;
        }
        if (tieCnt >= tieSetHist.size()) {
            tieSetHist.resize(tieCnt + 1, 0);
        }
        tieSetHist[tieCnt] += 1;
        if (tieCnt > maxTieSet) maxTieSet = tieCnt;
        // Per-candidate DISTRIBUTION stats: full position bins (unified score /
        // adjusted evenness) and one-locus breadth windows (macroCov, trimmed,
        // strong). Shared by capped and uncapped reads below, because
        // filter-candidates' distribution gates (breadth, evenness) include
        // tie-capped reads -- shape evidence cannot be inflated, only filled
        // in -- so inspect's matching columns must measure the same thing.
        const auto addDistribution = [&](const SpeciesCandidate &cand) {
            SpeciesMetrics &st = stats[cand.speciesId];
            if ((doUnifiedScore || doAdjEvenness) && !cand.kmerPositions.empty()) {
                // Full position histogram (saturating counts), as the classify
                // path aggregates per-species coverage bins.
                if (st.bins.empty()) {
                    st.bins.resize(65536, 0);
                }
                for (const uint16_t pos : cand.kmerPositions) {
                    if (st.bins[pos] < 255) {
                        st.bins[pos]++;
                    }
                }
                st.binReads += 1;
                st.binReadLen += entry.queryLength;
            }
            if (doMacroCov || doAdjEvenness) { // adjEvenness: evenness2 needs windowReads
                const uint16_t locus = coverageLocus(cand.kmerPositions);
                if (locus != 0) {
                    st.lociReads += 1;
                    st.windows.set(locus >> 8);
                    if (doMultiBreadth) {
                        st.fineWindows.set(locus >> 5);
                    }
                    if (doStrongCov && cand.idScore >= strongThreshold) {
                        // Old top/tie-restricted strong definition, kept for
                        // comparison with the all-hits strong columns.
                        st.strongTieLoci += 1;
                        st.strongTieWindows.set(locus >> 8);
                    }
                    if (doTrimBreadth || doAdjEvenness) {
                        if (st.windowReads.empty()) {
                            st.windowReads.resize(256, 0);
                        }
                        st.windowReads[locus >> 8] += 1;
                    }
                }
            }
        };

        // Strong stratification counts ANY candidate at or above the
        // threshold, tie-set membership ignored: it measures where the
        // species itself matches strongly, even on reads where it is
        // outranked. The all-read baseline (`ratio`) stays top/tie, so
        // strongVsAll compares the species' own strong-match coverage
        // against the coverage of the reads it actually wins or ties.
        if (doStrongCov) {
            for (const SpeciesCandidate &cand : entry.candidates) {
                if (cand.idScore < strongThreshold) {
                    break; // candidates are best-first
                }
                SpeciesMetrics &st = stats[cand.speciesId];
                st.strongHits += 1;
                const uint16_t locus = coverageLocus(cand.kmerPositions);
                if (locus != 0) {
                    st.strongLociReads += 1;
                    st.strongWindows.set(locus >> 8);
                }
            }
        }

        // Tie-capped read: credits no reads/avgScore (anti-inflation), but
        // still counts in the uniqueness denominator (tieAwareReads) and in
        // the distribution stats, matching filter-candidates.
        if (maxTieCredit > 0 && tieCnt > static_cast<size_t>(maxTieCredit)) {
            ++tieExcludedReads;
            for (size_t ci = 0; ci < tieCnt; ++ci) {
                stats[entry.candidates[ci].speciesId].tieAwareReads += 1;
                addDistribution(entry.candidates[ci]);
            }
            continue;
        }
        for (size_t ci = 0; ci < tieCnt; ++ci) {
            const SpeciesCandidate &cand = entry.candidates[ci];
            SpeciesMetrics &st = stats[cand.speciesId];
            st.reads += 1;
            st.tieAwareReads += 1;
            st.scoreSum += cand.idScore;
            addDistribution(cand);
        }
        if (tieCnt == 1) {
            SpeciesMetrics &topSt = stats[entry.candidates[0].speciesId];
            topSt.uniqueTop += 1;
            topSt.uniqueScoreSum += entry.candidates[0].idScore;
            if (doStrongCov && entry.candidates[0].idScore >= strongThreshold) {
                topSt.strongUniqTotal += 1;
                const uint16_t locus = coverageLocus(entry.candidates[0].kmerPositions);
                if (locus != 0) {
                    topSt.strongUniqLoci += 1;
                    topSt.strongUniqWindows.set(locus >> 8);
                }
            }
            if (doUniqGap) {
                // Runner-up structure of this unique win: the best other
                // candidate is candidates[1] (lists are best-first).
                if (entry.candidates.size() < 2) {
                    topSt.uniqSole += 1;
                } else {
                    const float gap = entry.candidates[0].idScore - entry.candidates[1].idScore;
                    int b = static_cast<int>(gap * 100.0f + 0.5f);
                    b = b < 0 ? 0 : (b > 100 ? 100 : b);
                    if (topSt.gapHist.empty()) {
                        topSt.gapHist.resize(101, 0);
                    }
                    topSt.gapHist[b] += 1;
                }
            }
            if (doUniqueBreadth || doAdjEvenness || doTrimBreadth) {
                const uint16_t locus = coverageLocus(entry.candidates[0].kmerPositions);
                if (locus != 0) {
                    topSt.uniqueLociReads += 1;
                    topSt.uniqueWindows.set(locus >> 8);
                    // uniqEvenness2 and the trimmed unique columns need counts
                    if (doAdjEvenness || doTrimBreadth) {
                        if (topSt.uniqueWindowReads.empty()) {
                            topSt.uniqueWindowReads.resize(256, 0);
                        }
                        topSt.uniqueWindowReads[locus >> 8] += 1;
                    }
                }
            }
            if (doAdjEvenness && !entry.candidates[0].kmerPositions.empty()) {
                if (topSt.uniqueBins.empty()) {
                    topSt.uniqueBins.resize(65536, 0);
                }
                for (const uint16_t pos : entry.candidates[0].kmerPositions) {
                    if (topSt.uniqueBins[pos] < 255) {
                        topSt.uniqueBins[pos]++;
                    }
                }
                topSt.uniqueBinReads += 1;
                topSt.uniqueBinReadLen += entry.queryLength;
            }
        }
    }
    reader.close();

    // Header
    out << "species\tname\treads";
    if (doAvgScore) out << "\tavgScore";
    if (doUniqueRatio) out << "\tuniqueTop\tuniqueRatio\tuniqueAvgScore";
    if (doMacroCov) out << "\tlociReads\tlociFrac\twindows\tgenomeWindows\texpectedWindows\tmacroCov\tratio\tlog10P";
    if (doStrongCov) out << "\tstrongLociReads\tstrongWindows\tstrongExpected\tstrongRatio\tstrongLog10P\tstrongVsAll"
                          "\tstrongLociFrac\tstrongUniqLociFrac\tstrongUniqBreadthRatio"
                          "\tstrongTieLociReads\tstrongTieWindows\tstrongTieRatio\tstrongTieLog10P\tstrongTieVsAll";
    if (doMultiBreadth) {
        for (const int scale : {512, 1024, 2048}) {
            out << "\twindows" << scale << "\tratio" << scale << "\tlog10P" << scale;
        }
    }
    if (doUnifiedScore) out << "\tunifiedScore";
    if (doTrimBreadth) out << "\thotWindows\thotFrac\ttrimmedRatio\ttrimmedLog10P\ttrimmedEvenness"
                              "\ttrimmedUniqRatio\ttrimmedUniqEvenness";
    if (doUniqueBreadth) out << "\tuniqLociReads\tuniqLociFrac\tuniqWindows\tuniqBreadthRatio\tuniqLog10P";
    if (doWindowRuns) out << "\twindowRuns\trunsZ\tuniqWindowRuns\tuniqRunsZ";
    if (doUniqGap) out << "\tuniqSoleFrac\tuniqGapMed\tuniqGapQ25";

    // Genus-relative uniqueness: species -> genus (exact genus rank only, like
    // filter-candidates' gate), then the max uniqueTop within each genus.
    std::unordered_map<TaxID, TaxID> sp2genus;
    std::unordered_map<TaxID, uint64_t> genusMaxUniq;
    if (doGenusUniq) {
        for (const auto &kv : stats) {
            const TaxID g = taxonomy->getTaxIdAtRank(kv.first, "genus");
            if (g == 0) continue;
            const TaxonNode *gn = taxonomy->taxonNode(g, false);
            if (gn == nullptr || std::string(taxonomy->getString(gn->rankIdx)) != "genus") continue;
            sp2genus[kv.first] = g;
            uint64_t &m = genusMaxUniq[g];
            m = std::max(m, kv.second.uniqueTop);
        }
    }
    if (doAdjEvenness) out << "\tadjEvenness\tuniqAdjEvenness\tevenness2\tuniqEvenness2";
    if (doGenusUniq) out << "\tgenusUniqRatio";
    out << "\n";

    // Rows, most-credited species first (taxId tiebreak for determinism).
    std::vector<std::pair<TaxID, const SpeciesMetrics *>> rows;
    rows.reserve(stats.size());
    for (const auto &kv : stats) {
        rows.emplace_back(kv.first, &kv.second);
    }
    std::sort(rows.begin(), rows.end(),
              [](const std::pair<TaxID, const SpeciesMetrics *> &a,
                 const std::pair<TaxID, const SpeciesMetrics *> &b) {
                  if (a.second->reads != b.second->reads) {
                      return a.second->reads > b.second->reads;
                  }
                  return a.first < b.first;
              });

    for (const auto &row : rows) {
        const TaxID internalId = row.first;
        const SpeciesMetrics &st = *row.second;
        const TaxonNode *node = taxonomy->taxonNode(internalId);
        out << taxonomy->getOriginalTaxID(internalId) << '\t'
            << (node != nullptr ? taxonomy->getString(node->nameIdx) : "-") << '\t'
            << st.reads;
        if (doAvgScore) {
            out << '\t' << (st.reads > 0 ? st.scoreSum / static_cast<double>(st.reads) : 0.0);
        }
        if (doUniqueRatio) {
            out << '\t' << st.uniqueTop << '\t'
                << (st.tieAwareReads > 0 ? static_cast<double>(st.uniqueTop) / static_cast<double>(st.tieAwareReads) : 0.0);
            if (st.uniqueTop > 0) {
                out << '\t' << st.uniqueScoreSum / static_cast<double>(st.uniqueTop);
            } else {
                out << "\t-"; // no sole-winner reads
            }
        }
        if (doMacroCov) {
            const auto gsIt = sp2genomeSize.find(internalId);
            const uint32_t n = st.lociReads;
            const int k = static_cast<int>(st.windows.count());
            const bool evaluable = !(gsIt == sp2genomeSize.end() || gsIt->second == 0 || n == 0);
            double allRatio = -1.0; // all-read occupancy ratio; baseline for strongVsAll
            // Positioned fraction of the credited population (lociReads and
            // tieAwareReads both include tie-capped reads).
            const auto emitLociFrac = [&]() {
                if (st.tieAwareReads > 0) {
                    out << '\t' << static_cast<double>(n) / static_cast<double>(st.tieAwareReads);
                } else {
                    out << "\t-";
                }
            };
            if (!evaluable) {
                // No genome size or no loci: occupancy is not evaluable.
                out << '\t' << n;
                emitLociFrac();
                out << '\t' << k << "\t-\t-\t-\t-\t-";
            } else {
                const int windowCnt = genomeWindowCount(gsIt->second);
                const double W = static_cast<double>(windowCnt);
                const double E = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(n)));
                allRatio = E > 0.0 ? static_cast<double>(k) / E : 0.0;
                out << '\t' << n;
                emitLociFrac();
                out << '\t' << k << '\t' << windowCnt
                    << '\t' << E
                    << '\t' << static_cast<double>(k) / W
                    << '\t' << allRatio
                    << '\t' << (windowCnt >= 2 ? breadthLog10P(windowCnt, k, n) : 0.0);
            }
            if (doStrongCov) {
                const uint32_t sn = st.strongLociReads;
                const int sk = static_cast<int>(st.strongWindows.count());
                if (!evaluable || sn == 0) {
                    out << '\t' << sn << '\t' << sk << "\t-\t-\t-\t-";
                } else {
                    const int windowCnt = genomeWindowCount(gsIt->second);
                    const double W = static_cast<double>(windowCnt);
                    const double sE = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(sn)));
                    const double strongRatio = sE > 0.0 ? static_cast<double>(sk) / sE : 0.0;
                    out << '\t' << sn << '\t' << sk
                        << '\t' << sE
                        << '\t' << strongRatio
                        << '\t' << (windowCnt >= 2 ? breadthLog10P(windowCnt, sk, sn) : 0.0);
                    if (allRatio > 0.0) {
                        out << '\t' << strongRatio / allRatio;
                    } else {
                        out << "\t-";
                    }
                }
                // Strong-only fractions and unique-strong breadth.
                if (st.strongHits > 0) {
                    out << '\t' << static_cast<double>(st.strongLociReads)
                                    / static_cast<double>(st.strongHits);
                } else {
                    out << "\t-";
                }
                if (st.strongUniqTotal > 0) {
                    out << '\t' << static_cast<double>(st.strongUniqLoci)
                                    / static_cast<double>(st.strongUniqTotal);
                } else {
                    out << "\t-";
                }
                if (evaluable && st.strongUniqLoci > 0) {
                    const int windowCnt = genomeWindowCount(gsIt->second);
                    out << '\t' << breadthRatio(windowCnt,
                                                 static_cast<int>(st.strongUniqWindows.count()),
                                                 st.strongUniqLoci);
                } else {
                    out << "\t-";
                }
                // Old top/tie-restricted strong columns (strong AND in the
                // tie set), alongside the all-hits strong columns above.
                {
                    const uint32_t tn = st.strongTieLoci;
                    const int tk = static_cast<int>(st.strongTieWindows.count());
                    if (!evaluable || tn == 0) {
                        out << '\t' << tn << '\t' << tk << "\t-\t-\t-";
                    } else {
                        const int windowCnt = genomeWindowCount(gsIt->second);
                        const double tieRatioVal = breadthRatio(windowCnt, tk, tn);
                        out << '\t' << tn << '\t' << tk
                            << '\t' << tieRatioVal
                            << '\t' << (windowCnt >= 2 ? breadthLog10P(windowCnt, tk, tn) : 0.0);
                        if (allRatio > 0.0 && tieRatioVal >= 0.0) {
                            out << '\t' << tieRatioVal / allRatio;
                        } else {
                            out << "\t-";
                        }
                    }
                }
            }
            if (doMultiBreadth) {
                // Same loci and occupancy model as the 256-window columns,
                // only the window grid is finer (fold the 2048-bit bitmap).
                if (!evaluable) {
                    for (int rep = 0; rep < 9; ++rep) out << "\t-";
                } else {
                    std::bitset<1024> w1024;
                    std::bitset<512> w512;
                    for (size_t i = 0; i < 2048; ++i) {
                        if (st.fineWindows[i]) {
                            w1024.set(i >> 1);
                            w512.set(i >> 2);
                        }
                    }
                    const int ks[3] = {static_cast<int>(w512.count()),
                                       static_cast<int>(w1024.count()),
                                       static_cast<int>(st.fineWindows.count())};
                    const int scales[3] = {512, 1024, 2048};
                    for (int sc = 0; sc < 3; ++sc) {
                        const int windowCnt = genomeWindowCount(gsIt->second, scales[sc]);
                        out << '\t' << ks[sc]
                            << '\t' << breadthRatio(windowCnt, ks[sc], n)
                            << '\t' << (windowCnt >= 2 ? breadthLog10P(windowCnt, ks[sc], n) : 0.0);
                    }
                }
            }
        }
        if (doUnifiedScore) {
            const auto gsIt = sp2genomeSize.find(internalId);
            if (st.bins.empty() || gsIt == sp2genomeSize.end() || gsIt->second == 0) {
                out << "\t-"; // no k-mer positions or no genome size
            } else {
                out << '\t' << computeCoverageMetric(
                    st.bins, st.binReads, st.binReadLen, gsIt->second).unifiedScore;
            }
        }
        if (doTrimBreadth) {
            const auto gsIt = sp2genomeSize.find(internalId);
            const int windowCnt = (gsIt != sp2genomeSize.end() && gsIt->second > 0)
                                      ? genomeWindowCount(gsIt->second) : 0;
            if (st.windowReads.empty() || st.lociReads == 0 || windowCnt < 2) {
                out << "\t-\t-\t-\t-\t-"; // no loci or no usable genome size
            } else {
                // Trim the smallest set of hottest windows whose reads sum to
                // at least trimFrac of the loci reads, then re-evaluate the
                // residual spread over the remaining windows. The number of
                // windows that takes (hotWindows) is itself a concentration
                // statistic: few for a pile-up, many for an even spread.
                std::vector<uint32_t> counts;
                counts.reserve(64);
                for (int w = 0; w < windowCnt && w < 256; ++w) {
                    if (st.windowReads[w] > 0) counts.push_back(st.windowReads[w]);
                }
                std::sort(counts.begin(), counts.end(),
                          [](uint32_t a, uint32_t b) { return a > b; });
                const uint64_t targetMass = static_cast<uint64_t>(
                    std::ceil(static_cast<double>(trimFrac) * static_cast<double>(st.lociReads)));
                const int maxTrim = std::min<int>(static_cast<int>(counts.size()), windowCnt - 2);
                int trim = 0;
                uint32_t trimmedReads = 0;
                while (trim < maxTrim && trimmedReads < targetMass) {
                    trimmedReads += counts[trim];
                    ++trim;
                }
                out << '\t' << trim;
                const uint32_t n2 = st.lociReads - trimmedReads;
                const int k2 = static_cast<int>(counts.size()) - trim;
                const int w2 = windowCnt - trim;
                out << '\t' << static_cast<double>(trimmedReads) / static_cast<double>(st.lociReads);
                if (n2 == 0) {
                    // Everything lived in the trimmed hot windows: a pure
                    // pile-up has no residual breadth or evenness.
                    out << "\t0\t0\t-";
                } else {
                    const double W2 = static_cast<double>(w2);
                    const double E2 = W2 * (1.0 - std::pow(1.0 - 1.0 / W2, static_cast<double>(n2)));
                    out << '\t' << (E2 > 0.0 ? static_cast<double>(k2) / E2 : 0.0)
                        << '\t' << breadthLog10P(w2, k2, n2);
                    // trimmedEvenness: Pielou H / log2(k2) over the windows
                    // that survive the trim -- how even the species' coverage
                    // is once its pulled-hit hot spots are removed. A genuine
                    // species keeps a uniform residue; a shadow's residue
                    // stays lumpy.
                    if (k2 < 2) {
                        out << "\t-";
                    } else {
                        double sumClogC = 0.0;
                        for (size_t i = static_cast<size_t>(trim); i < counts.size(); ++i) {
                            sumClogC += static_cast<double>(counts[i])
                                        * std::log2(static_cast<double>(counts[i]));
                        }
                        const double H = std::log2(static_cast<double>(n2))
                                         - sumClogC / static_cast<double>(n2);
                        out << '\t' << std::max(0.0, H) / std::log2(static_cast<double>(k2));
                    }
                }
            }
            // Same mass-based trim applied to the UNIQUE-top window counts:
            // trimmedUniqRatio (residual breadth k'/E') and trimmedUniqEvenness
            // (Pielou over the surviving unique window counts).
            {
                const int windowCnt = (gsIt != sp2genomeSize.end() && gsIt->second > 0)
                                          ? genomeWindowCount(gsIt->second) : 0;
                std::vector<uint32_t> counts;
                uint64_t un = 0;
                if (!st.uniqueWindowReads.empty() && windowCnt >= 2) {
                    counts.reserve(64);
                    for (int w = 0; w < windowCnt && w < 256; ++w) {
                        if (st.uniqueWindowReads[w] > 0) {
                            counts.push_back(st.uniqueWindowReads[w]);
                            un += st.uniqueWindowReads[w];
                        }
                    }
                }
                if (counts.empty() || un == 0) {
                    out << "\t-\t-";
                } else {
                    std::sort(counts.begin(), counts.end(),
                              [](uint32_t a, uint32_t b) { return a > b; });
                    const uint64_t targetMass = static_cast<uint64_t>(
                        std::ceil(static_cast<double>(trimFrac) * static_cast<double>(un)));
                    const int maxTrim = std::min<int>(static_cast<int>(counts.size()), windowCnt - 2);
                    int trim = 0;
                    uint64_t trimmedReads = 0;
                    while (trim < maxTrim && trimmedReads < targetMass) {
                        trimmedReads += counts[trim];
                        ++trim;
                    }
                    const uint64_t n2 = un - trimmedReads;
                    const int k2 = static_cast<int>(counts.size()) - trim;
                    const int w2 = windowCnt - trim;
                    if (n2 == 0 || k2 == 0) {
                        out << "\t0\t-";
                    } else {
                        const double W2 = static_cast<double>(w2);
                        const double E2 = W2 * (1.0 - std::pow(1.0 - 1.0 / W2, static_cast<double>(n2)));
                        out << '\t' << (E2 > 0.0 ? static_cast<double>(k2) / E2 : 0.0);
                        if (k2 < 2) {
                            out << "\t-";
                        } else {
                            double sumClogC = 0.0;
                            for (size_t i = static_cast<size_t>(trim); i < counts.size(); ++i) {
                                sumClogC += static_cast<double>(counts[i])
                                            * std::log2(static_cast<double>(counts[i]));
                            }
                            const double H = std::log2(static_cast<double>(n2))
                                             - sumClogC / static_cast<double>(n2);
                            out << '\t' << std::max(0.0, H) / std::log2(static_cast<double>(k2));
                        }
                    }
                }
            }
        }
        if (doUniqueBreadth) {
            const auto gsIt = sp2genomeSize.find(internalId);
            const int windowCnt = (gsIt != sp2genomeSize.end() && gsIt->second > 0)
                                      ? genomeWindowCount(gsIt->second) : 0;
            const uint32_t un = st.uniqueLociReads;
            const int uk = static_cast<int>(st.uniqueWindows.count());
            // Positioned fraction of unique-top reads.
            const auto emitUniqLociFrac = [&]() {
                if (st.uniqueTop > 0) {
                    out << '\t' << static_cast<double>(un) / static_cast<double>(st.uniqueTop);
                } else {
                    out << "\t-";
                }
            };
            if (un == 0 || windowCnt < 2) {
                out << '\t' << un;
                emitUniqLociFrac();
                out << '\t' << uk << "\t-\t-";
            } else {
                const double W = static_cast<double>(windowCnt);
                const double E = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(un)));
                out << '\t' << un;
                emitUniqLociFrac();
                out << '\t' << uk
                    << '\t' << (E > 0.0 ? static_cast<double>(uk) / E : 0.0)
                    << '\t' << breadthLog10P(windowCnt, uk, un);
            }
        }
        if (doWindowRuns) {
            const auto gsIt = sp2genomeSize.find(internalId);
            const int windowCnt = (gsIt != sp2genomeSize.end() && gsIt->second > 0)
                                      ? genomeWindowCount(gsIt->second) : 0;
            const auto emitRuns = [&](const std::bitset<256> &bm) {
                const int k = static_cast<int>(bm.count());
                if (windowCnt < 2 || k == 0) {
                    out << "\t-\t-";
                    return;
                }
                const int runs = countWindowRuns(bm, windowCnt);
                const double z = windowRunsZ(windowCnt, k, runs);
                out << '\t' << runs;
                if (std::isnan(z)) {
                    out << "\t-";
                } else {
                    out << '\t' << z;
                }
            };
            emitRuns(st.windows);
            emitRuns(st.uniqueWindows);
        }
        if (doUniqGap) {
            const uint64_t withRunnerUp = st.gapHist.empty()
                ? 0 : st.uniqueTop - st.uniqSole;
            if (st.uniqueTop == 0) {
                out << "\t-\t-\t-";
            } else {
                out << '\t' << static_cast<double>(st.uniqSole) / static_cast<double>(st.uniqueTop);
                if (withRunnerUp == 0) {
                    out << "\t-\t-"; // every unique win had no competitor
                } else {
                    const auto quantile = [&](double q) {
                        const uint64_t target = static_cast<uint64_t>(q * static_cast<double>(withRunnerUp - 1));
                        uint64_t seen = 0;
                        for (int b = 0; b <= 100; ++b) {
                            seen += st.gapHist[b];
                            if (seen > target) return static_cast<double>(b) / 100.0;
                        }
                        return 1.0;
                    };
                    out << '\t' << quantile(0.5) << '\t' << quantile(0.25);
                }
            }
        }
        if (doAdjEvenness) {
            const auto gsIt = sp2genomeSize.find(internalId);
            const bool haveGs = gsIt != sp2genomeSize.end() && gsIt->second > 0;
            if (!haveGs || st.bins.empty()) {
                out << "\t-";
            } else {
                out << '\t' << computeCoverageMetric(
                    st.bins, st.binReads, st.binReadLen, gsIt->second).adjustedEvenness;
            }
            if (!haveGs || st.uniqueBins.empty()) {
                out << "\t-";
            } else {
                out << '\t' << computeCoverageMetric(
                    st.uniqueBins, st.uniqueBinReads, st.uniqueBinReadLen, gsIt->second).adjustedEvenness;
            }
            // evenness2 / uniqEvenness2: Pielou evenness H / log2(k) of the
            // one-locus-per-read window counts (k = occupied windows), over
            // credited and unique-top reads respectively. Unlike adjEvenness
            // it does not mix breadth in (normalized by occupied, not
            // expected, windows), has no uint8 saturation, and no
            // read-internal correlation -- it asks only how even the reads
            // are across the windows the species actually occupies.
            const auto emitPielou = [&](const std::vector<uint32_t> &counts) {
                if (counts.empty()) {
                    out << "\t-";
                    return;
                }
                double sumClogC = 0.0;
                uint64_t n = 0;
                int k = 0;
                for (int w = 0; w < 256; ++w) {
                    const uint32_t c = counts[w];
                    if (c == 0) continue;
                    sumClogC += static_cast<double>(c) * std::log2(static_cast<double>(c));
                    n += c;
                    ++k;
                }
                if (k < 2) {
                    out << "\t-"; // 0 or 1 occupied window: evenness undefined
                } else {
                    const double H = std::log2(static_cast<double>(n)) - sumClogC / static_cast<double>(n);
                    out << '\t' << std::max(0.0, H) / std::log2(static_cast<double>(k));
                }
            };
            emitPielou(st.windowReads);
            emitPielou(st.uniqueWindowReads);
        }
        if (doGenusUniq) {
            const auto gIt = sp2genus.find(internalId);
            if (gIt == sp2genus.end()) {
                out << "\t-"; // no genus rank
            } else {
                const uint64_t mx = genusMaxUniq[gIt->second];
                if (mx == 0) {
                    out << "\t-";
                } else {
                    out << '\t' << static_cast<double>(st.uniqueTop) / static_cast<double>(mx);
                }
            }
        }
        out << '\n';
    }
    out.close();
    delete taxonomy;

    // --- Tie-set size distribution (stdout only) ---
    {
        const std::pair<uint64_t, uint64_t> buckets[] = {
            {1,1},{2,2},{3,5},{6,10},{11,20},{21,50},{51,100},{101,200},{201,UINT64_MAX}};
        uint64_t total = 0, cum = 0;
        for (size_t k = 1; k < tieSetHist.size(); ++k) total += tieSetHist[k];
        std::cout << "Tie-set size distribution (species tied for the top per read):" << std::endl;
        std::cout << "  tieSet\treads\tfraction\tcumulative" << std::endl;
        for (const auto &b : buckets) {
            uint64_t cnt = 0;
            for (size_t k = b.first; k <= b.second && k < tieSetHist.size(); ++k) cnt += tieSetHist[k];
            if (cnt == 0 && b.first > maxTieSet) break;
            cum += cnt;
            std::cout << "  " << b.first;
            if (b.second != b.first) {
                std::cout << '-';
                if (b.second == UINT64_MAX) std::cout << "max"; else std::cout << b.second;
            }
            std::cout << '\t' << cnt << '\t'
                      << (total > 0 ? static_cast<double>(cnt) / total : 0.0) << '\t'
                      << (total > 0 ? static_cast<double>(cum) / total : 0.0) << std::endl;
        }
        std::cout << "  max tie-set size     : " << maxTieSet << std::endl;
        if (maxTieCredit > 0) {
            std::cout << "  excluded from crediting (tie-set > " << maxTieCredit
                      << "): " << tieExcludedReads << " reads" << std::endl;
        }
    }
    std::cout << "Candidate entries      : " << entryCount << std::endl;
    std::cout << "Reads with candidates  : " << readsWithCandidates << std::endl;
    std::cout << "Distinct species       : " << rows.size() << std::endl;
    std::cout << "Tie ratio              : " << tieRatio << std::endl;
    std::cout << "Written to             : " << outputTsv << std::endl;
    return 0;
}
