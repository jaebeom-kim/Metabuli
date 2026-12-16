#ifndef METABULI_COVERAGEMETRICS_H
#define METABULI_COVERAGEMETRICS_H

// Per-species genome-coverage metrics shared by the classify report
// (Classifier/Taxonomer/Reporter) and the candidate tools
// (filter-candidates / inspect-candidates): bin-histogram evenness and
// unified score, the 256-window macro grid, one-locus-per-read breadth
// (k/E with its significance bound), and the genome-size table they need.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "NcbiTaxonomy.h"

struct CovMetric {
    double evenness;
    double coverage;
    double adjustedEvenness;
    double unifiedScore;
    double macroCoverage;
    double breadthRatio = -1.0;
    double evenness2 = -1.0; // Pielou window evenness of sole-winner read loci
};

// Compute genome-coverage metrics for one species from its per-bin hit counts.
// `bins` is a genome-position histogram (posId -> count), `readCnt` the number
// of reads contributing to it, `totalReadLength` their summed length,
// `genomeSize` the species genome size.
CovMetric computeCoverageMetric(
    const std::vector<uint8_t> &bins,
    uint64_t readCnt,
    uint64_t totalReadLength,
    uint64_t genomeSize);

// Number of macro windows (<= 256) the genome's position bins are grouped into.
int genomeWindowCount(uint64_t genomeSize);

// Same, for an arbitrary split of the 65536-bin position space into up to
// maxWindows windows (genomeWindowCount(g) == genomeWindowCount(g, 256)).
inline int genomeWindowCount(uint64_t genomeSize, int maxWindows) {
    const double effectiveBins = std::min(65535.0, static_cast<double>(genomeSize));
    const double perWindow = 65536.0 / static_cast<double>(maxWindows);
    const double windows = std::ceil(effectiveBins / perWindow);
    return static_cast<int>(std::min(windows, static_cast<double>(maxWindows)));
}

// One representative genome locus for a read's candidate: the median of its
// (sorted, deduplicated) k-mer position bins, ignoring 0 ("no position").
// Returns 0 when the candidate carries no position information.
uint16_t coverageLocus(const std::vector<uint16_t> &positions);

// log10 of the uniform-placement tail bound P(n loci occupy <= k of W windows)
// <= C(W,k) * (k/W)^n, clamped at 0. Significance guard for the breadth gates.
double breadthLog10P(int W, int k, uint32_t n);

// Breadth ratio k/E: occupied windows k over the uniform-placement expectation
// E = W(1 - (1 - 1/W)^n) for n one-locus-per-read loci in W windows. Same
// formula as inspect-candidates' `ratio` column and filter-candidates'
// --min-breadth-ratio gate. Returns -1 (not evaluable) when W < 2 or n == 0.
inline double breadthRatio(int windowCnt, int occupiedWindows, uint64_t lociReads) {
    if (windowCnt < 2 || lociReads == 0) {
        return -1.0;
    }
    const double W = static_cast<double>(windowCnt);
    const double E = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(lociReads)));
    return E > 0.0 ? static_cast<double>(occupiedWindows) / E : -1.0;
}

// Pielou evenness H / log2(k) of one-locus-per-read window counts (k =
// occupied windows). Unlike the entropy-based adjusted evenness it does not
// mix breadth in (normalized by occupied, not expected, windows), has no
// histogram saturation, and no read-internal correlation. Returns -1 when
// fewer than 2 windows are occupied.
inline double pielouWindowEvenness(const std::vector<uint32_t> &windowReads) {
    double sumClogC = 0.0;
    uint64_t n = 0;
    int k = 0;
    for (const uint32_t c : windowReads) {
        if (c == 0) continue;
        sumClogC += static_cast<double>(c) * std::log2(static_cast<double>(c));
        n += c;
        ++k;
    }
    if (k < 2) {
        return -1.0;
    }
    const double H = std::log2(static_cast<double>(n)) - sumClogC / static_cast<double>(n);
    return std::max(0.0, H) / std::log2(static_cast<double>(k));
}

// Load speciesId -> genome size from species2genomeSize.tsv (col0 = speciesId,
// col2 = genome size). The file sits next to each k-mer list: at the top level
// for classic DBs, under kmer-lists/<name>/ for sub-DB layout DBs. Warns and
// returns an empty map when no file is found anywhere.
std::unordered_map<TaxID, uint64_t> loadSpeciesGenomeSizes(const std::string &dbDir);

#endif // METABULI_COVERAGEMETRICS_H
