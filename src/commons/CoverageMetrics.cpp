#include "CoverageMetrics.h"

#include "common.h" // SUBDB_DIR_NAME

#include <dirent.h>
#include <fstream>
#include <iostream>
#include <sstream>

CovMetric computeCoverageMetric(
    const std::vector<uint8_t> &bins,
    uint64_t readCnt,
    uint64_t totalReadLength,
    uint64_t genomeSize)
{
    // c * log2(c) lookup for c in [0, 255] (bins saturate at 255).
    static const std::vector<double> C_LOG2_C = [] {
        std::vector<double> table(256, 0.0);
        for (int i = 1; i < 256; ++i) {
            table[i] = i * std::log2(static_cast<double>(i));
        }
        return table;
    }();

    if (readCnt == 0) {
        return {0.0, 0.0, 0.0, 0.0, 0.0};
    }

    uint64_t totalCount = 0;
    double sum_c_log_c = 0.0;
    int occupiedBins = 0;

    // Macro-bin tracking
    int occupiedMacroBins = 0;
    bool macro_seen[256] = {false};

    uint64_t binLimit64 = std::min<uint64_t>(genomeSize + 1, static_cast<uint64_t>(65536));
    binLimit64 = std::min<uint64_t>(binLimit64, static_cast<uint64_t>(bins.size()));
    const size_t binLimit = static_cast<size_t>(binLimit64);
    for (size_t i = 1; i < binLimit; ++i) {
        uint8_t count = bins[i];
        if (count == 0) continue; // Skip empty bins

        totalCount += count;
        occupiedBins++;
        sum_c_log_c += C_LOG2_C[count];

        size_t macro_bin_idx = i >> 8; // Equivalent to i / 256
        if (!macro_seen[macro_bin_idx]) {
            macro_seen[macro_bin_idx] = true;
            occupiedMacroBins++;
        }
    }

    if (totalCount == 0) {
        return {0.0, 0.0, 0.0, 0.0, 0.0};
    }

    double effective_bins = std::min(65535.0, static_cast<double>(genomeSize));
    if (effective_bins <= 1.0) {
        return {0.0, 0.0, 0.0, 0.0, 0.0};
    }

    // Macro-bin Coverage
    const double max_macro_bins = static_cast<double>(genomeWindowCount(genomeSize));
    double macro_coverage = static_cast<double>(occupiedMacroBins) / max_macro_bins;
    macro_coverage = std::min(1.0, macro_coverage);

    // Coverage (breadth)
    double coverage = static_cast<double>(occupiedBins) / effective_bins;
    coverage = std::min(1.0, coverage);

    // Observed Shannon entropy
    double H_obs = std::log2(static_cast<double>(totalCount)) - (sum_c_log_c / totalCount);
    H_obs = std::max(0.0, H_obs);

    // Standard evenness (normalized against the genome's maximum capacity)
    double max_H_standard = std::log2(effective_bins);
    double evenness = (max_H_standard > 0.0001) ? std::min(1.0, H_obs / max_H_standard) : 0.0;

    // Expected occupied bins under random uniform placement
    double read_length = static_cast<double>(totalReadLength) / static_cast<double>(readCnt);
    double bin_size_bp = static_cast<double>(genomeSize) / effective_bins;
    double bins_per_read = 1.0 + (read_length / bin_size_bp);
    double expected_occupied = effective_bins * (1.0 - std::exp(-(static_cast<double>(readCnt) * bins_per_read) / effective_bins));

    // Expected maximum entropy (Poisson adjusted)
    double expected_max_H = std::log2(std::max(1.0, expected_occupied));

    // Adjusted evenness
    double adjustedEvenness = 0.0;
    if (expected_max_H >= 0.0001) {
        adjustedEvenness = std::min(1.0, H_obs / expected_max_H);
    }

    double unified_score = std::pow(2.0, H_obs) / effective_bins;

    return {evenness, coverage, adjustedEvenness, unified_score, macro_coverage};
}

int genomeWindowCount(uint64_t genomeSize) {
    const double effectiveBins = std::min(65535.0, static_cast<double>(genomeSize));
    const double windows = std::ceil(effectiveBins / 256.0);
    return static_cast<int>(std::min(windows, 256.0));
}

uint16_t coverageLocus(const std::vector<uint16_t> &positions) {
    // Positions are stored sorted and deduplicated, so any 0 ("no position")
    // entries sit at the front.
    size_t first = 0;
    while (first < positions.size() && positions[first] == 0) {
        ++first;
    }
    if (first == positions.size()) {
        return 0;
    }
    return positions[first + (positions.size() - first) / 2];
}

double breadthLog10P(int W, int k, uint32_t n) {
    const double logC = (std::lgamma(W + 1.0) - std::lgamma(k + 1.0) - std::lgamma(W - k + 1.0))
                        / std::log(10.0);
    const double log10P = logC + static_cast<double>(n) * std::log10(static_cast<double>(k) / static_cast<double>(W));
    return log10P > 0.0 ? 0.0 : log10P;
}

std::unordered_map<TaxID, uint64_t> loadSpeciesGenomeSizes(const std::string &dbDir) {
    std::unordered_map<TaxID, uint64_t> sp2genomeSize;

    std::vector<std::string> dirs = {dbDir};
    const std::string listsDir = dbDir + "/" + SUBDB_DIR_NAME;
    DIR *dp = opendir(listsDir.c_str());
    if (dp != nullptr) {
        struct dirent *entry;
        while ((entry = readdir(dp)) != nullptr) {
            const std::string name = entry->d_name;
            if (name == "." || name == "..") {
                continue;
            }
            dirs.push_back(listsDir + "/" + name);
        }
        closedir(dp);
    }

    bool anyOpened = false;
    for (const std::string &dir : dirs) {
        const std::string fileName = dir + "/species2genomeSize.tsv";
        std::ifstream infile(fileName);
        if (!infile.is_open()) {
            continue;
        }
        anyOpened = true;
        std::string line;
        while (std::getline(infile, line)) {
            if (line.empty()) continue;
            const size_t tab1 = line.find('\t');
            if (tab1 == std::string::npos) continue;
            const size_t tab2 = line.find('\t', tab1 + 1);
            if (tab2 == std::string::npos) continue;

            // Exception-free parsing (the project is built with -fno-exceptions).
            const std::string spIdStr = line.substr(0, tab1);
            const std::string sizeStr = line.substr(tab2 + 1);
            char *endPtr = nullptr;
            const unsigned long long spId = std::strtoull(spIdStr.c_str(), &endPtr, 10);
            if (endPtr == spIdStr.c_str()) continue; // no parseable species id
            const unsigned long long genomeSize = std::strtoull(sizeStr.c_str(), &endPtr, 10);
            if (endPtr == sizeStr.c_str()) continue; // no parseable genome size
            sp2genomeSize[static_cast<TaxID>(spId)] = static_cast<uint64_t>(genomeSize);
        }
    }
    if (!anyOpened) {
        std::cout << "Warning: could not open species2genomeSize.tsv in " << dbDir
                  << " (or its " << SUBDB_DIR_NAME << " subdirectories);"
                  << " genome-size-based metrics will be skipped." << std::endl;
    }
    return sp2genomeSize;
}
