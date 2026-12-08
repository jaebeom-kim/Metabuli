#include "Classifier.h"
#include "CandidateDBReader.h"
#include "FileUtil.h"
#include "QueryIndexer.h"
#include "InterleavedKSeqWrapper.h"
#include "common.h"

#include <cerrno>
#include <cstdlib>
#include <iomanip>
#include <sys/stat.h>
#include <limits>
#include <variant>

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace {
inline void saturatingAddBins(uint8_t *dst, const uint8_t *src, size_t count) {
    size_t i = 0;
#if defined(__ARM_NEON) || defined(__ARM_NEON__)
    for (; i + 16 <= count; i += 16) {
        uint8x16_t a = vld1q_u8(dst + i);
        uint8x16_t b = vld1q_u8(src + i);
        vst1q_u8(dst + i, vqaddq_u8(a, b));
    }
#elif defined(__SSE2__)
    for (; i + 16 <= count; i += 16) {
        __m128i a = _mm_loadu_si128(reinterpret_cast<const __m128i *>(dst + i));
        __m128i b = _mm_loadu_si128(reinterpret_cast<const __m128i *>(src + i));
        _mm_storeu_si128(reinterpret_cast<__m128i *>(dst + i), _mm_adds_epu8(a, b));
    }
#endif
    for (; i < count; ++i) {
        const int sum = dst[i] + src[i];
        dst[i] = (sum > 255) ? 255 : static_cast<uint8_t>(sum);
    }
}

inline void addScoreToClade(
    TaxonomyWrapper *taxonomy,
    TaxID taxId,
    double score,
    std::unordered_map<TaxID, double> &cladeScoreSums)
{
    if (taxId == 0 || !taxonomy->nodeExists(taxId)) {
        return;
    }

    const TaxonNode *taxon = taxonomy->taxonNode(taxId);
    cladeScoreSums[taxon->taxId] += score;
    while (taxon->parentTaxId != taxon->taxId && taxonomy->nodeExists(taxon->parentTaxId)) {
        taxon = taxonomy->taxonNode(taxon->parentTaxId);
        cladeScoreSums[taxon->taxId] += score;
    }
}

inline void addAverageScoresToMap(
    const std::unordered_map<TaxID, double> &cladeScoreSums,
    const std::unordered_map<TaxID, TaxonCounts> &cladeCounts,
    std::unordered_map<TaxID, double> &avgScores)
{
    avgScores.reserve(avgScores.size() + cladeScoreSums.size());
    for (const auto &taxScore : cladeScoreSums) {
        auto countIt = cladeCounts.find(taxScore.first);
        if (countIt == cladeCounts.end() || countIt->second.cladeCount == 0) {
            continue;
        }

        avgScores[taxScore.first] = taxScore.second / static_cast<double>(countIt->second.cladeCount);
    }
}

inline bool parseTaxId(const std::string &value, TaxID &taxId) {
    errno = 0;
    char *parseEnd = nullptr;
    const long long parsed = std::strtoll(value.c_str(), &parseEnd, 10);
    if (errno == ERANGE
        || parseEnd == value.c_str()
        || *parseEnd != '\0'
        || parsed < std::numeric_limits<TaxID>::min()
        || parsed > std::numeric_limits<TaxID>::max()) {
        return false;
    }

    taxId = static_cast<TaxID>(parsed);
    return true;
}

inline bool parseDouble(const std::string &value, double &number) {
    errno = 0;
    char *parseEnd = nullptr;
    const double parsed = std::strtod(value.c_str(), &parseEnd);
    if (errno == ERANGE || parseEnd == value.c_str() || *parseEnd != '\0') {
        return false;
    }

    number = parsed;
    return true;
}

inline std::string replaceSuffix(
    const std::string &value,
    const std::string &suffix,
    const std::string &replacement)
{
    if (value.size() >= suffix.size()
        && value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0) {
        return value.substr(0, value.size() - suffix.size()) + replacement;
    }

    return value + replacement;
}

inline std::string filteredReportFileName(const std::string &classificationFileName) {
    return replaceSuffix(classificationFileName, "_classifications.tsv", "_filtered_report.tsv");
}

inline std::string filteredKronaFileName(const std::string &classificationFileName) {
    return replaceSuffix(classificationFileName, "_classifications.tsv", "_filtered_krona.html");
}

// Total bytes of the query input(s), the denominator for byte-based progress.
// Interleaved input is traversed once per mate stream, so file0 counts twice.
inline size_t queryInputBytes(const LocalParameters & par) {
    struct stat st;
    size_t total = 0;
    if (stat(par.filenames[0].c_str(), &st) == 0) {
        total += static_cast<size_t>(st.st_size);
    }
    if (par.seqMode == 2) {
        const std::string & second = par.pairedFileInput() ? par.filenames[1] : par.filenames[0];
        if (stat(second.c_str(), &st) == 0) {
            total += static_cast<size_t>(st.st_size);
        }
    }
    return total;
}

// Report how far the readers have advanced through the query input. Byte-based
// (compressed bytes for gzip), so no upfront read-counting pass is needed.
inline void printQueryProgress(MetabuliKSeqWrapper * kseq1, MetabuliKSeqWrapper * kseq2, size_t totalBytes) {
    if (totalBytes == 0) {
        return;
    }
    size_t consumed = kseq1->getSourceOffset();
    if (kseq2 != nullptr) {
        consumed += kseq2->getSourceOffset();
    }
    if (consumed == 0) { // source without a byte offset (e.g., stdin)
        return;
    }
    double pct = 100.0 * static_cast<double>(consumed) / static_cast<double>(totalBytes);
    if (pct > 100.0) {
        pct = 100.0;
    }
    std::cout << "Progress               : " << std::fixed << std::setprecision(1) << pct << "%" << std::endl;
    std::cout.unsetf(std::ios::fixed | std::ios::scientific);
    std::cout << std::setprecision(6);
}
}

Classifier::Classifier(LocalParameters & par, bool candidateMode) : par(par) {
    dbDir = par.filenames[1 + par.pairedFileInput()];
    matchPerKmer = par.matchPerKmer;
    subDbs = resolveSubDbs(dbDir, par.subDbList);
    // The umbrella db.parameters defines the k-mer space. A database without a
    // top-level file (sub-DB-only layout) falls back to the first selected
    // sub-DB; validateSubDbs() checks that they all agree anyway.
    if (fileExist(dbDir + "/db.parameters")) {
        loadDbParameters(par, dbDir);
    } else {
        loadDbParameters(par, subDbs[0].dir);
    }
    kmerFormat = par.kmerFormat;
    if (subDbs.size() > 1) {
        if (!candidateMode) {
            cout << "Searching " << subDbs.size() << " sub-DBs:";
            for (const SubDbEntry & sub : subDbs) {
                cout << " " << sub.name;
            }
            cout << endl;
        }
        par.dbTotalLength = totalDbSize(subDbs);
    } else if (subDbs[0].dir != dbDir) {
        // Single sub-DB selected out of a kmer-lists layout: its own length,
        // not the database-level Total_seq_length loadDbParameters imported.
        par.dbTotalLength = totalDbSize(subDbs);
    } else if (par.dbTotalLength == 0) {
        par.dbTotalLength = readDbSize(subDbs[0].dir);
    }

    if (!candidateMode) {
        cout << "Database name : " << par.dbName << endl;
        cout << "Creation date : " << par.dbDate << endl;
    }

    taxonomy = loadTaxonomy(dbDir, par.taxonomyPath);
    validateSubDbs(dbDir, subDbs, taxonomy->getMaxTaxID());

    if (par.precisionMode != 0) {
        preciseModePreset(par);
    }

    // Candidate mode classifies from a candidate DB: no k-mer search happens,
    // so the pattern/code announcements below are noise. The pattern itself is
    // still constructed (Taxonomer reads its dimensions), just quietly.
    std::ostringstream patternLogSink;
    std::streambuf * stdoutBuf = nullptr;
    if (candidateMode) {
        stdoutBuf = std::cout.rdbuf(patternLogSink.rdbuf());
    }

    if (kmerFormat == 1) {
        metamerPattern = new LegacyPattern(std::make_unique<RegularGeneticCode>(), 8);
        cerr << "Warning: the specified database uses an old k-mer format." << endl;
        cerr << "   E-value calculation is not supported." << endl;
        par.maxEValue = 0;
    } else if (!par.customMetamer.empty()) {
        int codeNum = getCodeNum(par.customMetamer);
        if (codeNum == 1) {
            if (par.spaceMask.empty()) {
                cout << "Using SingleCodePattern with custom metamer." << endl;
                metamerPattern = new SingleCodePattern(par.customMetamer);
            } else {
                cout << "Using SpacedPattern with custom metamer." << endl;
                uint32_t mask = parseMask(par.spaceMask.c_str());
                metamerPattern = new SpacedPattern(par.customMetamer, mask);
            }
        } else if (codeNum > 1) {
            metamerPattern = new MultiCodePattern(par.customMetamer);
        }
    } else if (kmerFormat == 2) {
        if (par.spaceMask.empty()) {
            cout << "Using SingleCodePattern with RegularGeneticCode" << endl;
            metamerPattern = new SingleCodePattern(std::make_unique<RegularGeneticCode>(), 8);
        } else {
            cout << "Using SpacedPattern with RegularGeneticCode" << endl;
            uint32_t mask = parseMask(par.spaceMask.c_str());
            metamerPattern = new SpacedPattern(std::make_unique<RegularGeneticCode>(), __builtin_popcount(mask), mask);
        }
    }

    if (candidateMode) {
        std::cout.rdbuf(stdoutBuf);
    }

    if (par.storeKmerPos) {
        C_LOG2_C.resize(256);
        for (int i = 1; i < 256; ++i) {
            C_LOG2_C[i] = i * std::log2(static_cast<double>(i));
        }
    }

    if (!candidateMode) {
        kmerExtractor = new KmerExtractor(par, metamerPattern);
        queryIndexer = new QueryIndexer(par);
        std::vector<std::string> subDbDirs;
        for (const SubDbEntry & sub : subDbs) {
            subDbDirs.push_back(sub.dir);
        }
        kmerMatcher = new KmerMatcher(par, taxonomy, metamerPattern, subDbDirs);
    }
    reporter = new Reporter(par, taxonomy);
}

template <typename MatchType>
bool Classifier::searchSubDbs(
    const Buffer<Kmer> * queryKmerBuffer,
    Buffer<MatchType> * matchBuffer)
{
    constexpr bool withPos = std::is_same<MatchType, MatchWithPos>::value;
    std::cout << "Query k-mer number     : " << KmerMatcher::countQueryKmers(queryKmerBuffer) << std::endl;
    for (const SubDbEntry & sub : subDbs) {
        if (subDbs.size() > 1) {
            std::cout << "Searching " << sub.name << " database" << std::endl;
        }
        bool searchComplete;
        if constexpr (withPos) {
            searchComplete = kmerMatcher->matchKmersWithPos(queryKmerBuffer, matchBuffer, sub.dir);
        } else {
            searchComplete = kmerMatcher->matchKmers(queryKmerBuffer, matchBuffer, sub.dir);
        }
        if (!searchComplete) { // buffer overflow; the caller retries the batch
            return false;
        }
        std::cout << "K-mer match count      : " << kmerMatcher->getLastMatchCnt() << std::endl;
    }
    return true;
}

template <typename MatchType>
size_t Classifier::dedupMatches(Buffer<MatchType> * matchBuffer) {
    constexpr bool withPos = std::is_same<MatchType, MatchWithPos>::value;
    const size_t n = matchBuffer->startIndexOfReserve;
    if (n < 2) {
        return 0;
    }
    MatchType * m = matchBuffer->buffer;
    // Matches are sorted by (query, species, frame, pos, taxId, ...), so all
    // duplicates of one query k-mer vs. one species lie in one small run; they
    // are not necessarily adjacent within it (taxId sorts before the target
    // k-mer value), hence the inner scan over the run's kept matches.
    size_t w = 0;         // next write slot
    size_t runStart = 0;  // first kept match of the current run
    for (size_t r = 0; r < n; ++r) {
        bool duplicate = false;
        if (w > 0
            && m[w - 1].qKmer.qInfo.sequenceID == m[r].qKmer.qInfo.sequenceID
            && m[w - 1].tKmer.tInfo.speciesId == m[r].tKmer.tInfo.speciesId
            && m[w - 1].qKmer.qInfo.frame == m[r].qKmer.qInfo.frame
            && m[w - 1].qKmer.qInfo.pos == m[r].qKmer.qInfo.pos) {
            for (size_t k = runStart; k < w; ++k) {
                bool sameHit = m[k].qKmer.value == m[r].qKmer.value
                               && m[k].tKmer.value == m[r].tKmer.value;
                if constexpr (withPos) {
                    sameHit = sameHit && m[k].posId == m[r].posId;
                }
                if (sameHit) {
                    if (m[k].tKmer.tInfo.taxId != m[r].tKmer.tInfo.taxId) {
                        // What a build-time merge would have stored.
                        m[k].tKmer.tInfo.taxId =
                            taxonomy->LCA(m[k].tKmer.tInfo.taxId, m[r].tKmer.tInfo.taxId);
                    }
                    duplicate = true;
                    break;
                }
            }
        } else {
            runStart = w;
        }
        if (duplicate) {
            continue;
        }
        if (w != r) {
            m[w] = m[r];
        }
        ++w;
    }
    matchBuffer->startIndexOfReserve = w;
    return n - w;
}

Classifier::~Classifier() {
    delete taxonomy;
    delete queryIndexer;
    delete kmerExtractor;
    delete kmerMatcher;
    delete reporter;
    delete geneticCode;
    delete metamerPattern;
    if (mappingResList) delete[] mappingResList;
}


uint64_t Classifier::calculateBufferSize(
    uint64_t queryListSize,
    uint64_t matchPerKmer,
    int mode) 
{
    int matchSize = mode == 1 ? sizeof(Match) : sizeof(MatchWithPos);

    size_t totalBytes = (size_t) par.ramUsage * 1024 * 1024 * 1024;
    size_t bytesPerThread = 
        1024 * 1024 * matchSize + // local match buffer 32 MB
        1024 * 1024 * 4 * sizeof(Kmer) +  // DeltaIdxReader::valueBuffer 64 MB
        1024 * 1024 * 4 * sizeof(uint16_t) +   // DeltaIdxReader::deltaBuffer 2 MB
        1024 * 1024 * 4 * sizeof(uint32_t);    // DeltaIdxReader::infoBuffer 4 MB
    
    if (mode != 1) {
        bytesPerThread += 1024 * 1024 * 4 * sizeof(uint16_t); // DeltaIdxReader::posBuffer 2 MB
    }

    size_t overhead = 128 * 1024 * 1024; // 128MB
    size_t queryListBytes = queryListSize * (sizeof(Query) + 150); //  104,857,600
    size_t availableBytes = totalBytes - (par.threads * bytesPerThread) - overhead - queryListBytes; 
    size_t bytePerKmer = sizeof(Kmer) + matchPerKmer * matchSize;
    size_t totalSize = availableBytes / bytePerKmer;
    return totalSize;
}

void Classifier::collectClassificationStats(
    const string &classificationFileName,
    unordered_map<TaxID, unsigned int> &classificationCounts,
    unordered_map<TaxID, double> &cladeScoreSums)
{
    ifstream classificationFile(classificationFileName);
    if (!classificationFile.is_open()) {
        cerr << "Error: Could not open classification results file " << classificationFileName << endl;
        return;
    }

    unordered_map<TaxID, TaxID> external2internalTaxID;
    taxonomy->getExternal2internalTaxID(external2internalTaxID);

    int taxIdCol = -1;
    int scoreCol = -1;
    string line;
    while (getline(classificationFile, line)) {
        if (line.empty()) {
            continue;
        }

        if (line[0] == '#') {
            vector<string> columns = TaxonomyWrapper::splitByDelimiter(line, "\t", 16);
            for (size_t i = 0; i < columns.size(); ++i) {
                if (columns[i] == "taxID") {
                    taxIdCol = static_cast<int>(i);
                } else if (columns[i] == "score") {
                    scoreCol = static_cast<int>(i);
                }
            }
            continue;
        }

        vector<string> columns = TaxonomyWrapper::splitByDelimiter(line, "\t", 16);
        if (columns.empty() || columns[0] == "0") {
            classificationCounts[0]++;
            continue;
        }

        if (taxIdCol < 0
            || scoreCol < 0
            || static_cast<size_t>(taxIdCol) >= columns.size()
            || static_cast<size_t>(scoreCol) >= columns.size()) {
            continue;
        }

        TaxID externalTaxId = 0;
        if (!parseTaxId(columns[taxIdCol], externalTaxId)) {
            continue;
        }

        auto taxIt = external2internalTaxID.find(externalTaxId);
        if (taxIt == external2internalTaxID.end()) {
            continue;
        }

        TaxID taxId = taxIt->second;
        classificationCounts[taxId]++;

        double score = 0.0;
        if (parseDouble(columns[scoreCol], score)) {
            addScoreToClade(taxonomy, taxId, score, cladeScoreSums);
        }
    }
}
    
void Classifier::preciseModePreset(LocalParameters & par) {
    uint32_t mask = parseMask(par.spaceMask.c_str());
    size_t windowSize = par.spaceMask.length();
    size_t kmerLen = __builtin_popcount(mask);

    float minScoreCp = par.minScore;
    float minSpScoreCp = par.minSpScore;
    double maxEValueCp = par.maxEValue;

    if (par.precisionMode == 1) { // short-read preset
        if (windowSize == kmerLen || kmerLen == 0) {
            std::cout << "Using short-read presets for contiguous k-mer search: " << std::endl;
            std::cout << "   --min-score 0.15 --min-sp-score 0.5 -e 0.001" << std::endl;
            par.minScore = 0.15;
            par.minSpScore = 0.5;
            par.maxEValue = 0.001;
        } else {
            std::cout << "Using short-read presets for spaced k-mer search: " << std::endl;
            std::cout << "   --min-score 0.2 --min-sp-score 0.6 -e 0.001" << std::endl;
            par.minScore = 0.2;
            par.minSpScore = 0.6;
            par.maxEValue = 0.001;
        }
    } else if (par.precisionMode == 2) { // HiFi long-read preset
        std::cout << "Using HiFi long-read presets: " << std::endl;
        std::cout << "   --min-score 0.07 --min-sp-score 0.3 -e 0.001" << std::endl;
        par.minScore = 0.07;
        par.minSpScore = 0.3;
        par.maxEValue = 0.001;
    }

    if (minScoreCp != 0 && minScoreCp != par.minScore) {
        std::cout << "Overriding preset --min-score " << par.minScore << " with user specified value " << minScoreCp << std::endl;
        par.minScore = minScoreCp;
    }
    if (minSpScoreCp != 0 && minSpScoreCp != par.minSpScore) {
        std::cout << "Overriding preset --min-sp-score " << par.minSpScore << " with user specified value " << minSpScoreCp << std::endl;
        par.minSpScore = minSpScoreCp;
    }
    if (maxEValueCp != 1 && maxEValueCp != par.maxEValue) {
        std::cout << "Overriding preset --e-value " << par.maxEValue << " with user specified value " << maxEValueCp << std::endl;
        par.maxEValue = maxEValueCp;
    }

}


void Classifier::writeUnclassifiedReads(const std::vector<std::string> & queryFiles, bool interleaved) {
    if (queryFiles.empty() || queryFiles[0].empty()) {
        std::cout << "Warning: --unclassified requested but no query file is available; skipping." << std::endl;
        return;
    }
    // printSpecifiedReads re-reads the query with KSeqFactory, which cannot read BAM.
    for (const std::string & qf : queryFiles) {
        if (hasBamExtension(qf)) {
            std::cout << "Warning: --unclassified is not supported for BAM query input; skipping." << std::endl;
            return;
        }
    }

    // Read indices whose classification is 0 (unclassified) from the per-read
    // classification file, in file (= query) order.
    const std::string classFile = reporter->getClassificationFileName();
    std::vector<size_t> unclassifiedIdxs;
    reporter->getReadsClassifiedToClade(-1, classFile, unclassifiedIdxs);
    std::cout << "Unclassified reads     : " << unclassifiedIdxs.size() << std::endl;

    const std::string outBase = replaceSuffix(classFile, "_classifications.tsv", "_unclassified");
    par.extractMode = 0; // let printSpecifiedReads choose FASTA/FASTQ by input type

    if (interleaved) {
        // Read indices are pair indices; expand to physical records (2i, 2i+1).
        std::vector<size_t> physicalIdxs;
        physicalIdxs.reserve(unclassifiedIdxs.size() * 2);
        for (const size_t idx : unclassifiedIdxs) {
            physicalIdxs.push_back(idx * 2);
            physicalIdxs.push_back(idx * 2 + 1);
        }
        std::string outName = outBase;
        reporter->printSpecifiedReads(physicalIdxs, queryFiles[0], outName);
        std::cout << "Unclassified reads written to: " << outName << std::endl;
    } else {
        for (size_t k = 0; k < queryFiles.size(); ++k) {
            std::string outName = (k == 0) ? outBase : (outBase + "_2");
            reporter->printSpecifiedReads(unclassifiedIdxs, queryFiles[k], outName);
            std::cout << "Unclassified reads written to: " << outName << std::endl;
        }
    }
}

void Classifier::classifyReads() {
    Buffer<Kmer> queryKmerBuffer;
    Buffer<Match> matchBuffer;
    vector<Query> queryList;
    queryList.reserve(512 * 1024);

    reporter->openReadClassificationFile();
    reporter->openSpeciesCandidateFile();

    const size_t queryTotalBytes = queryInputBytes(par); // progress denominator
    bool complete = false;
    SeqEntry * savedSeq_1 = new SeqEntry();
    SeqEntry * savedSeq_2 = new SeqEntry(); 
    uint64_t processedReadCnt = 0;
    std::unordered_map<TaxID, double> cladeScoreSums;

    std::cout << "--------------------" << std::endl;
    while (!complete) {
        MetabuliKSeqWrapper* kseq1 = createQueryKseqWrapper(par.filenames[0], par.filenames[0], par.interleaved, 0);
        MetabuliKSeqWrapper* kseq2 = par.seqMode == 2 ? createQueryKseqWrapper(par.filenames[0], par.filenames[1], par.interleaved, 1) : nullptr;

        // Move kseq to unprocessed reads
        for (size_t i = 0; i < processedReadCnt; i++) {
            kseq1->ReadEntry();
            if (par.seqMode == 2) { kseq2->ReadEntry(); }
        }

        size_t queryKmerBufferSize = calculateBufferSize(queryList.size(), matchPerKmer, 1);
        queryKmerBuffer.reallocateMemory(queryKmerBufferSize);
        matchBuffer.reallocateMemory(queryKmerBufferSize * matchPerKmer);

        bool moreReads = true;
        while (moreReads) {
            queryList.clear(); // TODO: use reserve and push_back instead
            queryKmerBuffer.init();
            matchBuffer.startIndexOfReserve = 0;
            // matchBuffer.init();

            // 1) Extract query k-mers
            time_t start = time(nullptr);
            std::cout << "Query k-mer extraction : " << std::flush;
            uint64_t seqCnt = 0;
            moreReads = kmerExtractor->extractQueryKmers(
                    queryKmerBuffer,
                    queryList,
                    seqCnt,
                    savedSeq_1,
                    savedSeq_2,
                    kseq1,
                    kseq2);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // 2) Sort k-mers
            start = time(nullptr);
            std::cout << "Query k-mer sorting    : " << std::flush;
            SORT_PARALLEL(queryKmerBuffer.buffer, queryKmerBuffer.buffer + queryKmerBuffer.startIndexOfReserve, Kmer::compareQueryKmer);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // for (size_t i = 0; i < queryKmerBuffer.startIndexOfReserve; i++) {
            //     if (queryKmerBuffer.buffer[i].qInfo.sequenceID == 1003) {
            //         cout << "Sorted Kmer: ";
            //         metamerPattern->printDNA(queryKmerBuffer.buffer[i].value); cout << endl;
            //     }
            // }
            // 3) Match k-mers
            start = time(nullptr);
            bool searchComplete = searchSubDbs<Match>(&queryKmerBuffer, &matchBuffer);
            if (searchComplete) {

                // 4) Sort matches
                kmerMatcher->sortMatches(&matchBuffer);
                if (subDbs.size() > 1) {
                    size_t removed = dedupMatches(&matchBuffer);
                    std::cout << "Cross-sub-DB duplicates: " << removed << std::endl;
                }

                // 5) Assign taxonomy
                assignTaxonomy(matchBuffer.buffer, matchBuffer.startIndexOfReserve, queryList, par);
                reporter->writeSpeciesCandidates(queryList, processedReadCnt);
                for (const Query &query : queryList) {
                    if (query.classification != 0) {
                        addScoreToClade(taxonomy, query.classification, query.idScore, cladeScoreSums);
                    }
                }

                // 6) Write classification results
                start = time(nullptr);
                std::cout << "Writing results        : " << std::flush;
                reporter->writeReadClassification(queryList);
                processedReadCnt += seqCnt;                    
                std::cout << difftime(time(nullptr), start) << " s" << std::endl;
                std::cout << "Processed read count   : " << processedReadCnt << std::endl;
                printQueryProgress(kseq1, kseq2, queryTotalBytes);
            } else {
                matchPerKmer *= 2;
                moreReads = true;
                std::cout << "--match-per-kmer was increased to " << matchPerKmer << " and searching again..." << std::endl;
                // The batch is retried from processedReadCnt by re-opening the query
                // file, so any read saved when its k-mer buffer filled is stale. Drop
                // it, otherwise it is prepended out of order (and duplicated) on retry.
                savedSeq_1->name.clear();
                savedSeq_1->s.clear();
                savedSeq_2->name.clear();
                savedSeq_2->s.clear();
                break;
            }
            std::cout << "--------------------" << std::endl;

        }
        delete kseq1;
        if (par.seqMode == 2) {
            delete kseq2;
        }
        if (!moreReads) {
            complete = true;
        }
        std::cout << "--------------------" << std::endl;
    }
    delete savedSeq_1;
    delete savedSeq_2;
    std::cout << "Total k-mer match count: " << kmerMatcher->getTotalMatchCnt() << std::endl;    
    reporter->closeReadClassificationFile();
    reporter->closeSpeciesCandidateFile();

    std::unordered_map<TaxID, std::vector<TaxID>> parentToChildren = taxonomy->getParentToChildren();
    unordered_map<TaxID, TaxonCounts> cladeCounts = taxonomy->getCladeCounts(taxCounts, parentToChildren);
    std::unordered_map<TaxID, double> avgScores;
    addAverageScoresToMap(cladeScoreSums, cladeCounts, avgScores);
    reporter->writeReportFile(processedReadCnt, cladeCounts, avgScores, ReportType::Default);

    if (par.minAvgScore > 0) {
        const string classificationFileName = reporter->getClassificationFileName();
        const string filteredClassificationFileName = classificationFileName + ".filtered";
        reporter->filterClassificationFile(
            classificationFileName,
            filteredClassificationFileName,
            avgScores,
            par.minAvgScore
        );

        unordered_map<TaxID, unsigned int> filteredTaxCounts;
        std::unordered_map<TaxID, double> filteredCladeScoreSums;
        collectClassificationStats(filteredClassificationFileName, filteredTaxCounts, filteredCladeScoreSums);
        unordered_map<TaxID, TaxonCounts> filteredCladeCounts =
            taxonomy->getCladeCounts(filteredTaxCounts, parentToChildren);
        std::unordered_map<TaxID, double> filteredAvgScores;
        addAverageScoresToMap(filteredCladeScoreSums, filteredCladeCounts, filteredAvgScores);

        reporter->setReportFileName(filteredReportFileName(classificationFileName));
        reporter->writeReportFile(
            processedReadCnt,
            filteredCladeCounts,
            filteredAvgScores,
            ReportType::Default,
            filteredKronaFileName(classificationFileName));
    }

    if (par.unclassified) {
        std::vector<std::string> queryFiles;
        queryFiles.push_back(par.filenames[0]);
        if (par.pairedFileInput()) {
            queryFiles.push_back(par.filenames[1]);
        }
        writeUnclassifiedReads(queryFiles, par.interleaved);
    }

    std::cout << "Taxonomic classification completed." << std::endl;

}

void Classifier::generateCandidates() {
    // When the DB carries k-mer positions (par.storeKmerPos, set by
    // loadDbParameters), match with MatchWithPos so each candidate can record the
    // genome bins it touched; otherwise use the lighter position-less path.
    if (par.storeKmerPos) {
        std::cout << "Storing k-mer positions per candidate species." << std::endl;
        generateCandidatesImpl<MatchWithPos>();
    } else {
        generateCandidatesImpl<Match>();
    }
}

template <typename MatchType>
void Classifier::generateCandidatesImpl() {
    constexpr bool withPos = std::is_same<MatchType, MatchWithPos>::value;
    Buffer<Kmer> queryKmerBuffer;
    Buffer<MatchType> matchBuffer;
    vector<Query> queryList;
    queryList.reserve(512 * 1024);

    reporter->openSpeciesCandidateFile();

    const size_t queryTotalBytes = queryInputBytes(par); // progress denominator
    bool complete = false;
    SeqEntry * savedSeq_1 = new SeqEntry();
    SeqEntry * savedSeq_2 = new SeqEntry();
    uint64_t processedReadCnt = 0;

    std::cout << "--------------------" << std::endl;
    while (!complete) {
        MetabuliKSeqWrapper* kseq1 = createQueryKseqWrapper(par.filenames[0], par.filenames[0], par.interleaved, 0);
        MetabuliKSeqWrapper* kseq2 = par.seqMode == 2 ? createQueryKseqWrapper(par.filenames[0], par.filenames[1], par.interleaved, 1) : nullptr;

        // Move kseq to unprocessed reads
        for (size_t i = 0; i < processedReadCnt; i++) {
            kseq1->ReadEntry();
            if (par.seqMode == 2) { kseq2->ReadEntry(); }
        }

        size_t queryKmerBufferSize = calculateBufferSize(queryList.size(), matchPerKmer, withPos ? 2 : 1);
        queryKmerBuffer.reallocateMemory(queryKmerBufferSize);
        matchBuffer.reallocateMemory(queryKmerBufferSize * matchPerKmer);

        bool moreReads = true;
        while (moreReads) {
            queryList.clear();
            queryKmerBuffer.init();
            matchBuffer.startIndexOfReserve = 0;

            // 1) Extract query k-mers
            time_t start = time(nullptr);
            std::cout << "Query k-mer extraction : " << std::flush;
            uint64_t seqCnt = 0;
            moreReads = kmerExtractor->extractQueryKmers(
                    queryKmerBuffer,
                    queryList,
                    seqCnt,
                    savedSeq_1,
                    savedSeq_2,
                    kseq1,
                    kseq2);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // 2) Sort k-mers
            start = time(nullptr);
            std::cout << "Query k-mer sorting    : " << std::flush;
            SORT_PARALLEL(queryKmerBuffer.buffer, queryKmerBuffer.buffer + queryKmerBuffer.startIndexOfReserve, Kmer::compareQueryKmer);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // 3) Match k-mers
            bool searchComplete = searchSubDbs<MatchType>(&queryKmerBuffer, &matchBuffer);
            if (searchComplete) {

                // 4) Sort matches
                if constexpr (withPos) {
                    SORT_PARALLEL(matchBuffer.buffer,
                                  matchBuffer.buffer + matchBuffer.startIndexOfReserve,
                                  MatchWithPos::compare);
                } else {
                    kmerMatcher->sortMatches(&matchBuffer);
                }
                if (subDbs.size() > 1) {
                    size_t removed = dedupMatches(&matchBuffer);
                    std::cout << "Cross-sub-DB duplicates: " << removed << std::endl;
                }

                // 5) Collect species candidates (no classification)
                collectCandidates(matchBuffer.buffer, matchBuffer.startIndexOfReserve, queryList, par);

                // 6) Write the candidate DB
                start = time(nullptr);
                std::cout << "Writing candidates     : " << std::flush;
                reporter->writeSpeciesCandidates(queryList, processedReadCnt);
                processedReadCnt += seqCnt;
                std::cout << difftime(time(nullptr), start) << " s" << std::endl;
                std::cout << "Processed read count   : " << processedReadCnt << std::endl;
                printQueryProgress(kseq1, kseq2, queryTotalBytes);
            } else {
                matchPerKmer *= 2;
                moreReads = true;
                std::cout << "--match-per-kmer was increased to " << matchPerKmer << " and searching again..." << std::endl;
                // The batch is retried from processedReadCnt by re-opening the query
                // file, so any read saved when its k-mer buffer filled is stale. Drop
                // it, otherwise it is prepended out of order (and duplicated) on retry.
                savedSeq_1->name.clear();
                savedSeq_1->s.clear();
                savedSeq_2->name.clear();
                savedSeq_2->s.clear();
                break;
            }
            std::cout << "--------------------" << std::endl;
        }
        delete kseq1;
        if (par.seqMode == 2) {
            delete kseq2;
        }
        if (!moreReads) {
            complete = true;
        }
        std::cout << "--------------------" << std::endl;
    }
    delete savedSeq_1;
    delete savedSeq_2;
    std::cout << "Total k-mer match count: " << kmerMatcher->getTotalMatchCnt() << std::endl;
    reporter->closeSpeciesCandidateFile();
    std::cout << "Candidate DB written to: " << reporter->getSpeciesCandidateFileName() << std::endl;
    std::cout << "Species-candidate DB generation completed." << std::endl;
}

template <typename MatchType>
void Classifier::collectCandidates(const MatchType *matchList,
                                   size_t numOfMatches,
                                   std::vector<Query> &queryList,
                                   const LocalParameters &par) {
    time_t beforeAnalyze = time(nullptr);
    std::cout << "K-mer match analysis   : " << std::flush;
    size_t seqNum = queryList.size();
    std::vector<MatchBlock> matchBlocks;
    matchBlocks.reserve(std::min(seqNum, numOfMatches));
    size_t matchIdx = 0;
    uint32_t currentQuery;
    if (par.printLog == 1) {
#ifdef OPENMP
        omp_set_num_threads(1);
#endif
    }
    while (matchIdx < numOfMatches) {
        currentQuery = matchList[matchIdx].qKmer.qInfo.sequenceID;
        MatchBlock block;
        block.id = currentQuery;
        block.start = matchIdx;
        while (matchIdx < numOfMatches && currentQuery == matchList[matchIdx].qKmer.qInfo.sequenceID) {
            ++matchIdx;
        }
        block.end = matchIdx - 1;
        matchBlocks.push_back(block);
    }

    std::vector<uint8_t> priorityTaxonLookup = Taxonomer<MatchType>::makePriorityTaxonLookup(par, taxonomy);

    if (!matchBlocks.empty()) {
#pragma omp parallel default(none), shared(matchBlocks, matchList, queryList, par, priorityTaxonLookup)
        {
            Taxonomer<MatchType> taxonomer(par, taxonomy, metamerPattern, &priorityTaxonLookup);
            #pragma omp for schedule(guided, 8)
            for (size_t i = 0; i < matchBlocks.size(); ++i) {
                taxonomer.collectSpeciesCandidates(
                                matchBlocks[i].id - 1,
                                matchBlocks[i].start,
                                matchBlocks[i].end,
                                matchList,
                                queryList);
            }
        }
    }

    if (par.printLog) {
#ifdef OPENMP
        omp_set_num_threads(par.threads);
#endif
    }
    cout << double(time(nullptr) - beforeAnalyze) << " s" << endl;
}

void Classifier::classifyReadsWithPos() {
    Buffer<Kmer> queryKmerBuffer;
    Buffer<MatchWithPos> matchBuffer;
    vector<Query> queryList;
    queryList.reserve(512 * 1024);

    reporter->openReadClassificationFile();
    reporter->openSpeciesCandidateFile();

    const size_t queryTotalBytes = queryInputBytes(par); // progress denominator
    bool complete = false;
    SeqEntry * savedSeq_1 = new SeqEntry();
    SeqEntry * savedSeq_2 = new SeqEntry(); 
    uint64_t processedReadCnt = 0;
    std::unordered_map<TaxID, double> cladeScoreSums;

    std::cout << "--------------------" << std::endl;
    while (!complete) {
        MetabuliKSeqWrapper* kseq1 = createQueryKseqWrapper(par.filenames[0], par.filenames[0], par.interleaved, 0);
        MetabuliKSeqWrapper* kseq2 = par.seqMode == 2 ? createQueryKseqWrapper(par.filenames[0], par.filenames[1], par.interleaved, 1) : nullptr;

        // Move kseq to unprocessed reads
        for (size_t i = 0; i < processedReadCnt; i++) {
            kseq1->ReadEntry();
            if (par.seqMode == 2) { kseq2->ReadEntry(); }
        }

        size_t queryKmerBufferSize = calculateBufferSize(queryList.size(), matchPerKmer, 2);
        queryKmerBuffer.reallocateMemory(queryKmerBufferSize);
        matchBuffer.reallocateMemory(queryKmerBufferSize * matchPerKmer);

        bool moreReads = true;
        while (moreReads) {
            queryList.clear(); 
            queryKmerBuffer.init();
            matchBuffer.startIndexOfReserve = 0;

            // 1) Extract query k-mers
            time_t start = time(nullptr);
            std::cout << "Query k-mer extraction : " << std::flush;
            uint64_t seqCnt = 0;
            moreReads = kmerExtractor->extractQueryKmers(
                    queryKmerBuffer,
                    queryList,
                    seqCnt,
                    savedSeq_1,
                    savedSeq_2,
                    kseq1,
                    kseq2);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // 2) Sort k-mers
            start = time(nullptr);
            std::cout << "Query k-mer sorting    : " << std::flush;
            SORT_PARALLEL(queryKmerBuffer.buffer, queryKmerBuffer.buffer + queryKmerBuffer.startIndexOfReserve, Kmer::compareQueryKmer);
            std::cout << difftime(time(nullptr), start) << " s" << std::endl;

            // for (size_t i = 0; i < queryKmerBuffer.startIndexOfReserve; i++) {
            //     if (queryKmerBuffer.buffer[i].qInfo.sequenceID == 1003) {
            //         cout << "Sorted Kmer: ";
            //         metamerPattern->printDNA(queryKmerBuffer.buffer[i].value); cout << endl;
            //     }
            // }
            // 3) Match k-mers
            start = time(nullptr);
            bool searchComplete = searchSubDbs<MatchWithPos>(&queryKmerBuffer, &matchBuffer);
            if (searchComplete) {

                // 4) Sort matches
                time_t beforeSortMatches = time(nullptr);
                std::cout << "K-mer match sorting    : " << std::flush;
                SORT_PARALLEL(matchBuffer.buffer,
                              matchBuffer.buffer + matchBuffer.startIndexOfReserve,
                              MatchWithPos::compare);
                std::cout << double(time(nullptr) - beforeSortMatches) << " s" << std::endl;
                if (subDbs.size() > 1) {
                    size_t removed = dedupMatches(&matchBuffer);
                    std::cout << "Cross-sub-DB duplicates: " << removed << std::endl;
                }

                // 5) Assign taxonomy
                assignTaxonomy<MatchWithPos>(matchBuffer.buffer, matchBuffer.startIndexOfReserve, queryList, par);
                reporter->writeSpeciesCandidates(queryList, processedReadCnt);
                for (const Query &query : queryList) {
                    if (query.classification != 0) {
                        addScoreToClade(taxonomy, query.classification, query.idScore, cladeScoreSums);
                    }
                }

                // 6) Write classification results
                start = time(nullptr);
                std::cout << "Writing results        : " << std::flush;
                reporter->writeReadClassification(queryList);
                processedReadCnt += seqCnt;                    
                std::cout << difftime(time(nullptr), start) << " s" << std::endl;
                std::cout << "Processed read count   : " << processedReadCnt << std::endl;
                printQueryProgress(kseq1, kseq2, queryTotalBytes);
            } else {
                matchPerKmer *= 2;
                moreReads = true;
                std::cout << "--match-per-kmer was increased to " << matchPerKmer << " and searching again..." << std::endl;
                // The batch is retried from processedReadCnt by re-opening the query
                // file, so any read saved when its k-mer buffer filled is stale. Drop
                // it, otherwise it is prepended out of order (and duplicated) on retry.
                savedSeq_1->name.clear();
                savedSeq_1->s.clear();
                savedSeq_2->name.clear();
                savedSeq_2->s.clear();
                break;
            }
            std::cout << "--------------------" << std::endl;

        }
        delete kseq1;
        if (par.seqMode == 2) {
            delete kseq2;
        }
        if (!moreReads) {
            complete = true;
        }
        std::cout << "--------------------" << std::endl;
    }
    delete savedSeq_1;
    delete savedSeq_2;
    std::cout << "Total k-mer match count: " << kmerMatcher->getTotalMatchCnt() << std::endl;    
    reporter->closeReadClassificationFile();
    reporter->closeSpeciesCandidateFile();

    parseSp2GenomeSize();
    std::unordered_map<TaxID, std::vector<TaxID>> parentToChildren = taxonomy->getParentToChildren();
    unordered_map<TaxID, TaxonCounts> cladeCounts = taxonomy->getCladeCounts(taxCounts, parentToChildren);

    for (const auto& [spId, bins] : sp2coverage_global) {
        auto countIt = cladeCounts.find(spId);
        if (countIt == cladeCounts.end() || countIt->second.cladeCount == 0) {
            continue;
        }

        sp2covMetric[spId] = calCovMetrics(
            bins,
            countIt->second.cladeCount,
            sp2totalReadLength[spId],
            sp2genomeSize[spId]
        );
        setBreadthRatio(spId, sp2covMetric[spId]);
    }

    rollUpCoverageMetrics(parentToChildren, cladeCounts, sp2covMetric, 1);
    std::unordered_map<TaxID, double> avgScores;
    addAverageScoresToMap(cladeScoreSums, cladeCounts, avgScores);
    reporter->writeReportFile(processedReadCnt, cladeCounts, sp2covMetric, avgScores, ReportType::Default);

    if (par.minAvgScore > 0) {
        const string classificationFileName = reporter->getClassificationFileName();
        const string filteredClassificationFileName = classificationFileName + ".filtered";
        reporter->filterClassificationFile(
            classificationFileName,
            filteredClassificationFileName,
            avgScores,
            par.minAvgScore
        );

        unordered_map<TaxID, unsigned int> filteredTaxCounts;
        std::unordered_map<TaxID, double> filteredCladeScoreSums;
        collectClassificationStats(filteredClassificationFileName, filteredTaxCounts, filteredCladeScoreSums);
        unordered_map<TaxID, TaxonCounts> filteredCladeCounts =
            taxonomy->getCladeCounts(filteredTaxCounts, parentToChildren);
        std::unordered_map<TaxID, double> filteredAvgScores;
        addAverageScoresToMap(filteredCladeScoreSums, filteredCladeCounts, filteredAvgScores);

        unordered_map<TaxID, CovMetric> filteredSp2covMetric;
        for (const auto &coverageEntry : sp2coverage_global) {
            auto metricIt = sp2covMetric.find(coverageEntry.first);
            if (metricIt != sp2covMetric.end()) {
                filteredSp2covMetric.emplace(metricIt->first, metricIt->second);
            }
        }

        reporter->setReportFileName(filteredReportFileName(classificationFileName));
        reporter->writeReportFile(
            processedReadCnt,
            filteredCladeCounts,
            filteredSp2covMetric,
            filteredAvgScores,
            ReportType::Default,
            filteredKronaFileName(classificationFileName));
    }

    if (par.unclassified) {
        std::vector<std::string> queryFiles;
        queryFiles.push_back(par.filenames[0]);
        if (par.pairedFileInput()) {
            queryFiles.push_back(par.filenames[1]);
        }
        writeUnclassifiedReads(queryFiles, par.interleaved);
    }

    std::cout << "Taxonomic classification completed." << std::endl;

}

template <typename MatchType>
void Classifier::assignTaxonomy(const MatchType *matchList, 
                               size_t numOfMatches,
                               std::vector<Query> &queryList,
                               const LocalParameters &par) {
    time_t beforeAnalyze = time(nullptr);
    std::cout << "K-mer match analysis   : " << std::flush;
    // Divide matches into blocks for multi threading
    size_t seqNum = queryList.size();
    std::vector<MatchBlock> matchBlocks;
    matchBlocks.reserve(std::min(seqNum, numOfMatches));
    size_t matchIdx = 0;
    uint32_t currentQuery;
    if (par.printLog==1) {
#ifdef OPENMP
        omp_set_num_threads(1);
#endif
    }
    while (matchIdx < numOfMatches) {
        currentQuery = matchList[matchIdx].qKmer.qInfo.sequenceID;
        MatchBlock block;
        block.id = currentQuery;
        block.start = matchIdx;
        while (matchIdx < numOfMatches && currentQuery == matchList[matchIdx].qKmer.qInfo.sequenceID) {
            ++matchIdx;
        }
        block.end = matchIdx - 1;
        matchBlocks.push_back(block);
    }

    std::vector<uint8_t> priorityTaxonLookup = Taxonomer<MatchType>::makePriorityTaxonLookup(par, taxonomy);

    // Process each block
    if (!matchBlocks.empty()) {
#pragma omp parallel default(none), shared(matchBlocks, matchList, queryList, par, priorityTaxonLookup)
        {
            Taxonomer<MatchType> taxonomer(par, taxonomy, metamerPattern, &priorityTaxonLookup);
            #pragma omp for schedule(guided, 8)
            for (size_t i = 0; i < matchBlocks.size(); ++i) {
                taxonomer.chooseBestTaxon(
                                matchBlocks[i].id - 1,
                                matchBlocks[i].start,
                                matchBlocks[i].end,
                                matchList,
                                queryList);
            }

            if (par.storeKmerPos) {
                for (auto& [spId, localArray] : taxonomer.sp2coverage) {
                    #pragma omp critical(sp2coverage_merge)
                    {
                        sp2totalReadLength[spId] += taxonomer.sp2totalReadLength[spId];

                        // Ensure the global map has this species
                        if (sp2coverage_global.find(spId) == sp2coverage_global.end()) {
                            sp2coverage_global[spId].resize(65536, 0);
                        }

                        uint8_t* globalBins = sp2coverage_global[spId].data();
                        uint8_t* threadBins = localArray.data();
                        saturatingAddBins(globalBins, threadBins, 65536);
                    }
                }
                for (auto& [spId, windows] : taxonomer.sp2breadthWindows) {
                    #pragma omp critical(sp2coverage_merge)
                    {
                        sp2breadthWindows_global[spId] |= windows;
                        sp2lociReads_global[spId] += taxonomer.sp2lociReads[spId];
                    }
                }
            }

        }
    }

    if (par.printLog) {
#ifdef OPENMP
        omp_set_num_threads(par.threads);
#endif
    }

    for (size_t i = 0; i < seqNum; i++) {
        ++taxCounts[queryList[i].classification];
    }
    cout << double(time(nullptr) - beforeAnalyze) << " s" << endl;

}

// --exp-tiebreak: score every candidate species over the reads it wins or ties
// for the top -- exactly the tie structure chooseBestTaxonFromCandidates later
// resolves (same --min-score/--max-evalue candidate filter, --score-mode, and
// scaled tie margin) -- then gate the set with the filter-candidates
// thresholds (--min-avg-score, --min-count, --min-unique-ratio with the
// --uniq-gate-min-reads exemption, --min-breadth-ratio with the log10P guard).
// Survivors are ORed into the priority lookup as "true" species, so a read tie
// mixing true and other species resolves among the true members only. Unlike
// filter-candidates nothing is removed: a read whose tie set is entirely
// non-true keeps its normal (LCA) classification. Single pass: since no species
// is removed, read-level tie sets never reshuffle, so no fixpoint iteration is
// needed (the gates see the same crediting classification will use).
void Classifier::buildTrueSpeciesTieLookup(
    CandidateDBReader &candidateReader,
    size_t entryCount,
    std::vector<uint8_t> &priorityTaxonLookup)
{
    const float minAvgScore = par.minAvgScore;
    const uint64_t minCount = par.minCount < 0 ? 0 : static_cast<uint64_t>(par.minCount);
    const float minUniqueRatio = par.minUniqueRatio;
    const uint64_t uniqGateMinReads = par.uniqGateMinReads < 0 ? 0 : static_cast<uint64_t>(par.uniqGateMinReads);
    const float minBreadthRatio = par.minBreadthRatio;
    constexpr double BREADTH_LOG10P_GUARD = -4.0; // same significance guard as filter-candidates
    const bool useEvalueFilter = par.maxEValue > 0;
    const float logMaxEValue = useEvalueFilter ? std::log(par.maxEValue) : 0.0f;

    std::cout << "Tie-break experiment   : gating candidate species into a 'true' set" << std::endl;
    std::cout << "Min. average score     : " << minAvgScore
              << (minAvgScore <= 0.0f ? " (score gate disabled)" : "") << std::endl;
    std::cout << "Min. top-hit reads     : " << minCount
              << (minCount == 0 ? " (count gate disabled)" : "") << std::endl;
    std::cout << "Min. unique-top ratio  : " << minUniqueRatio
              << (minUniqueRatio <= 0.0f ? " (uniqueness gate disabled)" : "") << std::endl;
    if (minUniqueRatio > 0.0f) {
        std::cout << "Min. reads for uniq gate: " << uniqGateMinReads
                  << " (species with fewer top hits are exempt)" << std::endl;
    }
    std::cout << "Min. breadth ratio     : " << minBreadthRatio
              << (minBreadthRatio <= 0.0f ? " (breadth gate disabled)" : " (with log10P < -4)") << std::endl;

    struct TrueGateStats {
        double scoreSum = 0.0;     // idScore sum over credited reads
        uint64_t count = 0;        // reads won or tied for the top
        uint64_t uniqueCount = 0;  // reads won as the sole top (no tie)
        uint32_t lociReads = 0;    // credited reads with a locus (n)
        std::bitset<256> windows;  // distinct genome windows they occupy (k)
    };
    std::unordered_map<TaxID, TrueGateStats> stats;

    CandidateDBEntry entry;
    for (size_t i = 0; i < entryCount; ++i) {
        if (!candidateReader.getByIndex(i, entry, 0)) {
            continue;
        }
        // Best accepted candidate, mirroring chooseBestTaxonFromCandidates.
        MatchScore bestSpScore;
        size_t meaningfulSpecies = 0;
        bool haveBest = false;
        for (const SpeciesCandidate &candidate : entry.candidates) {
            if (candidate.idScore < par.minScore
                || (useEvalueFilter && candidate.logE > logMaxEValue)) {
                continue;
            }
            if (candidate.idScore > 0.0f) {
                meaningfulSpecies++;
            }
            MatchScore score(candidate.idScore, candidate.subScore);
            score.logE = candidate.logE;
            if (score.isLargerThan(bestSpScore, par.scoreMode)) {
                bestSpScore = score;
                haveBest = true;
            }
        }
        if (meaningfulSpecies == 0 || !haveBest) {
            continue; // classification would return unclassified
        }

        // Credit the top hit plus any near-tie above the scaled margin.
        const MatchScore tieThreshold = bestSpScore * tieMarginFactor(bestSpScore.idScore, par.tieRatio);
        TaxID topSp = 0;
        size_t withinMargin = 0;
        for (const SpeciesCandidate &candidate : entry.candidates) {
            if (candidate.idScore < par.minScore
                || (useEvalueFilter && candidate.logE > logMaxEValue)) {
                continue;
            }
            MatchScore score(candidate.idScore, candidate.subScore);
            score.logE = candidate.logE;
            if (!score.isLargerThan(tieThreshold, par.scoreMode)) {
                continue;
            }
            TrueGateStats &st = stats[candidate.speciesId];
            st.scoreSum += candidate.idScore;
            st.count += 1;
            const uint16_t locus = coverageLocus(candidate.kmerPositions);
            if (locus != 0) {
                st.lociReads += 1;
                st.windows.set(locus >> 8);
            }
            topSp = candidate.speciesId;
            ++withinMargin;
        }
        if (withinMargin == 1) {
            stats[topSp].uniqueCount += 1;
        }
    }

    std::unordered_map<TaxID, uint64_t> sp2gs;
    if (minBreadthRatio > 0.0f) {
        sp2gs = loadSpeciesGenomeSizes(dbDir);
    }

    if (priorityTaxonLookup.empty()) {
        priorityTaxonLookup.assign(static_cast<size_t>(taxonomy->getMaxTaxID()) + 1, 0);
    }
    size_t kept = 0, rejectedByScore = 0, rejectedByCount = 0;
    size_t rejectedByUniqueness = 0, rejectedByBreadth = 0;
    for (const auto &speciesStats : stats) {
        const TaxID sp = speciesStats.first;
        const TrueGateStats &st = speciesStats.second;
        const double avg = st.scoreSum / static_cast<double>(st.count);
        if (minAvgScore > 0.0f && avg < static_cast<double>(minAvgScore)) {
            ++rejectedByScore;
            continue;
        }
        if (minCount > 0 && st.count < minCount) {
            ++rejectedByCount;
            continue;
        }
        if (minUniqueRatio > 0.0f && st.count >= uniqGateMinReads) {
            const double uniqueFraction = static_cast<double>(st.uniqueCount) / static_cast<double>(st.count);
            if (uniqueFraction < static_cast<double>(minUniqueRatio)) {
                ++rejectedByUniqueness;
                continue;
            }
        }
        if (minBreadthRatio > 0.0f && st.lociReads > 0) {
            const auto gsIt = sp2gs.find(sp);
            if (gsIt != sp2gs.end() && gsIt->second > 0) {
                const int windowCnt = genomeWindowCount(gsIt->second);
                if (windowCnt >= 2) {
                    const double W = static_cast<double>(windowCnt);
                    const double E = W * (1.0 - std::pow(1.0 - 1.0 / W, static_cast<double>(st.lociReads)));
                    const int k = static_cast<int>(st.windows.count());
                    const double ratio = E > 0.0 ? static_cast<double>(k) / E : 1.0;
                    if (ratio < static_cast<double>(minBreadthRatio)
                        && breadthLog10P(windowCnt, k, st.lociReads) < BREADTH_LOG10P_GUARD) {
                        ++rejectedByBreadth;
                        continue;
                    }
                }
            }
        }
        if (sp >= 0 && static_cast<size_t>(sp) < priorityTaxonLookup.size()) {
            priorityTaxonLookup[sp] = 1;
            ++kept;
        }
    }
    std::cout << "'True' species         : " << kept << " of " << stats.size()
              << " candidate species (rejected: score " << rejectedByScore
              << ", count " << rejectedByCount
              << ", uniqueness " << rejectedByUniqueness
              << ", breadth " << rejectedByBreadth << ")" << std::endl;
}

template <typename MatchType>
bool Classifier::assignTaxonomyFromCandidateDB(
    const std::string &candidateDb,
    std::vector<Query> &queryList,
    LocalParameters &par)
{
    CandidateDBReader candidateReader(candidateDb, par.threads);
    if (!candidateReader.open(DBReader<unsigned int>::SORT_BY_ID)) {
        std::cout << "Error: failed to open candidate DB " << candidateDb << std::endl;
        return false;
    }

    const size_t entryCount = candidateReader.size();

    // The candidate DB records the --seq-mode it was created with (format v3+).
    // The mode decides Taxonomer's subspecies-threshold denominator (1000 for
    // long reads, 100 otherwise), so adopt it before constructing the Taxonomers
    // unless the user passed --seq-mode explicitly. Pre-v3 records carry no mode
    // (0) and keep the current default.
    if (entryCount > 0 && !par.SEQ_MODE.wasSet) {
        CandidateDBEntry firstEntry;
        if (candidateReader.getByIndex(0, firstEntry, 0)
            && firstEntry.seqMode >= 1 && firstEntry.seqMode <= 3) {
            if (par.seqMode != static_cast<int>(firstEntry.seqMode)) {
                std::cout << "Using --seq-mode " << firstEntry.seqMode
                          << " recorded in the candidate DB." << std::endl;
            }
            par.seqMode = static_cast<int>(firstEntry.seqMode);
        }
    }

    std::vector<uint8_t> priorityTaxonLookup = Taxonomer<MatchType>::makePriorityTaxonLookup(par, taxonomy);
    if (par.expTieBreak && entryCount > 0) {
        buildTrueSpeciesTieLookup(candidateReader, entryCount, priorityTaxonLookup);
    }

    time_t beforeAnalyze = time(nullptr);
    std::cout << "Candidate DB analysis : " << std::flush;
    queryList.clear();
    queryList.resize(entryCount);

    TaxonomyWrapper *localTaxonomy = taxonomy;
    const MetamerPattern *localMetamerPattern = metamerPattern;
#ifdef OPENMP
    const int localThreadCount = par.threads <= 0 ? 1 : par.threads;
#endif

    if (entryCount > 0) {
#ifdef OPENMP
#pragma omp parallel num_threads(localThreadCount) default(none), shared(candidateReader, queryList, par, priorityTaxonLookup, entryCount, localTaxonomy, localMetamerPattern)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            Taxonomer<MatchType> taxonomer(par, localTaxonomy, localMetamerPattern, &priorityTaxonLookup);
            CandidateDBEntry candidateEntry;

#ifdef OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
            for (size_t i = 0; i < entryCount; ++i) {
                Query query;
                if (candidateReader.getByIndex(i, candidateEntry, threadIdx)) {
                    taxonomer.chooseBestTaxonFromCandidates(candidateEntry, query);
                } else {
                    query.classification = 0;
                    query.idScore = 0.0f;
                    query.subScore = 0.0f;
                    query.eValue = 1.0f;
                    query.topSpeciesId = 0;
                }
                queryList[i] = std::move(query);
            }

            // Merge this thread's per-species coverage into the global map
            // (parity with assignTaxonomy's MatchWithPos path).
            if (par.storeKmerPos) {
                for (auto& [spId, localArray] : taxonomer.sp2coverage) {
                    #pragma omp critical(sp2coverage_merge)
                    {
                        sp2totalReadLength[spId] += taxonomer.sp2totalReadLength[spId];
                        if (sp2coverage_global.find(spId) == sp2coverage_global.end()) {
                            sp2coverage_global[spId].resize(65536, 0);
                        }
                        saturatingAddBins(sp2coverage_global[spId].data(), localArray.data(), 65536);
                    }
                }
                for (auto& [spId, windows] : taxonomer.sp2breadthWindows) {
                    #pragma omp critical(sp2coverage_merge)
                    {
                        sp2breadthWindows_global[spId] |= windows;
                        sp2lociReads_global[spId] += taxonomer.sp2lociReads[spId];
                    }
                }
            }
        }
    }

    candidateReader.close();

    for (size_t i = 0; i < entryCount; ++i) {
        ++taxCounts[queryList[i].classification];
    }

    cout << double(time(nullptr) - beforeAnalyze) << " s" << endl;
    return true;
}

bool Classifier::classifyCandidates(const std::string &candidateDb)
{
    std::vector<Query> queryList;
    taxCounts.clear();

    if (!assignTaxonomyFromCandidateDB<Match>(candidateDb, queryList, par)) {
        return false;
    }

    const size_t processedReadCnt = queryList.size();
    std::unordered_map<TaxID, double> cladeScoreSums;
    for (const Query &query : queryList) {
        if (query.classification != 0) {
            addScoreToClade(taxonomy, query.classification, query.idScore, cladeScoreSums);
        }
    }

    reporter->openReadClassificationFile();
    reporter->writeReadClassification(queryList);
    reporter->closeReadClassificationFile();

    std::unordered_map<TaxID, std::vector<TaxID>> parentToChildren = taxonomy->getParentToChildren();
    unordered_map<TaxID, TaxonCounts> cladeCounts = taxonomy->getCladeCounts(taxCounts, parentToChildren);
    std::unordered_map<TaxID, double> avgScores;
    addAverageScoresToMap(cladeScoreSums, cladeCounts, avgScores);

    // When the candidate DB carries k-mer positions, emit genome coverage
    // metrics in the report (parity with the position-aware classify path).
    const bool withCoverage = par.storeKmerPos && !sp2coverage_global.empty();
    if (withCoverage) {
        parseSp2GenomeSize();
        for (const auto& [spId, bins] : sp2coverage_global) {
            auto countIt = cladeCounts.find(spId);
            if (countIt == cladeCounts.end() || countIt->second.cladeCount == 0) {
                continue;
            }
            sp2covMetric[spId] = calCovMetrics(
                bins,
                countIt->second.cladeCount,
                sp2totalReadLength[spId],
                sp2genomeSize[spId]);
            setBreadthRatio(spId, sp2covMetric[spId]);
        }
        rollUpCoverageMetrics(parentToChildren, cladeCounts, sp2covMetric, 1);
        reporter->writeReportFile(processedReadCnt, cladeCounts, sp2covMetric, avgScores, ReportType::Default);
    } else {
        reporter->writeReportFile(processedReadCnt, cladeCounts, avgScores, ReportType::Default);
    }

    // With --exp-tiebreak, --min-avg-score is a true-species gate threshold
    // (buildTrueSpeciesTieLookup), not a report filter: skip the .filtered output.
    if (par.minAvgScore > 0 && !par.expTieBreak) {
        const string classificationFileName = reporter->getClassificationFileName();
        const string filteredClassificationFileName = classificationFileName + ".filtered";
        reporter->filterClassificationFile(
            classificationFileName,
            filteredClassificationFileName,
            avgScores,
            par.minAvgScore
        );

        unordered_map<TaxID, unsigned int> filteredTaxCounts;
        std::unordered_map<TaxID, double> filteredCladeScoreSums;
        collectClassificationStats(filteredClassificationFileName, filteredTaxCounts, filteredCladeScoreSums);
        unordered_map<TaxID, TaxonCounts> filteredCladeCounts =
            taxonomy->getCladeCounts(filteredTaxCounts, parentToChildren);
        std::unordered_map<TaxID, double> filteredAvgScores;
        addAverageScoresToMap(filteredCladeScoreSums, filteredCladeCounts, filteredAvgScores);

        reporter->setReportFileName(filteredReportFileName(classificationFileName));
        if (withCoverage) {
            unordered_map<TaxID, CovMetric> filteredSp2covMetric;
            for (const auto &coverageEntry : sp2coverage_global) {
                auto metricIt = sp2covMetric.find(coverageEntry.first);
                if (metricIt != sp2covMetric.end()) {
                    filteredSp2covMetric.emplace(metricIt->first, metricIt->second);
                }
            }
            reporter->writeReportFile(
                processedReadCnt,
                filteredCladeCounts,
                filteredSp2covMetric,
                filteredAvgScores,
                ReportType::Default,
                filteredKronaFileName(classificationFileName));
        } else {
            reporter->writeReportFile(
                processedReadCnt,
                filteredCladeCounts,
                filteredAvgScores,
                ReportType::Default,
                filteredKronaFileName(classificationFileName));
        }
    }

    if (par.unclassified) {
        // The candidate DB carries no sequences, so the original reads must be
        // supplied via --query-file (comma-separated for paired-end).
        std::vector<std::string> queryFiles = Util::split(par.queryFile, ",");
        writeUnclassifiedReads(queryFiles, false);
    }

    std::cout << "Taxonomic classification completed." << std::endl;
    return true;
}

void Classifier::em(size_t totalQueryCnt) {
    loadMappings(reporter->getMappingFileName());
    int maxTaxId = taxonomy->getMaxTaxID();
    vector<uint32_t> sp2uniqKmerCnt(maxTaxId + 1, 0);
    countUniqueKmerPerSpecies(sp2uniqKmerCnt);
    vector<double> sp2lengthFactor(maxTaxId + 1, 0.0);
    for (size_t i = 0; i < sp2uniqKmerCnt.size(); i++) {
        if (sp2uniqKmerCnt[i] > 0) {
            sp2lengthFactor[i] = 1.0 / log(sp2uniqKmerCnt[i]);
        } else {
            sp2lengthFactor[i] = 0.0;
        }
    }
    
    time_t st = time(nullptr);
    cout << "EM algorithm for taxonomic assignment: " << std::endl;
    size_t idx = 0;
    std::vector<std::pair<size_t, size_t>> queryRanges;
    while (idx < mappingResListSize) {
        TaxID currentQuery = mappingResList[idx].queryId;
        size_t startIdx = idx;
        while (idx < mappingResListSize && mappingResList[idx].queryId == currentQuery) {
            idx++;
        }
        queryRanges.emplace_back(startIdx, idx);
    }

    cout << "Species count: " << topSpeciesSet.size() << std::endl;
    std::unordered_map<TaxID, double> Fnew;
    std::vector<TaxID> spList;
    for (const auto & sp : topSpeciesSet) {
        taxProbs[sp] = 1.0 / topSpeciesSet.size();
        Fnew[sp] = 0.0;
        spList.push_back(sp);
    }

    std::atomic<int> converged{0};
    size_t queryCount = 0;
    #pragma omp parallel default(none) shared(queryRanges, queryCount, converged, mappingResList, taxProbs, Fnew, sp2lengthFactor, spList, std::cout)
    {
    std::unordered_map<TaxID, double> localFnew;
    size_t localQueryCount = 0;

    for (size_t iter = 0; iter < 1000; ++iter) {
        if (converged.load(std::memory_order_acquire))
            continue;

        // Init local variables
        for (auto & sp : localFnew) { sp.second = 0.0; }
        localQueryCount = 0;

        // Init shared variables
        #pragma omp single
        {
            for (auto & sp : Fnew) { sp.second = 0.0; }
            queryCount = 0;
            cout << "Iteration " << iter + 1 << ": " << std::endl;
        }

        // Calculate new probabilities for each species
        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < queryRanges.size(); ++i) {
            double denom = 0.0;
            for (size_t j = queryRanges[i].first; j < queryRanges[i].second; ++j) {
                denom += mappingResList[j].score * taxProbs[mappingResList[j].speciesId] * sp2lengthFactor[mappingResList[j].speciesId];
            }
            if (denom == 0.0) { continue; }
            localQueryCount++;
            for (size_t j = queryRanges[i].first; j < queryRanges[i].second; ++j) {
                localFnew[mappingResList[j].speciesId] += (mappingResList[j].score * taxProbs[mappingResList[j].speciesId] * sp2lengthFactor[mappingResList[j].speciesId]) / denom;
            }
        }
    
        // Accumulate results from all threads
        #pragma omp critical
        {
            for (const auto & sp : localFnew) {
                Fnew[sp.first] += sp.second; 
            }
            queryCount += localQueryCount;
        }
        #pragma omp barrier

        // Update probabilities and check convergence
        #pragma omp single
        {
            for (size_t i = 0; i < spList.size(); i++) {
                Fnew[spList[i]] /= queryCount;
            }
            double delta = 0.0;
            for (size_t i = 0; i < spList.size(); i++) {
                delta += fabs(Fnew[spList[i]] - taxProbs[spList[i]]);
                if (iter > 10 && Fnew[spList[i]] < 1e-5) {
                    Fnew[spList[i]] = 0.0;
                }
            }
            cout << "Delta: " << delta << endl;
            taxProbs.swap(Fnew);    
            if (delta < 1e-6) {
                converged.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }
    } // end of parallel region

    size_t explainedQueryCount = 0;
    for (size_t i = 0; i < spList.size(); i++) {
        emTaxCounts[spList[i]] = taxProbs[spList[i]] * queryCount;
        explainedQueryCount += emTaxCounts[spList[i]];
    }
    emTaxCounts[0] = totalQueryCnt - explainedQueryCount; // Unclassified queries
    cout << double(time(nullptr) - st) << " s" << endl;
    reclassify(queryRanges, mappingResList, sp2lengthFactor, totalQueryCnt);
}


void Classifier::reclassify(
    const std::vector<std::pair<size_t, size_t>> & queryRanges,
    const MappingRes * mappingResList,
    const vector<double> & sp2lengthFactor,
    size_t totalQueryCnt) 
{
    #pragma omp parallel default(none) shared(queryRanges, mappingResList, sp2lengthFactor, std::cout)
    {
        std::vector<std::pair<TaxID, double>> sp2prob;
        std::vector<TaxID> candidateSpecies;
        std::unordered_map<TaxID, unsigned int> localTaxCounts;

        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < queryRanges.size(); ++i) {
            double denom = 0.0;
            candidateSpecies.clear();
            sp2prob.clear();

            TaxID currentQuery = mappingResList[queryRanges[i].first].queryId;
            for (size_t j = queryRanges[i].first; j < queryRanges[i].second; ++j) {
                double score = taxProbs[mappingResList[j].speciesId] * mappingResList[j].score * sp2lengthFactor[mappingResList[j].speciesId];
                denom += score;
                sp2prob.emplace_back(mappingResList[j].speciesId, score);
            }
            if (denom == 0.0) {
                emResults[currentQuery].taxId = 0;
                emResults[currentQuery].score = 0.0;
                continue;
            }

            for (auto & sp : sp2prob) {
                sp.second /= denom; // Normalize scores
            }

            std::sort(sp2prob.begin(), sp2prob.end(),
                      [](const std::pair<TaxID, double> &a, const std::pair<TaxID, double> &b) {
                          return a.second > b.second;
                      });

            double sum = 0.0;
            for (size_t j = 0; j < sp2prob.size() && sum < 0.5; ++j) {
                sum += sp2prob[j].second;
                candidateSpecies.push_back(sp2prob[j].first);
            }
            emResults[currentQuery].taxId = taxonomy->LCA(candidateSpecies)->taxId;
            emResults[currentQuery].score = sum;
            localTaxCounts[emResults[currentQuery].taxId] += 1;
        }
        #pragma omp critical
        {
            for (const auto & taxCount : localTaxCounts) {
                reclassifyTaxCounts[taxCount.first] += taxCount.second;
            }
        }
    }
    size_t explainedQueryCnt = 0;
    for (const auto & taxCount : reclassifyTaxCounts) {
        if (taxCount.first != 0) { // Skip unclassified
            explainedQueryCnt += taxCount.second;
        }
    }
//    std::cout << double(time(nullptr) - st) << " s" << endl;
}

void Classifier::countUniqueKmerPerSpecies(
    vector<uint32_t> & sp2uniqKmerCnt) 
{
    string sp2uniqKmerCntFileName = dbDir + "/sp2uniqKmerCnt";
    if (FileUtil::fileExists(sp2uniqKmerCntFileName.c_str())) {
        cout << "Loading unique k-mer count per species from file: " << sp2uniqKmerCntFileName << endl;
        ifstream sp2uniqKmerCntFile(sp2uniqKmerCntFileName);
        if (!sp2uniqKmerCntFile.is_open()) {
            cerr << "Error: Could not open file " << sp2uniqKmerCntFileName << endl;
            return;
        }
        TaxID taxId;
        uint32_t count;
        while (sp2uniqKmerCntFile >> taxId >> count) {
            if (taxId < sp2uniqKmerCnt.size()) {
                sp2uniqKmerCnt[taxId] = count;
            } else {
                cerr << "Warning: TaxID " << taxId << " exceeds the size of sp2uniqKmerCnt vector." << endl;
            }
        }
        sp2uniqKmerCntFile.close();
        return;
    } else {
        string infoFileName = dbDir + "/info";
        ReadBuffer<TaxID> readBuffer(infoFileName, 1000000);
        TaxID taxId;
        time_t st = time(nullptr);
        unordered_map<TaxID, TaxID> & taxid2speciesId = kmerMatcher->getTaxId2SpeciesId();
        cout << "Count unique k-mers per species: " << std::flush;
        while((taxId = readBuffer.getNext()) != 0) {
            TaxID speciesTaxId = taxid2speciesId[taxId];
            if (speciesTaxId) {
                ++sp2uniqKmerCnt[speciesTaxId];
            }
        }
        cout << double(time(nullptr) - st) << " s" << endl;
    
        // Save the unique k-mer count per species to a file
        ofstream sp2uniqKmerCntFile(sp2uniqKmerCntFileName);
        if (!sp2uniqKmerCntFile.is_open()) {
            cerr << "Error: Could not open file " << sp2uniqKmerCntFileName << " for writing." << endl;
            return;
        }
        for (size_t i = 0; i < sp2uniqKmerCnt.size(); ++i) {
            if (sp2uniqKmerCnt[i] > 0) {
                sp2uniqKmerCntFile << i << " " << sp2uniqKmerCnt[i] << "\n";
            }
        }
        sp2uniqKmerCntFile.close();
    }
}

void Classifier::loadMappings(const string & mappingResFileName) {
    size_t fileSize = FileUtil::getFileSize(mappingResFileName);
    mappingResListSize = fileSize / sizeof(MappingRes);
    mappingResList = new MappingRes[mappingResListSize];
    FILE * mappingResFile = fopen(mappingResFileName.c_str(), "rb");
    if (mappingResFile == nullptr) {
        cerr << "Error: Could not open mapping results file " << mappingResFileName << endl;
        return;
    }
    size_t readCount = fread(mappingResList, sizeof(MappingRes), mappingResListSize, mappingResFile);
    if (readCount != mappingResListSize) {
        cerr << "Error: Could not read all mapping results from file " << mappingResFileName << endl;
        fclose(mappingResFile);
        return;
    }
    fclose(mappingResFile);
}

void Classifier::loadOriginalResults(
    const string & classificationFileName,
    size_t seqNum) 
{
    ifstream classificationFile(classificationFileName);
    if (!classificationFile.is_open()) {
        cerr << "Error: Could not open classification results file " << classificationFileName << endl;
        return;
    }
    emResults.reserve(seqNum);
    string line;
    while (getline(classificationFile, line)) {
        if (line.empty() || line[0] == '#') {
            continue; // Skip empty lines and comments
        }
        vector<string> columns = TaxonomyWrapper::splitByDelimiter(line, "\t", 4);
        if (columns.size() < 4) {
            cerr << "Error: Invalid line format in classification results file: " << line << endl;
            continue;
        }
        string queryName = columns[1];
        int length = atoi(columns[3].c_str());
        emResults.emplace_back(queryName, length);
    }
}

void Classifier::rollUpScore(
    std::unordered_map<TaxID, double> &sp2score_global,
    const std::unordered_map<TaxID, std::vector<TaxID>>& parentToChildren,
    TaxID currentTaxID)
{
    auto childrenIt = parentToChildren.find(currentTaxID);
    if (childrenIt == parentToChildren.end() || childrenIt->second.empty()) {
        return;
    }

    double childrenSum = 0.0;
    for (TaxID childID : childrenIt->second) {
        rollUpScore(sp2score_global, parentToChildren, childID);

        auto scoreIt = sp2score_global.find(childID);
        if (scoreIt != sp2score_global.end()) {
            childrenSum += scoreIt->second;
        }
    }

    sp2score_global[currentTaxID] += childrenSum;
}

CovMetric Classifier::calCovMetrics(
    const std::vector<uint8_t>& bins,
    int readCnt,
    uint64_t totalReadLength,
    uint64_t genomeSize)
{
    return computeCoverageMetric(
        bins,
        static_cast<uint64_t>(readCnt < 0 ? 0 : readCnt),
        totalReadLength,
        genomeSize);
}


void Classifier::rollUpCoverageMetrics(
    const std::unordered_map<TaxID, std::vector<TaxID>>& parentToChildren,
    const std::unordered_map<TaxID, TaxonCounts>& cladeCounts,
    std::unordered_map<TaxID, CovMetric>& allMetrics, // Starts with species, gets filled with all ranks
    TaxID currentTaxID) 
{
// NEW BASE CASE: If this node already has a metric calculated (i.e., it's a Species),
    // it is the base of our roll-up. Stop recursing down to subspecies and return immediately.
    if (allMetrics.find(currentTaxID) != allMetrics.end()) {
        return;
    }

    // Secondary Base Case: True leaf node (no children at all) but no pre-calculated metric
    auto childrenIt = parentToChildren.find(currentTaxID);
    if (childrenIt == parentToChildren.end() || childrenIt->second.empty()) {
        return; 
    }

    double weightedEvenness = 0.0;
    double weightedCoverage = 0.0;
    double weightedAdjEvenness = 0.0;
    double weightedUnifiedScore = 0.0;
    double weightedMacroCoverage = 0.0;
    uint64_t totalChildReads = 0;
    double weightedBreadthRatio = 0.0;  // children with an evaluable breadth only
    uint64_t breadthChildReads = 0;

    // 1. Recursively process all children FIRST (Post-order traversal)
    for (TaxID childID : childrenIt->second) {
        rollUpCoverageMetrics(parentToChildren, cladeCounts, allMetrics, childID);

        // 2. Gather data for the weighted average
        auto countIt = cladeCounts.find(childID);
        auto metricIt = allMetrics.find(childID);

        if (countIt != cladeCounts.end() && metricIt != allMetrics.end()) {
            uint64_t reads = countIt->second.cladeCount;

            // Only include children that actually have metrics and reads
            if (reads > 0) {
                weightedEvenness += metricIt->second.evenness * reads;
                weightedCoverage += metricIt->second.coverage * reads;
                weightedAdjEvenness += metricIt->second.adjustedEvenness * reads;
                weightedUnifiedScore += metricIt->second.unifiedScore * reads;
                weightedMacroCoverage += metricIt->second.macroCoverage * reads; // Assuming macro coverage is the same as coverage for weighting

                totalChildReads += reads;

                if (metricIt->second.breadthRatio >= 0.0) {
                    weightedBreadthRatio += metricIt->second.breadthRatio * reads;
                    breadthChildReads += reads;
                }
            }
        }
    }

    // 3. Calculate the final weighted metrics for THIS parent node
    if (totalChildReads > 0) {
        CovMetric parentMetric;
        parentMetric.evenness = weightedEvenness / static_cast<double>(totalChildReads);
        parentMetric.coverage = weightedCoverage / static_cast<double>(totalChildReads);
        parentMetric.adjustedEvenness = weightedAdjEvenness / static_cast<double>(totalChildReads);
        parentMetric.unifiedScore = weightedUnifiedScore / static_cast<double>(totalChildReads);
        parentMetric.macroCoverage = weightedMacroCoverage / static_cast<double>(totalChildReads);
        if (breadthChildReads > 0) {
            parentMetric.breadthRatio = weightedBreadthRatio / static_cast<double>(breadthChildReads);
        }

        // Save it to the map
        allMetrics[currentTaxID] = parentMetric;
    }
}

template bool Classifier::assignTaxonomyFromCandidateDB<Match>(
    const std::string &candidateDb,
    std::vector<Query> &queryList,
    LocalParameters &par);

template bool Classifier::assignTaxonomyFromCandidateDB<MatchWithPos>(
    const std::string &candidateDb,
    std::vector<Query> &queryList,
    LocalParameters &par);
