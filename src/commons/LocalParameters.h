#ifndef ADCLASSIFIER2_LOCALPARAMETERS_H
#define ADCLASSIFIER2_LOCALPARAMETERS_H

#include "Parameters.h"

const int CITATION_SPACEPHARER = CITATION_END;

class LocalParameters : public Parameters {
public:
    static const int DBTYPE_METABULI = 100;

    // static void initInstance() {
    //     new LocalParameters;
    // }

    LocalParameters();
    static int defaultRamUsage();

    // True when the query is provided as two separate paired-end files.
    // Interleaved input is still paired processing but comes from a single
    // file, so it uses the single-file positional layout.
    bool pairedFileInput() const { return seqMode == 2 && interleaved == 0; }
    static LocalParameters& getLocalInstance() {
        if (instance == NULL) {
            initParameterSingleton();
        }
        return static_cast<LocalParameters&>(LocalParameters::getInstance());
    }

    std::vector<MMseqsParameter*> classify;
    std::vector<MMseqsParameter*> classifyCandidates;
    std::vector<MMseqsParameter*> createCandidates;
    std::vector<MMseqsParameter*> filterCandidates;
    std::vector<MMseqsParameter*> em2;
    std::vector<MMseqsParameter*> viewCandidates;
    std::vector<MMseqsParameter*> inspectCandidates;
    std::vector<MMseqsParameter*> extractUniqueCandidates;
    std::vector<MMseqsParameter*> groupGeneration;
    std::vector<MMseqsParameter*> extract;
    std::vector<MMseqsParameter*> exclusiontest_hiv;
    std::vector<MMseqsParameter*> seqHeader2TaxId;
    std::vector<MMseqsParameter*> grade;
    std::vector<MMseqsParameter*> addToLibrary;
    std::vector<MMseqsParameter*> build;
    std::vector<MMseqsParameter*> updateDB;
    std::vector<MMseqsParameter*> addSubDb;
    std::vector<MMseqsParameter*> applyThreshold;
    std::vector<MMseqsParameter*> binning2report;
    std::vector<MMseqsParameter*> filterByGenus;
    std::vector<MMseqsParameter*> databaseReport;
    std::vector<MMseqsParameter*> mapping2taxon;
    std::vector<MMseqsParameter*> printInfo;
    std::vector<MMseqsParameter*> query2reference;
    std::vector<MMseqsParameter*> expand_diffidx;
    std::vector<MMseqsParameter*> reformatDb;
    std::vector<MMseqsParameter*> taxdump;
    std::vector<MMseqsParameter*> accession2taxid;
    std::vector<MMseqsParameter*> editNames;
    std::vector<MMseqsParameter*> createnewtaxalist;
    std::vector<MMseqsParameter*> classifiedRefiner;
    std::vector<MMseqsParameter*> validateDatabase;
    std::vector<MMseqsParameter*> compactInfoIndex;
    std::vector<MMseqsParameter*> makeBenchmarkSet;
    std::vector<MMseqsParameter*> buildUnirefDb;
    std::vector<MMseqsParameter*> buildUnirefTree;
    std::vector<MMseqsParameter*> assignUniref;
    std::vector<MMseqsParameter*> createCommonKmerList;
    std::vector<MMseqsParameter*> mergeAssemblyFiles;
    std::vector<MMseqsParameter*> createTaxDb;
    std::vector<MMseqsParameter*> refineReport;

    // UniRef
    PARAMETER(UNIREF_NUMBERS)
    std::string unirefNumbers;

    // Superkingdom taxonomy id
    PARAMETER(BACTERIA_TAX_ID)
    PARAMETER(ARCHAEA_TAX_ID)

    // DB and classify
    PARAMETER(SKIP_REDUNDANCY)
    PARAMETER(VALIDATE_DB)
    PARAMETER(SYNCMER)
    PARAMETER(SMER_LEN)
    PARAMETER(KMER_FORMAT)
    PARAMETER(UNIREF_XML)
    PARAMETER(PARAM_CUSTOM_METAMER)
    PARAMETER(SPACE_MASK)

    // Classify
    PARAMETER(SEQ_MODE)
    PARAMETER(INTERLEAVED)
    PARAMETER(PRECISION_MODE)
    PARAMETER(MIN_SCORE)
    PARAMETER(HAMMING_MARGIN)
    PARAMETER(MIN_SP_SCORE)
    PARAMETER(TINFO_PATH)
    PARAMETER(RAM_USAGE)
    PARAMETER(PRINT_LOG)
    PARAMETER(MIN_AA_MATCH)
    PARAMETER(MIN_AA_MATCH_EUK)
    PARAMETER(MATCH_PER_KMER)
    PARAMETER(MIN_SS_MATCH)
    PARAMETER(TIE_RATIO)
    PARAMETER(PRINT_LINEAGE)
    PARAMETER(MAX_SHIFT)
    PARAMETER(GAP_PENALTY)
    PARAMETER(NEIGHBOR_KMERS)
    PARAMETER(PMD_KMER)
    PARAMETER(DISABLE_TRIMMING)
    PARAMETER(SCORE_MODE)
    PARAMETER(DB_TOTAL_LENGTH)
    PARAMETER(MAX_E_VALUE)
    PARAMETER(USE_ALL_MATCHES)
    PARAMETER(MAX_HDIST)
    PARAMETER(TIE_BRAKER)
    PARAMETER(TOP_SPECIES)
    PARAMETER(MIN_SCORE_RATIO)
    PARAMETER(MAPPING_OUTPUT)
    PARAMETER(UNCLASSIFIED)
    PARAMETER(QUERY_FILE)
    PARAMETER(EXP_TIEBREAK)

    // classify || refine-report
    PARAMETER(MIN_AVG_SCORE)
    // filter-candidates: coverage-based species filtering
    PARAMETER(MIN_ADJ_EVENNESS)
    PARAMETER(MIN_COUNT)
    PARAMETER(MIN_UNIQUE_RATIO)
    PARAMETER(UNIQ_GATE_MIN_READS)
    PARAMETER(MIN_UNIQUE_TOP)
    PARAMETER(MIN_UNIQUE_AVG_SCORE)
    PARAMETER(MIN_UNIQUE_BREADTH_RATIO)
    PARAMETER(MIN_GENUS_UNIQ_RATIO)
    PARAMETER(BAIT_FILTER)
    PARAMETER(BAIT_SCORE)
    PARAMETER(BAIT_MIN_READS)
    PARAMETER(BAIT_FRAC)
    PARAMETER(TOP_N)
    // em2: generative abundance EM
    PARAMETER(COV_ALPHA)
    PARAMETER(NOISE_TAU)
    PARAMETER(NOISE_INIT)
    PARAMETER(EM_MAX_ITER)
    PARAMETER(BEST_LEAK)
    PARAMETER(LCA_RATIO)
    PARAMETER(DELTA_MAX)
    PARAMETER(MULTI_BREADTH)
    PARAMETER(WINDOW_RUNS)
    PARAMETER(UNIQ_GAP)
    PARAMETER(GENUS_UNIQ_RATIO)
    PARAMETER(TRIM_RESCUE)
    PARAMETER(UNIQ_SOLE_EXEMPT)
    PARAMETER(UNIQ_GAP_EXEMPT)
    PARAMETER(STRONG_SCORE)
    PARAMETER(MIN_STRONG_LOCI_FRAC)
    PARAMETER(MIN_STRONG_BREADTH_RATIO)
    PARAMETER(MIN_STRONG_UNIQ_BREADTH_RATIO)
    PARAMETER(MAX_TIE_CREDIT)
    PARAMETER(MIN_LOCI_FRAC)
    PARAMETER(MIN_UNIQ_ADJ_EVENNESS)
    PARAMETER(MIN_BREADTH_RATIO)
    PARAMETER(DROP_EMPTIED)
    // inspect-candidates: metric selection
    PARAMETER(MACRO_COV)
    PARAMETER(MACRO_STRONG_COV)
    PARAMETER(UNIFIED_SCORE)
    PARAMETER(UNIQUE_BREADTH)
    PARAMETER(ADJ_EVENNESS)
    PARAMETER(TRIM_BREADTH)
    PARAMETER(AVG_SCORE)
    PARAMETER(UNIQUE_RATIO)
    PARAMETER(MIN_CLADE_COUNT)
    PARAMETER(MIN_CLADE_PROPORTION)
    PARAMETER(PRINT_FILTERED_RESULTS)

    // extract
    PARAMETER(TARGET_TAX_ID)
    PARAMETER(EXTRACT_MODE)
    PARAMETER(PARAM_OUTDIR)

    // Group generation
    PARAMETER(MIN_EDGE_WEIGHT)
    PARAMETER(MIN_VOTE_SCORE)
    PARAMETER(SCORE_COL)
    PARAMETER(WEIGHT_MODE)
    int weightMode;


    // DB build parameters
    PARAMETER(LIBRARY_PATH)
    PARAMETER(TAXONOMY_PATH)
    PARAMETER(IS_ASSEMBLY)
    PARAMETER(SPLIT_NUM)
    PARAMETER(BUFFER_SIZE)
    PARAMETER(DB_NAME)
    PARAMETER(DB_DATE)
    PARAMETER(CDS_INFO)
    PARAMETER(MAKE_LIBRARY)
    PARAMETER(GTDB)
    PARAMETER(VALIDATE_INPUT)
    PARAMETER(READING_FRAME)
    PARAMETER(STORE_KMER_POS)
    PARAMETER(REP_GENOME_LIST)
    PARAMETER(NO_MASK_TAXA)
    PARAMETER(SKIP_PRODIGAL_TAXA)
    PARAMETER(GV_BINS)
    PARAMETER(MIN_EUK_CONTIG_LEN)
    PARAMETER(MIN_PROK_CONTIG_LEN)
    PARAMETER(PACK_INFO)
    PARAMETER(SDUST_T)
    PARAMETER(SDUST_W)

    // DB updated parameters
    PARAMETER(NEW_TAXA)

    //  parameters
    PARAMETER(TEST_RANK)
    PARAMETER(TEST_TYPE)
    PARAMETER(READID_COL)
    PARAMETER(TAXID_COL)

    PARAMETER(PRINT_COLUMNS)
    PARAMETER(CLADE_RANK)
    PARAMETER(SKIP_SECONDARY)
    PARAMETER(TOP_HIT_ONLY)

    // Filter
    PARAMETER(PRINT_MODE)

    // Sub-DB selection (classify / create-candidates)
    PARAMETER(SUB_DB_LIST)

    // reformat-db: write result as a new sub-DB instead of in-place
    PARAMETER(OUT_SUB_DB)

    // reformat-db: dedup identical k-mers (format 2)

    // Lazy reference-info reads during k-mer search

    // printInfo
    PARAMETER(INFO_BEGIN)
    PARAMETER(INFO_END)

    // expand_diffidx
    PARAMETER(KMER_BEGIN)
    PARAMETER(KMER_END)

    // classifiedRefiner
    PARAMETER(REMOVE_UNCLASSIFIED)
    PARAMETER(EXCLUDE_TAXID)
    PARAMETER(SELECT_TAXID)
    PARAMETER(SELECT_COLUMNS)
    PARAMETER(REPORT)
    PARAMETER(RANK)
    PARAMETER(HIGHER_RANK_FILE)

    // benchmark set
    PARAMETER(RANDOM_SEED)
    PARAMETER(ASSACC2TAXID)

    // Superkingdom taxonomy id
    int bacteriaTaxId;
    int archaeaTaxId;

    // DB and classify
    int skipRedundancy;
    int validateDb;
    int syncmer;
    int smerLen;
    int kmerFormat;
    std::string unirefXml;
    std::string customMetamer;

    // Classify
    int seqMode;
    int interleaved = 0;   // 1 = query file holds interleaved paired-end reads (implies paired processing)
    int precisionMode;
    float minScore;
    std::string spaceMask;
    uint8_t hammingMargin;
    float minSpScore;
    int ramUsage;
    int printLog;
    int matchPerKmer;
    int minSSMatch;
    float tieRatio;
    float thresholdK;
    float minVoteScr;
    int minEdgeWeight;
    int neighborKmers;
    int printLineage;
    int maxShift;
    int gapPenalty;
    int pmdKmer;
    int disableTrimming;
    int scoreMode;
    size_t dbTotalLength;
    double maxEValue;
    int useAllMatches;
    int maxHdist;
    int minAaMatch;
    int minAaMatchEuk;
    std::string priorityTaxa;
    int topSpecies;
    float minScoreRatio;   // create-candidates: store a below-tie candidate only if its idScore >= this fraction of the read's top idScore (0 = no relative floor)
    std::string mappingOutput;
    int unclassified = 0;      // --unclassified: also write out the reads left unclassified
    std::string queryFile;     // --query-file: original FASTA/Q read file(s) for --unclassified with classify-candidates
    int expTieBreak;           // classify-candidates experiment: gate species into a "true" set (--min-avg-score/--min-unique-ratio/--min-breadth-ratio etc.) and resolve true-vs-other read ties toward the true species
    bool candidateOnly; // create-candidates: write species-candidate DB and skip classification
    float minAvgScore;
    float minAdjEvenness;  // filter-candidates: remove species with adjustedEvenness below this
    int minCount;          // filter-candidates: min top-hit reads to keep a species (0 = disabled)
    float minUniqueRatio;  // filter-candidates: min unique-top fraction (uniqueTop/topReads) to keep a species (0 = disabled)
    int uniqGateMinReads;    // filter-candidates: min top-hit reads before the --min-unique-ratio gate is applied (thin species are exempt)
    int minUniqueTop;      // filter-candidates: min unique-top (sole winner) reads to keep a species (0 = disabled)
    float minUniqueAvgScore; // filter-candidates: min mean idScore of unique-top reads (anchor quality; 0 = disabled; species with no unique reads are not evaluable)
    float minUniqueBreadthRatio; // filter-candidates: min k/E window breadth of unique-top reads (0 = disabled; guarded by log10P < -4)
    float minGenusUniqRatio;     // filter-candidates: remove a species whose unique-top reads are below this fraction of its genus' best (0 = disabled)
    int baitFilter;              // filter-candidates: 1 = flag below-species bait nodes (contamination/mobile-element content attracting foreign reads) and drop their positionless low-score credits from the evidence and the output DB (0 = off)
    float baitScore;             // filter-candidates: a positionless credit below this idScore is bait-suspect (trend and removal use the same threshold)
    int baitMinReads;            // filter-candidates: min bait-suspect reads attributed to a below-species node before it can be flagged
    float baitFrac;              // filter-candidates: flag a below-species node when bait-suspect reads are at least this fraction of all reads attributed to it
    int topN;                    // filter-candidates: keep only each read's first N tie groups (create-candidates --top-species semantics on a stored-all DB; 0 = off)
    float covAlpha;              // em2: tempering exponent of the coverage (window-crowding) term (0 = off)
    float noiseTau;              // em2: decay scale of the noise class' score density (smaller = noise claims only very poor matches)
    float noiseInit;             // em2: initial mixture mass of the noise ("none of the above") class
    int emMaxIter;               // em2: maximum EM iterations
    float bestLeak;              // em2: weight multiplier for a candidate outscored beyond the tie margin (reference-gap leak probability; 1 = no score dominance)
    float lcaRatio;              // em2: species with posterior weight >= this fraction of the top join the read's LCA (closer to 1 = argmax-leaning, lower = LCA-leaning)
    float deltaMax;              // em2: cap on the learned per-species divergence delta_s; raise (e.g. 0.8) so distant relatives can hold a novel organism's low-score reads instead of losing them to the noise class
    int multiBreadth;            // inspect-candidates: add breadth columns at 512/1024/2048 windows (0 = off)
    int windowRuns;              // inspect-candidates: report runs (contiguous occupied-window blocks) and their z-score vs random placement, credited and unique (0 = off)
    int uniqGap;                 // inspect-candidates: report the runner-up score-gap structure of unique-top reads (uniqSoleFrac, uniqGapMed, uniqGapQ25; 0 = off)
    int inspectGenusUniqRatio;   // inspect-candidates: report uniqueTop / genus max uniqueTop (what --min-genus-uniq-ratio gates on; 0 = off)
    float trimRescue;            // filter-candidates: a distribution-gate removal is cancelled when the hot-trimmed metric is at least this (0 = no rescue)
    float uniqSoleExempt;        // filter-candidates: skip distribution gates when >= this fraction of unique wins have no runner-up (0 = off)
    float uniqGapExempt;         // filter-candidates: skip distribution gates when the median unique-win margin is at least this (0 = off)
    float strongScore;           // filter-candidates: idScore threshold defining a strong top/tie hit (0 = strong gates off)
    float minStrongLociFrac;     // filter-candidates: min positioned fraction of strong top/tie hits (0 = off)
    float minStrongBreadthRatio; // filter-candidates: min breadth ratio over strong top/tie hits' loci (0 = off)
    float minStrongUniqBreadthRatio; // filter-candidates: min breadth ratio over strong sole-top wins' loci (0 = off)
    int maxTieCredit;      // filter/inspect-candidates: reads tied across more than this many species credit no per-species metrics (conserved-region reads; 0 = disabled)
    float minLociFrac;     // filter-candidates: min fraction of credited reads carrying a genome position; ~0 means every match sits in non-representative strain content (DB-contamination signal). Auto-disabled when the DB stores no positions. 0 = disabled
    float minUniqAdjEvenness;    // filter-candidates: min adjusted evenness over unique-top reads' k-mer positions (outer gate, re-reads the DB; >=10 unique positioned reads only; 0 = disabled)
    float minBreadthRatio; // filter-candidates: remove species whose credited reads' genome-window occupancy is below this fraction of the uniform-placement expectation (noise gate; 0 = disabled; guarded by log10P < -4)
    int dropEmptied;       // filter-candidates: 1 = drop every read whose candidates are all removed; 0 (default) = keep multi-species reads at their higher-rank LCA, discard only reads uniquely mapped to a removed species
    int inspectMacroCov;   // inspect-candidates: 1 = report genome-window occupancy (macroCov, k/E ratio, log10P)
    float inspectMacroStrongCov; // inspect-candidates: strong-read score threshold; >0 adds strong-stratified occupancy + comparison to the all-read occupancy
    int inspectAvgScore;   // inspect-candidates: 1 = report mean idScore over credited reads
    int inspectUniqueRatio;// inspect-candidates: 1 = report unique-top counts and fraction
    int inspectUnifiedScore;// inspect-candidates: 1 = report unified score (2^H_obs / effective bins over the credited reads' k-mer position bins; same formula as the classify report)
    float trimBreadth;     // inspect-candidates: trim the hottest genome windows explaining this fraction of loci reads and report the residual breadth (hotWindows, hotFrac, trimmedRatio, trimmedLog10P); 0 disables
    int uniqueBreadth;     // inspect-candidates: 1 = report the breadth (k/E) of unique-top reads only (sole winner within the tie margin), excluding breadth borrowed via ties
    int inspectAdjEvenness;// inspect-candidates: 1 = report adjusted evenness twice (credited reads / unique-top reads)
    int minCladeCount;
    float minCladeProportion;
    std::string outFilteredResults;

    // Extract
    int targetTaxId;
    int extractMode;
    std::string outputDir;

    // Database creation
    std::string tinfoPath;
    std::string libraryPath;
    std::string taxonomyPath;
    std::string dbName;
    std::string dbDate;
    int splitNum;
    size_t bufferSize;
    std::string cdsInfo;
    int makeLibrary;
    std::string assAcc2taxid;
    int gtdb;
    int validateInput;
    int readingFrame;
    int storeKmerPos;
    std::string repGenomeList;
    std::string noMaskTaxa;
    std::string skipProdigalTaxa;
    // 1: include prodigal-gv giant-virus/gut-phage bins in meta-mode bin
    // selection for species under the virus clade (--virus-taxid, NCBI 10239).
    int gvBins;
    int minEukContigLen;
    int minProkContigLen;        // build: skip prokaryotic (non-Eukaryota, non-Viruses) contigs shorter than this (0 = off)
    int packInfo;
    int sdustT;  // --sdust-t: SDUST score threshold (used when --mask 2)
    int sdustW;  // --sdust-w: SDUST window length (used when --mask 2)

    // DB updated parameters
    std::string newTaxa;

    // Test parameters
    std::string testRank;
    std::string testType;
    std::string printColumns;
    int readIdCol;
    int taxidCol;
    int scoreCol;
    int topHitOnly;  // evaluate-candidates: evaluate only the top-scoring candidate per read
    std::string cladeRank;
    int skipSecondary;

    // Add to library
    bool assembly;

    // Filter
    int printMode;

    // Sub-DB selection: comma-separated sub-DB names to search ("" = all)
    std::string subDbList;

    // reformat-db: name of the new sub-DB to write the result to ("" = in-place)
    std::string outSubDb;

    // reformat-db: 1 = store each distinct k-mer value once plus a same-value
    // bitmap (Diffidx_format 2) instead of repeating values per tax ID

    // 1: fetch reference tax IDs only for AA-matched k-mer groups (default);
    // 0: stream them alongside the metamers (pre-lazy behavior)

    // printInfo
    size_t infoBegin;
    size_t infoEnd;
    size_t kmerBegin;
    size_t kmerEnd;

    bool removeUnclassified;
    std::string excludeTaxid;
    std::string selectTaxid;
    std::string selectColumns;
    bool report;
    std::string rank;
    int higherRankFile;
   
    // benchmark set
    int randomSeed;
    std::string assacc2taxid;

    void printParameters(const std::string &module, int argc,
                         const char* pargv[],
                         const std::vector<MMseqsParameter*> &par);
    
    // Shadows Parameters::printUsageMessage (called from the local
    // parseParameters below): same rendering, but Metabuli group titles and
    // titles printed on the short usage too. Keeps lib/mmseqs untouched.
    void printUsageMessage(const Command& command, unsigned int outputFlag, const char* extraText = NULL);

    void parseParameters(int argc, const char *pargv[], const Command &command, bool printPar, int parseFlags,
                        int outputFlags);

private:

    LocalParameters(LocalParameters const&);
    ~LocalParameters() {};
    void operator=(LocalParameters const&);
};

#endif //ADCLASSIFIER2_LOCALPARAMETERS_H
