#include "LocalParameters.h"
#include "Parameters.h"
#include "Parameters.cpp"
#include "Debug.h"
#include "CommandCaller.h"
#include "ByteParser.h"
#include <iomanip>
#include <algorithm>
#include <climits>
#include <cstdint>
#include "DistanceCalculator.h"

#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__NetBSD__) || defined(__OpenBSD__)
#include <sys/types.h>
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <sys/sysinfo.h>
#else
#include <unistd.h>
#endif

extern const char *version;

namespace {
uint64_t totalSystemRamBytes() {
#if defined(_WIN32)
    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);
    if (GlobalMemoryStatusEx(&status)) {
        return static_cast<uint64_t>(status.ullTotalPhys);
    }
    return 0;
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__NetBSD__) || defined(__OpenBSD__)
    uint64_t memSize = 0;
    size_t len = sizeof(memSize);
    if (sysctlbyname("hw.memsize", &memSize, &len, nullptr, 0) == 0 && memSize > 0) {
        return memSize;
    }
    return 0;
#elif defined(__linux__)
    struct sysinfo info;
    if (sysinfo(&info) == 0) {
        return static_cast<uint64_t>(info.totalram) * static_cast<uint64_t>(info.mem_unit);
    }
    return 0;
#elif defined(_SC_PHYS_PAGES) && defined(_SC_PAGE_SIZE)
    const long pages = sysconf(_SC_PHYS_PAGES);
    const long pageSize = sysconf(_SC_PAGE_SIZE);
    if (pages > 0 && pageSize > 0) {
        return static_cast<uint64_t>(pages) * static_cast<uint64_t>(pageSize);
    }
    return 0;
#else
    return 0;
#endif
}
}

int LocalParameters::defaultRamUsage() {
    static const int maxDefaultRamGiB = 128;
    static const uint64_t bytesPerGiB = 1024ULL * 1024ULL * 1024ULL;

    const uint64_t totalBytes = totalSystemRamBytes();
    if (totalBytes == 0) {
        return maxDefaultRamGiB;
    }

    const long double defaultBytes = static_cast<long double>(totalBytes) * 0.8L;
    const uint64_t defaultGiB = static_cast<uint64_t>(defaultBytes / bytesPerGiB);
    if (defaultGiB == 0) {
        return 1;
    }
    return static_cast<int>(std::min<uint64_t>(defaultGiB, maxDefaultRamGiB));
}

LocalParameters::LocalParameters() :
        Parameters(),
        UNIREF_NUMBERS(UNIREF_NUMBERS_ID,
                    "--uniref-size",
                    "CSV of UniRef 100/90/50 cluster sizes",
                    "CSV of UniRef 100/90/50 cluster sizes. Check UniRef release notes.",
                    typeid(std::string),
                    (void *) &unirefNumbers,
                    "^.*$"),
        BACTERIA_TAX_ID(BACTERIA_TAX_ID_ID,
                        "--bacteria-taxid",
                        "Taxonomy ID of bacteria taxon",
                        "NCBI: 2 [Default]\nCUSTOM: Check names.dmp file ",
                        typeid(int),
                        (void *) &bacteriaTaxId,
                        "^[0-9]+$"),
        ARCHAEA_TAX_ID(ARCHAEA_TAX_ID_ID,
                       "--archaea-taxid",
                       "Taxonomy ID of archaea taxon",
                       "NCBI: 2157 [Default]\nCUSTOM: Check names.dmp file ",
                       typeid(int),
                       (void *) &archaeaTaxId,
                       "^[0-9]+$"),
        SKIP_REDUNDANCY(SKIP_REDUNDANCY_ID,
                        "--skip-redundancy",
                        "Not storing k-mer's redundancy.",
                        "Not storing k-mer's redundancy.",
                        typeid(int),
                        (void *) &skipRedundancy,
                        "[0-1]"),
        VALIDATE_DB(VALIDATE_DB_ID,
                     "--validate-db",
                     "Validate the database",
                     "Validate the database. It checks if all required files are present and if the k-mer count is consistent.",
                     typeid(int),
                     (void *) &validateDb,
                     "[0-1]",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        SYNCMER(SYNCMER_ID,
                "--syncmer",
                "Using syncmer",
                "Using syncmer",
                typeid(int),
                (void *) &syncmer,
                "[0-1]",
                MMseqsParameter::COMMAND_PREFILTER),
        SMER_LEN(SMER_LEN_ID,
                 "--smer-len",
                 "s-mer length for syncmer selection",
                 "s-mer length for syncmer selection",
                 typeid(int),
                 (void *) &smerLen,
                 "^[0-9]+$",
                MMseqsParameter::COMMAND_PREFILTER),
        KMER_FORMAT(KMER_FORMAT_ID,
                    "--kmer-format",
                    "K-mer format",
                    "K-mer format",
                    typeid(int),
                    (void *) &kmerFormat,
                    "[1-5]"),
        UNIREF_XML(UNIREF_XML_ID,
                    "--uniref-xml",
                    "Path to UniRef XML file",
                    "Path to UniRef XML file",
                    typeid(std::string),
                    (void *) &unirefXml,
                    "^.*$"),
        PARAM_CUSTOM_METAMER(PARAM_CUSTOM_METAMER_ID,
                    "--custom-metamer",
                    "Path to custom metamer pattern JSON file",
                    "Path to custom metamer pattern JSON file",
                    typeid(std::string),
                    (void *) &customMetamer,
                    "^.*$",
                MMseqsParameter::COMMAND_PREFILTER),
        SEQ_MODE(SEQ_MODE_ID,
                 "--seq-mode",
                 "Sequencing type",
                 "Single-end: 1, Paired-end: 2, Long read: 3",
                 typeid(int),
                 (void *) &seqMode,
                 "[1-3]"),
        INTERLEAVED(INTERLEAVED_ID,
                 "--interleaved",
                 "Query file holds interleaved paired-end reads (implies paired-end)",
                 "Query file holds interleaved paired-end reads (implies paired-end)",
                 typeid(int),
                 (void *) &interleaved,
                 "[0-1]"),
        PRECISION_MODE(PRECISION_MODE_ID,
                    "--precise",
                    "Use presets for precise mode. 1: short-read, 2: HiFi long-read.",
                    "Use presets for precise mode. 1: short-read, 2: HiFi long-read.",
                    typeid(int),
                    (void *) &precisionMode,
                    "[0-2]"),
        MIN_SCORE(MIN_SCORE_ID,
                  "--min-score",
                  "Min. sequence similarity score",
                  "Min. sequence similarity score (0.0-1.0)",
                  typeid(float),
                  (void *) &minScore,
                  "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        SPACE_MASK(SPACE_MASK_ID,
               "--space-mask",
               "Mask for spaced k-mer",
               "Mask for spaced k-mer",
               typeid(std::string),
               (void *) &spaceMask,
               "^.*$",
                MMseqsParameter::COMMAND_PREFILTER),
        HAMMING_MARGIN(HAMMING_MARGIN_ID,
                       "--hamming-margin",
                       "Allowed extra Hamming distance", 
                       "It allows extra Hamming distance than the minimum distance.",
                       typeid(int),
                       (void *) &hammingMargin,
                       ""),
        MIN_SP_SCORE(MIN_SP_SCORE_ID,
                     "--min-sp-score",
                     "Min. score for species- or lower-level classification.",
                     "Min. score for species- or lower-level classification.",
                     typeid(float),
                     (void *) &minSpScore,
                     "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        TINFO_PATH(TINFO_PATH_ID,
                   "--tinfo-path",
                   "Path to prodigal training information files",
                   "Path to prodigal training information files",
                   typeid(std::string),
                   (void *) &tinfoPath,
                   "^.*$"),
        RAM_USAGE(RAM_USAGE_ID,
                  "--max-ram",
                  "RAM usage in GiB",
                  "RAM usage in GiB (default: min(80% of system RAM, 128 GiB))",
                  typeid(int),
                  (void *) &ramUsage,
                  "^[0-9]+$",
                MMseqsParameter::COMMAND_COMMON),
        PRINT_LOG(PRINT_LOG_ID,
                  "--print-log",
                  "Print logs to debug",
                  "Print logs to debug",
                  typeid(int),
                  (void *) &printLog,
                  "^[0-9]+$"),
        MIN_AA_MATCH(MIN_AA_MATCH_ID,
                     "--min-aa",
                     "Min. num. of amino acid matches",
                     "Min. number of amino acid matches for classification",
                     typeid(int),
                     (void *) &minAaMatch,
                     "^[0-9]+$"),
        MIN_AA_MATCH_EUK(MIN_AA_MATCH_EUK_ID,
                    "--min-aa-euk",
                    "Min. num. of amino acid matches for eukaryotes",
                    "Min. number of amino acid matches for eukaryotic classification",
                    typeid(int),
                    (void *) &minAaMatchEuk,
                    "^[0-9]+$"),
        MATCH_PER_KMER(MATCH_PER_KMER_ID,
                       "--match-per-kmer",
                       "Number of matches per query k-mer. ",
                       "Num. of matches per query k-mer. Larger values assign more memory for storing k-mer matches. ",
                       typeid(int),
                       (void *) &matchPerKmer,
                       "^[0-9]+$"),
        MIN_SS_MATCH(MIN_SS_MATCH_ID,
                    "--min-ss-match",
                    "Min. num. of ssp.-specific matches for ssp. classification",
                    "Min. number of ssp.-specific matches for ssp. classification",
                    typeid(int),
                    (void *) &minSSMatch,
                    "^[0-9]+$"),
        TIE_RATIO(TIE_RATIO_ID,
                  "--tie-ratio",
                  "Best * --tie-ratio is considered as a tie",
                  "Best * --tie-ratio is considered as a tie",
                  typeid(float),
                  (void *) &tieRatio,
                  "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        PRINT_LINEAGE(PRINT_LINEAGE_ID,
                      "--lineage",
                      "Print lineage information",
                      "Print lineage information",
                      typeid(int),
                      (void *) &printLineage,
                      "[0-1]"),
        MAX_SHIFT(MAX_SHIFT_ID,
                    "--max-shift",
                    "Max codon shift to link k-mers (Default: auto. Specify to override).",
                    "Max codon shift to link k-mers (Default: auto. Specify to override).",
                    typeid(int),
                    (void *) &maxShift,
                    "[1-9]"),
        GAP_PENALTY(GAP_PENALTY_ID,
                    "--gap-penalty",
                    "Apply gap penalty when scoring spaced match paths (0: off, 1: on)",
                    "Apply gap penalty when scoring spaced match paths (0: off, 1: on)",
                    typeid(int),
                    (void *) &gapPenalty,
                    "[0-1]"),
        NEIGHBOR_KMERS(NEIGHBOR_KMERS_ID,
                "--neighbor-kmers",
                "Discard common k-mer's neighbors",
                "Discard common k-mer's neighbors",
                typeid(int),
                (void *) &neighborKmers,
                "[0-4]"),
        PMD_KMER(PMD_KMER_ID,
                "--pmd-kmer",
                "Number of bases from each end to extract PMD-aware neighbor k-mers",
                "Number of bases from each end to extract PMD-aware neighbor k-mers",
                typeid(int),
                (void *) &pmdKmer,
                "^[0-9]+$"),
        DISABLE_TRIMMING(DISABLE_TRIMMING_ID,
                "--disable-trimming",
                "Disable query-end trimming",
                "Disable query-end trimming before translated k-mer extraction",
                typeid(int),
                (void *) &disableTrimming,
                "[0-1]"),
        SCORE_MODE(SCORE_MODE_ID,
                   "--score-mode",
                   "Scoring mode for classification",
                   "0: DNA hamming dist. 1: BLOSUM62 score 2: Both",
                   typeid(int),
                   (void *) &scoreMode,
                   "[0-2]"),
        DB_TOTAL_LENGTH(DB_TOTAL_LENGTH_ID,
                        "--db-size",
                        "Total length of sequences in the database (nt)",
                        "Total length of sequences in the database (nt)",
                        typeid(size_t),
                        (void *) &dbTotalLength,
                        "^[0-9]+$"),
        MAX_E_VALUE(MAX_E_VALUE_ID,
                        "-e",
                        "Ignore matches with larger E-value (0 to disable)",
                        "Ignore matches with larger E-value (0 to disable)",
                        typeid(double),
                        (void *) &maxEValue,
                        "^([-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?)|[0-9]*(\\.[0-9]+)?$"),
        USE_ALL_MATCHES(USE_ALL_MATCHES_ID,
                        "--use-all-matches",
                        "Use all k-mer matches instead of filtering",
                        "Use all k-mer matches instead of filtering",
                        typeid(int),
                        (void *) &useAllMatches,
                        "[0-1]"),
        MAX_HDIST(MAX_HDIST_ID,
                        "--max-hdist",
                        "Max. DNA Hamming dist. of a metamer match (-1 to disable)",
                        "Max. DNA Hamming dist. of a metamer match (-1 to disable)",
                        typeid(int),
                        (void *) &maxHdist,
                        "^-?[0-9]+$"),
        TIE_BRAKER(TIE_BRAKER_ID,
                 "--priority-taxid",
                 "Favors these and child taxa instead of LCA in case of a tie. (Comma-separated list of tax IDs.)",
                 "Favors these and child taxa instead of LCA in case of a tie. (Comma-separated list of tax IDs.)",
                 typeid(std::string),
                 (void *) &priorityTaxa,
                 "^.*$"),
        TOP_SPECIES(TOP_SPECIES_ID,
                 "--top-species",
                 "Keep top N tie groups of species candidates (create-candidates: 0 = all groups passing --min-score-ratio)",
                 "Keep the top N tie groups of species candidates. A tie group spans every score within the tie margin of its anchor (the best score not covered by the previous group), and is stored or dropped as a whole. In create-candidates, 0 stores every tie group that passes --min-score-ratio.",
                 typeid(int),
                 (void *) &topSpecies,
                 "^[0-9]+$"),
        MIN_SCORE_RATIO(MIN_SCORE_RATIO_ID,
                 "--min-score-ratio",
                 "Keep a non-top tie group only if its anchor idScore >= ratio * top idScore (create-candidates)",
                 "create-candidates: a tie group below the top group is stored only while its anchor idScore is at least this fraction of the read's top idScore. The top group is always stored. Prunes implausible low-score candidates that would otherwise anchor noise species in filtering. 0 disables the relative floor.",
                 typeid(float),
                 (void *) &minScoreRatio,
                 "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MAPPING_OUTPUT(MAPPING_OUTPUT_ID,
                 "--mapping-output",
                 "Binary output path for per-query species candidates",
                 "Binary output path for per-query species candidates",
                 typeid(std::string),
                 (void *) &mappingOutput,
                 "^.*$"),
        UNCLASSIFIED(UNCLASSIFIED_ID,
                 "--unclassified",
                 "Also write the reads left unclassified to <outDir>/<jobId>_unclassified",
                 "Also write the reads left unclassified (classification == 0) to <outDir>/<jobId>_unclassified[.fna|.fq]. 0: off, 1: on",
                 typeid(int),
                 (void *) &unclassified,
                 "^[0-1]$"),
        QUERY_FILE(QUERY_FILE_ID,
                 "--query-file",
                 "Original query FASTA/Q for --unclassified",
                 "Original query FASTA/Q for --unclassified",
                 typeid(std::string),
                 (void *) &queryFile,
                 "^.*$"),
        EXP_TIEBREAK(EXP_TIEBREAK_ID,
                 "--exp-tiebreak",
                 "Experiment: break true-vs-other species ties toward gated 'true' species",
                 "Experiment: break true-vs-other species ties toward gated 'true' species",
                 typeid(int),
                 (void *) &expTieBreak,
                 "^[0-1]$"),
        MIN_AVG_SCORE(MIN_AVG_SCORE_ID,
                "--min-avg-score",
                "Min. average score for classification",
                "Min. average score for classification (0.0-1.0)",
                typeid(float),
                (void *) &minAvgScore,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_ADJ_EVENNESS(MIN_ADJ_EVENNESS_ID,
                "--min-adj-evenness",
                "Min. window evenness of credited reads (Pielou, one locus per read)",
                "filter-candidates: remove a species whose credited reads (top hit + within-margin ties per read, tie-capped included) are spread unevenly across its occupied genome windows: Pielou evenness H/log2(occupied windows) of the one-locus-per-read window counts below this. Rescued when the hot-trimmed evenness clears --trim-rescue, skipped under the uniq-gap immunity. Needs k-mer positions and genome sizes. 0 disables.",
                typeid(float),
                (void *) &minAdjEvenness,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_COUNT(MIN_COUNT_ID,
                "--min-count",
                "Min. top-hit reads to keep a species",
                "Min. top-hit reads to keep a species",
                typeid(int),
                (void *) &minCount,
                "^[0-9]+$"),
        MIN_UNIQUE_RATIO(MIN_UNIQUE_RATIO_ID,
                "--min-uniq-ratio",
                "Min. unique-top fraction to keep a species",
                "Min. unique-top fraction to keep a species",
                typeid(float),
                (void *) &minUniqueRatio,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        UNIQ_GATE_MIN_READS(UNIQ_GATE_MIN_READS_ID,
                "--uniq-gate-min-reads",
                "Min. top-hit reads before --min-unique-ratio applies",
                "Min. top-hit reads before --min-unique-ratio applies",
                typeid(int),
                (void *) &uniqGateMinReads,
                "^[0-9]+$"),
        MIN_UNIQUE_TOP(MIN_UNIQUE_TOP_ID,
                "--min-uniq-top",
                "Min. unique-top reads to keep a species",
                "Min. unique-top reads to keep a species",
                typeid(int),
                (void *) &minUniqueTop,
                "^[0-9]+$"),
        MIN_UNIQUE_AVG_SCORE(MIN_UNIQUE_AVG_SCORE_ID,
                "--min-uniq-avg-score",
                "Min. mean idScore of unique-top reads",
                "Min. mean idScore of unique-top reads",
                typeid(float),
                (void *) &minUniqueAvgScore,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_UNIQUE_BREADTH_RATIO(MIN_UNIQUE_BREADTH_RATIO_ID,
                "--min-uniq-breadth-ratio",
                "Min. ratio of observed to expected genomic window count (using only unique-top reads)",
                "Min. ratio of observed to expected genomic window count (using only unique-top reads)",
                typeid(float),
                (void *) &minUniqueBreadthRatio,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_GENUS_UNIQ_RATIO(MIN_GENUS_UNIQ_RATIO_ID,
                "--min-genus-uniq-ratio",
                "Remove a species whose unique-top reads are below this fraction of its genus' best (0 = off)",
                "filter-candidates: genus-relative uniqueness gate. A reference-vs-strain shadow of a dominant relative keeps genome-wide sole-top reads and passes the absolute gates, but holds far less unique mass than the real species. After the other gates converge, a species whose unique-top read count is below this fraction of the maximum within its genus is removed. The genus' best species is never removed, genera whose best has < 50 unique reads are skipped, and species without a genus rank are exempt. 0 disables.",
                typeid(float),
                (void *) &minGenusUniqRatio,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        BAIT_FILTER(BAIT_FILTER_ID,
                "--bait-filter",
                "Flag below-species bait nodes and drop their positionless low-score credits (0 = off)",
                "filter-candidates: strain-bait filter. Non-representative content of a strain/subspecies assembly (contamination or mobile elements) attracts foreign reads as positionless low-score credits, inflating the species' read count and ESPECIALLY its uniqueness (bait matches are unique by construction). Before gating, reads credited as (positionless AND idScore < --bait-score) are attributed to the dominant below-species taxon of their candidate's k-mer counts; a node receiving >= --bait-min-reads such reads that make up >= --bait-frac of all reads attributed to it is flagged (any rank below species: strain, subspecies, no rank). Flagged nodes' bait credits are removed from the gating evidence and from the written DB, so reads whose only candidate was bait come out unclassified and reads with alternatives resolve among them. Requires a candidate DB with k-mer positions. 0 disables.",
                typeid(int),
                (void *) &baitFilter,
                "^[0-1]$"),
        BAIT_SCORE(BAIT_SCORE_ID,
                "--bait-score",
                "A positionless credit below this idScore is bait-suspect (trend and removal threshold)",
                "filter-candidates: idScore threshold of the bait signature. Genuine strain-specific content of a present organism is matched near-perfectly (idScore ~1), while foreign reads land on bait content at the contaminant's divergence (~0.7-0.9); positionless credits below this score count toward a node's bait trend and are removed when the node is flagged.",
                typeid(float),
                (void *) &baitScore,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        BAIT_MIN_READS(BAIT_MIN_READS_ID,
                "--bait-min-reads",
                "Min. bait-suspect reads attributed to a below-species node before it can be flagged",
                "filter-candidates: absolute evidence floor for the bait trend; nodes with fewer bait-suspect reads are never flagged (the fraction is noise on thin evidence).",
                typeid(int),
                (void *) &baitMinReads,
                "^[0-9]+$"),
        BAIT_FRAC(BAIT_FRAC_ID,
                "--bait-frac",
                "Flag a node when bait-suspect reads are at least this fraction of its sole-top attributed reads",
                "filter-candidates: trend threshold, judged on the sole-top compartment (reads where the species is the only tie-margin candidate). Tie reads -- shared mobile-element content matched by several species at once -- are excluded from both sides, since under a genuinely present species they dilute the fraction below any usable threshold. A bait node's sole-top reads are mostly low-score and positionless, while a genuinely present strain's are matched near-perfectly.",
                typeid(float),
                (void *) &baitFrac,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        TOP_N(TOP_N_ID,
                "--top-n",
                "Keep only each read's first N candidate tie groups (0 = off)",
                "filter-candidates: reproduce create-candidates' --top-species selection on a DB that stored every candidate (--top-species 0 --min-score-ratio 0). Per read, candidates are stored best-first; the first N whole tie groups are kept (same group-margin walk as create-candidates, including the --min-score-ratio anchor floor), the rest are dropped from the evidence and the output. 0 disables.",
                typeid(int),
                (void *) &topN,
                "^[0-9]+$"),
        COV_ALPHA(COV_ALPHA_ID,
                "--cov-alpha",
                "em2: tempering exponent of the coverage (window-crowding) penalty (0 = off)",
                "em2: strength of the coverage term. Reads landing in a species' over-crowded genome windows (relative to its mean window mass) are down-weighted by (mean/occupancy)^alpha. Reads within a fragment are positionally correlated, so the term is tempered rather than used at full strength; 0 disables it.",
                typeid(float),
                (void *) &covAlpha,
                "^[0-9]*(\\.[0-9]+)?$"),
        NOISE_TAU(NOISE_TAU_ID,
                "--noise-tau",
                "em2: decay scale of the noise class' score density",
                "em2: the 'none of the above' class explains a read with density proportional to exp(-bestScore/tau), normalized on [0,1]. Smaller tau concentrates the noise class on very poor matches, protecting low-score but consistent evidence of genuinely present species.",
                typeid(float),
                (void *) &noiseTau,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        NOISE_INIT(NOISE_INIT_ID,
                "--noise-init",
                "em2: initial mixture mass of the noise class",
                "em2: starting share of the 'none of the above' class; re-estimated every iteration like the species shares.",
                typeid(float),
                (void *) &noiseInit,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        EM_MAX_ITER(EM_MAX_ITER_ID,
                "--max-iter",
                "em2: maximum EM iterations",
                "em2: hard iteration cap; the loop also stops when the abundances stop moving and a final pruning pass removes nothing.",
                typeid(int),
                (void *) &emMaxIter,
                "^[1-9][0-9]*$"),
        BEST_LEAK(BEST_LEAK_ID,
                "--best-leak",
                "em2: weight multiplier for a candidate outscored beyond the tie margin",
                "em2: bounded score dominance. A read scoring HIGHER on another reference than on its own genome is a rare, reference-gap event, so a candidate whose score trails the read's best by more than the tie margin pays this constant factor. Being a constant it cannot reproduce the exponential score-weight pathology (abundance ratios above 1/leak still flip a read), but it stops a large species' learned divergence from swallowing its smaller sisters' reads. 1 disables.",
                typeid(float),
                (void *) &bestLeak,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        LCA_RATIO(LCA_RATIO_ID,
                "--lca-ratio",
                "em2: species with posterior weight >= this fraction of the top join the read's LCA",
                "em2: per-read output rule. A classified read is labeled with the single best-posterior species unless other surviving species hold at least this fraction of the top weight, in which case the label is their LCA. Values near 1 lean toward argmax labels (abundance breaks ties), lower values lean toward conservative LCA labels.",
                typeid(float),
                (void *) &lcaRatio,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        DELTA_MAX(DELTA_MAX_ID,
                "--delta-max",
                "em2: cap on the learned per-species divergence",
                "em2: upper bound of each species' learned typical reference distance delta_s. At the default 0.5 a species' fitted score center can never go below 0.5, so consistent low-score evidence (a distant relative capturing a novel organism, as in species-exclusion settings) is unfittable and falls to the noise class; raising the cap (e.g. 0.8) lets such a species hold those reads. Scattered junk still cannot form a tight fit at any center.",
                typeid(float),
                (void *) &deltaMax,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MULTI_BREADTH(MULTI_BREADTH_ID,
                "--multi-breadth",
                "inspect-candidates: add breadth ratio/log10P columns at 512/1024/2048 windows (0 = off)",
                "inspect-candidates: in addition to the 256-window breadth columns, report occupied windows, breadth ratio, and log10P at 512, 1024, and 2048 windows (same one-locus-per-read loci, same occupancy model). Finer windows keep their contrast only for deeply sampled species (saturation needs reads >> windows); comparing scales shows where each species leaves the saturated regime. 0 disables.",
                typeid(int),
                (void *) &multiBreadth,
                "^[0-1]$"),
        WINDOW_RUNS(WINDOW_RUNS_ID,
                "--window-runs",
                "inspect-candidates: report occupied-window run counts and z-scores vs random placement (0 = off)",
                "inspect-candidates: report windowRuns/runsZ (credited loci) and uniqWindowRuns/uniqRunsZ (unique-top loci): the number of contiguous blocks of occupied genome windows, and its z-score under random placement of k occupied among W windows (E = k(W-k+1)/W). Breadth and evenness are permutation-invariant; runs see the arrangement: a species confined to contiguous divergence islands has far fewer runs than random (strongly negative z), while random missing windows keep z near 0. 0 disables.",
                typeid(int),
                (void *) &windowRuns,
                "^[0-1]$"),
        UNIQ_GAP(UNIQ_GAP_ID,
                "--uniq-gap",
                "inspect-candidates: report the runner-up gap structure of unique-top reads (0 = off)",
                "inspect-candidates: for each species' unique-top reads, report uniqSoleFrac (fraction with no other candidate on the read at all), and over the reads that do have a runner-up, uniqGapMed / uniqGapQ25 (median / lower-quartile of winner idScore minus the best other candidate's). A real species wins its unique reads in its own distinctive regions -- the runner-up is absent or far below; a reference-vs-strain shadow wins only by the local reference-distance difference, so the source species sits close behind on nearly every unique read (small gaps, soleFrac near 0). Needs a candidate DB that stores below-tie candidates (create-candidates --top-species 0 or a large N). 0 disables.",
                typeid(int),
                (void *) &uniqGap,
                "^[0-1]$"),
        GENUS_UNIQ_RATIO(GENUS_UNIQ_RATIO_ID,
                "--genus-uniq-ratio",
                "inspect-candidates: report uniqueTop / genus-max uniqueTop (0 = off)",
                "inspect-candidates: report genusUniqRatio = the species' unique-top read count over the maximum unique-top count within its genus (1 for the genus' best species; '-' when the species has no genus rank or the genus max is 0). This is the quantity filter-candidates' --min-genus-uniq-ratio gates on, computed here over all inspected species without removals, so thresholds can be previewed. 0 disables.",
                typeid(int),
                (void *) &inspectGenusUniqRatio,
                "^[0-1]$"),
        TRIM_RESCUE(TRIM_RESCUE_ID,
                "--trim-rescue",
                "filter-candidates: cancel a distribution-gate removal when the hot-trimmed metric is at least this (0 = no rescue)",
                "filter-candidates: defender threshold for the breadth/evenness gates. Each gate's removal is cancelled when the corresponding hot-window-trimmed metric (trim fraction = --trim-breadth) is at least this value: hits pulled from relatives pile into a few hot windows, so a genuine species' residue turns uniform after trimming, while a shadow confined to divergence islands stays low. 0 disables the rescue.",
                typeid(float),
                (void *) &trimRescue,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        UNIQ_SOLE_EXEMPT(UNIQ_SOLE_EXEMPT_ID,
                "--uniq-sole-exempt",
                "filter-candidates: skip distribution gates when >= this fraction of unique wins have no runner-up (0 = off)",
                "filter-candidates: uniq-gap immunity, part 1 (genus gate only). A species whose unique-top reads mostly have NO other stored candidate at all cannot be a leak of a relative; when that fraction is at least this value the species skips the --min-genus-uniq-ratio gate. Distribution gates are unaffected (decisive wins do not rebut spatial confinement). Needs a candidate DB that stores below-tie candidates. 0 disables.",
                typeid(float),
                (void *) &uniqSoleExempt,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        UNIQ_GAP_EXEMPT(UNIQ_GAP_EXEMPT_ID,
                "--uniq-gap-exempt",
                "filter-candidates: skip distribution gates when the median unique-win margin is at least this (0 = off)",
                "filter-candidates: uniq-gap immunity, part 2 (genus gate only). Over a species' unique-top reads that do have a runner-up, take the median of (winner idScore - best other candidate's idScore). A leak wins only by the local reference-distance difference (margins of a few percent), so a median margin at least this value rebuts the leakage hypothesis and the species skips the --min-genus-uniq-ratio gate. Distribution gates are unaffected. Needs a candidate DB that stores below-tie candidates. 0 disables.",
                typeid(float),
                (void *) &uniqGapExempt,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        STRONG_SCORE(STRONG_SCORE_ID,
                "--strong-score",
                "filter-candidates: idScore threshold defining a strong top/tie hit (0 = strong gates off)",
                "filter-candidates: a top/tie member (tie-capped reads included) with idScore at or above this threshold counts as a strong hit for the --min-strong-* gates. 0 disables all strong gates.",
                typeid(float),
                (void *) &strongScore,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        MIN_STRONG_LOCI_FRAC(MIN_STRONG_LOCI_FRAC_ID,
                "--min-strong-loci-frac",
                "Min. positioned fraction of strong top/tie hits (0 = off)",
                "filter-candidates: remove a species whose strong top/tie hits (idScore >= --strong-score) carry a genome position at a rate below this. High-scoring matches that land exclusively on non-representative content signal contamination/HGT rather than presence. Judged only with enough strong hits; needs k-mer positions. 0 disables.",
                typeid(float),
                (void *) &minStrongLociFrac,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        MIN_STRONG_BREADTH_RATIO(MIN_STRONG_BREADTH_RATIO_ID,
                "--min-strong-breadth-ratio",
                "Min. breadth ratio over strong top/tie hits' loci (0 = off)",
                "filter-candidates: breadth gate (k/E with log10P guard) computed over strong top/tie hits only (idScore >= --strong-score). A false relative keeps broad weak coverage while its strong wins collapse into shared regions. Rescued when the hot-trimmed strong breadth clears --trim-rescue. 0 disables.",
                typeid(float),
                (void *) &minStrongBreadthRatio,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        MIN_STRONG_UNIQ_BREADTH_RATIO(MIN_STRONG_UNIQ_BREADTH_RATIO_ID,
                "--min-strong-uniq-breadth-ratio",
                "Min. breadth ratio over strong sole-top wins' loci (0 = off)",
                "filter-candidates: breadth gate (k/E with log10P guard) computed over sole-top wins whose winning idScore is at or above --strong-score. Asks whether the species' decisive exclusive evidence spreads over its genome. Rescued when the hot-trimmed metric clears --trim-rescue. 0 disables.",
                typeid(float),
                (void *) &minStrongUniqBreadthRatio,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        MAX_TIE_CREDIT(MAX_TIE_CREDIT_ID,
                "--max-tie-set",
                "Max. num. of tied top hits; reads above this credit no reads/avgScore.",
                "filter/inspect-candidates: a read tied across more than this many species credits no reads/avgScore (conserved-region read); it still counts in the uniqueness denominator and the distribution stats (breadth/evenness/unified). 0 disables.",
                typeid(int),
                (void *) &maxTieCredit,
                "^[0-9]+$"),
        MIN_LOCI_FRAC(MIN_LOCI_FRAC_ID,
                "--min-loci-frac",
                "Min. fraction of reads with a genome position",
                "Min. fraction of reads with a genome position",
                typeid(float),
                (void *) &minLociFrac,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_UNIQ_ADJ_EVENNESS(MIN_UNIQ_ADJ_EVENNESS_ID,
                "--min-uniq-adj-evenness",
                "Min. window evenness of unique-top reads (Pielou, one locus per read)",
                "filter-candidates: same window-evenness gate over unique-top reads only (reads the species wins as the sole candidate within the tie margin). Rescued when the hot-trimmed unique evenness clears --trim-rescue, skipped under the uniq-gap immunity. Needs k-mer positions and genome sizes. 0 disables.",
                typeid(float),
                (void *) &minUniqAdjEvenness,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        MIN_BREADTH_RATIO(MIN_BREADTH_RATIO_ID,
                "--min-breadth-ratio",
                "Min. ratio of observed to expected genomic window count",
                "Min. ratio of observed to expected genomic window count",
                typeid(float),
                (void *) &minBreadthRatio,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        DROP_EMPTIED(DROP_EMPTIED_ID,
                "--drop-emptied",
                "Drop reads whose candidates are all filtered out",
                "Drop reads whose candidates are all filtered out",
                typeid(int),
                (void *) &dropEmptied,
                "^[0-1]$"),
        MACRO_COV(MACRO_COV_ID,
                "--macro-cov",
                "report genome-window occupancy of credited reads",
                "report genome-window occupancy of credited reads",
                typeid(int),
                (void *) &inspectMacroCov,
                "^[0-1]$"),
        MACRO_STRONG_COV(MACRO_STRONG_COV_ID,
                "--macro-strong-cov",
                "inspect-candidates: strong-match score threshold for stratified occupancy (0 disables)",
                "inspect-candidates: idScore threshold above which a top/tie member counts as a strong match (tie-capped reads included; below-tie candidates do NOT count). >0 adds the genome-window occupancy of strong matches, strongVsAll = strongRatio/ratio, strongLociFrac, and the strong unique columns; a false relative keeps broad weak coverage but its strong wins collapse into shared regions. Implies the --macro-cov columns. 0 disables.",
                typeid(float),
                (void *) &inspectMacroStrongCov,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        UNIFIED_SCORE(UNIFIED_SCORE_ID,
                "--unified-score",
                "inspect-candidates: report the unified score of credited reads' k-mer positions",
                "inspect-candidates: report the unified score (2^H / effective bins, where H is the Shannon entropy of the credited reads' k-mer position bin counts; same formula as the classify report's unified_score). Needs a --kmer-pos candidate DB and genome sizes. 0: off, 1: on",
                typeid(int),
                (void *) &inspectUnifiedScore,
                "^[0-1]$"),
        UNIQUE_BREADTH(UNIQUE_BREADTH_ID,
                "--unique-breadth",
                "inspect-candidates: breadth (k/E) of unique-top reads only",
                "inspect-candidates: report the genome-window breadth of unique-top reads only (reads the species wins as the sole candidate within the tie margin): uniqLociReads, uniqWindows, uniqBreadthRatio (k/E), uniqLog10P. Excludes breadth borrowed via ties, so it asks whether the species' exclusive evidence spreads over its own genome. Implies the --macro-cov columns. 0: off, 1: on",
                typeid(int),
                (void *) &uniqueBreadth,
                "^[0-1]$"),
        ADJ_EVENNESS(ADJ_EVENNESS_ID,
                "--adj-evenness",
                "inspect-candidates: adjusted evenness of credited and of unique-top reads",
                "inspect-candidates: report adjusted evenness (observed Shannon entropy of the k-mer position bin counts over the entropy expected from uniform placement; computeCoverageMetric) twice per species: over credited reads (adjEvenness) and over unique-top reads only (uniqAdjEvenness). Needs a --kmer-pos candidate DB and genome sizes. 0: off, 1: on",
                typeid(int),
                (void *) &inspectAdjEvenness,
                "^[0-1]$"),
        TRIM_BREADTH(TRIM_BREADTH_ID,
                "--trim-breadth",
                "inspect-candidates: trim the hottest windows explaining this fraction of loci reads, report residual breadth (0 disables)",
                "inspect-candidates: remove the smallest set of hottest genome windows (by one-locus-per-read occupancy) whose reads sum to at least this fraction of the species' loci reads, then report the residual breadth: hotWindows (how many windows that took -- few means concentration, many means the mass is spread), hotFrac (the fraction actually removed), trimmedRatio (k'/E' over the remaining windows), trimmedLog10P, and trimmedEvenness (Pielou evenness of the surviving window counts). Hits pulled from relatives pile into a few conserved windows, so a genuine species sheds them within a few windows and keeps a uniform residual spread (trimmedRatio near 1), while a shadow confined to divergence islands loses its breadth entirely. Requires the --macro-cov columns. 0 disables.",
                typeid(float),
                (void *) &trimBreadth,
                "^0(\\.[0-9]+)?$|^1(\\.0+)?$"),
        AVG_SCORE(AVG_SCORE_ID,
                "--avg-score",
                "inspect-candidates: report mean idScore over credited reads (0/1)",
                "inspect-candidates: 1 = report per species the number of credited reads (top hit + within-margin ties) and their mean idScore.",
                typeid(int),
                (void *) &inspectAvgScore,
                "^[0-1]$"),
        UNIQUE_RATIO(UNIQUE_RATIO_ID,
                "--unique-ratio",
                "inspect-candidates: report unique-top counts and fraction (0/1)",
                "inspect-candidates: 1 = report per species the reads where it is the sole top candidate (no tie within the --tie-ratio margin) and their fraction of its credited reads.",
                typeid(int),
                (void *) &inspectUniqueRatio,
                "^[0-1]$"),
        MIN_CLADE_COUNT(MIN_CLADE_COUNT_ID,
                "--min-clade-count",
                "Min. read count for a clade",
                "Min. read count for a clade",
                typeid(int),
                (void *) &minCladeCount,
                "^[0-9]+$"),
        MIN_CLADE_PROPORTION(MIN_CLADE_PROPORTION_ID,
                "--min-clade-proportion",
                "Min. read proportion for a clade (0.0-1.0)",
                "Min. read proportion for a clade (0.0-1.0)",
                typeid(float),
                (void *) &minCladeProportion,
                "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        PRINT_FILTERED_RESULTS(PRINT_FILTERED_RESULTS_ID,
                "--filtered-results",
                "Print filtered classification results",
                "Print filtered classification results",
                typeid(std::string),
                (void *) &outFilteredResults,
                "^.*$"),
        TARGET_TAX_ID(TARGET_TAX_ID_ID,
               "--tax-id",
               "Tax. ID of clade. -1 for unclassified reads",
               "Tax. ID of clade. -1 for unclassified reads",
               typeid(int),
               (void *) &targetTaxId,
               "^([0-9]+|-1)$"),
        EXTRACT_MODE(EXTRACT_MODE_ID,
                     "--extract-format",
                     "0: original format, 1: FASTA, 2: FASTQ",
                     "0: original format, 1: FASTA, 2: FASTQ",
                     typeid(int),
                     (void *) &extractMode,
                     "[0-2]"),
        PARAM_OUTDIR(PARAM_OUTDIR_ID,
                    "--outdir",
                    "Output directory",
                    "Output directory",
                    typeid(std::string),
                    (void *) &outputDir,
                    "^.*$"),
        MIN_EDGE_WEIGHT(MIN_EDGE_WEIGHT_ID,
                        "--min-edge",
                        "Min. edge weight for read grouping",
                        "Min. edge weight for read grouping",
                        typeid(int),
                        (void *) &minEdgeWeight,
                        "^[0-9]+$"),
        MIN_VOTE_SCORE(MIN_VOTE_SCORE_ID,
                    "--min-vote-score",
                    "Min. classification score to vote.",
                    "Min. classification score to vote.",
                    typeid(float),
                    (void *) &minVoteScr,
                    "^0(\\.[0-9]+)?|1(\\.0+)?$"),
        SCORE_COL(SCORE_COL_ID,
                  "--score-col",
                  "Score column index (1-based).",
                  "Score column index (1-based).",
                  typeid(int),
                  (void *) &scoreCol,
                  "^[0-9]+$"),
        WEIGHT_MODE(WEIGHT_MODE_ID,
                    "--weight-mode",
                    "Majority LCA weight mode.",
                    "Majority LCA weight mode. 0:uniform, 1:score, 2:score squared",
                    typeid(int),
                    (void *) &weightMode,
                    "[0-2]"),
        LIBRARY_PATH(LIBRARY_PATH_ID,
                     "--library-path",
                     "Path to library where the FASTA files are stored",
                     "Path to library where the FASTA files are stored",
                     typeid(std::string),
                     (void *) &libraryPath,
                     "^.*$"),
        TAXONOMY_PATH(TAXONOMY_PATH_ID,
                      "--taxonomy-path",
                      "Directory where the taxonomy dump files are stored",
                      "Directory where the taxonomy dump files are stored",
                      typeid(std::string),
                      (void *) &taxonomyPath,
                      "^.*$"),
        IS_ASSEMBLY(IS_ASSEMBLY_ID,
                    "--assembly",
                    "Input is an assembly",
                    "Input is an assembly",
                    typeid(bool),
                    (void *) &assembly,
                    ""),
        SPLIT_NUM(SPLIT_NUM_ID,
                  "--split-num",
                  "A database is divided to N splits (offsets). During classification, unnecessary splits are skipped",
                  "A database is divided to N splits (offsets). During classification, unnecessary splits are skipped",
                  typeid(int),
                  (void *) &splitNum,
                  "^[0-9]+$",
                MMseqsParameter::COMMAND_PREFILTER),
        BUFFER_SIZE(BUFFER_SIZE_ID,
                    "--buffer-size",
                    "Buffer size (the number of k-mers)",
                    "Buffer size (the number of k-mers)",
                    typeid(size_t),
                    (void *) &bufferSize,
                    "^[0-9]+$"),
        DB_NAME(DB_NAME_ID,
                "--db-name",
                "Name of the database (a random number as default)",
                "Database name",
                typeid(std::string),
                (void *) &dbName,
                "^.*$",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        DB_DATE(DB_DATE_ID,
                "--db-date",
                "Date of the database creation (current date as default)",
                "Date of the database creation",
                typeid(std::string),
                (void *) &dbDate,
                "^.*$",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        CDS_INFO(CDS_INFO_ID,
                 "--cds-info",
                 "List of CDS files. Set 'x' for six-frame translation.",
                 "List of CDS files. Set 'x' for six-frame translation.",
                 typeid(std::string),
                 (void *) &cdsInfo,
                 "^.*$",
                MMseqsParameter::COMMAND_ALIGN),
        MAKE_LIBRARY(MAKE_LIBRARY_ID,
                     "--make-library",
                     "Make species library. Use it when multiple species are in the same FASTA.",
                     "Make library.",
                     typeid(int),
                     (void *) &makeLibrary,
                     "[0-1]",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        GTDB(GTDB_ID,
                "--gtdb",
                "GTDB-based database creation",
                "GTDB-based database creation",
                typeid(int),
                (void *) &gtdb,
                "[0-1]",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        VALIDATE_INPUT(VALIDATE_INPUT_ID,
                      "--validate-input",
                      "Validate format of input FASTA/FASTQ file(s)",
                      "Validate format of input FASTA/FASTQ file(s)",
                      typeid(int),
                      (void *) &validateInput,
                      "[0-1]",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        READING_FRAME(READING_FRAME_ID,
                "--reading-frame",
                "Use fixed frame (1-6). 0 for Prodigal's frame.",
                "Use fixed frame (1-6). 0 for Prodigal's frame.",
                typeid(int),
                (void *) &readingFrame,
                "^[0-6]$",
                MMseqsParameter::COMMAND_ALIGN),
        STORE_KMER_POS(STORE_KMER_POS_ID,
                "--kmer-pos",
                "Store k-mer positions in the index",
                "Store k-mer positions in the index",
                typeid(int),
                (void *) &storeKmerPos,
                "[0-1]",
                MMseqsParameter::COMMAND_PREFILTER),
        REP_GENOME_LIST(REP_GENOME_LIST_ID,
                "--rep-genomes",
                "Species representative genomes.",
                "Species representative genomes.",
                typeid(std::string),
                (void *) &repGenomeList,
                "^.*$",
                MMseqsParameter::COMMAND_ALIGN),
        NO_MASK_TAXA(NO_MASK_TAXA_ID,
                "--no-mask-taxa",
                "Comma-separated tax IDs to not mask low-complexity regions",
                "Comma-separated tax IDs to not mask low-complexity regions",
                typeid(std::string),
                (void *) &noMaskTaxa,
                "^.*$",
                MMseqsParameter::COMMAND_CLUST),
        SKIP_PRODIGAL_TAXA(SKIP_PRODIGAL_TAXA_ID,
                "--skip-prodigal-taxa",
                "Comma-separated tax IDs (clades); sequences under them skip gene prediction and are k-merized as a single whole-sequence block",
                "Comma-separated tax IDs (clades); sequences under them skip gene prediction and are k-merized as a single whole-sequence block",
                typeid(std::string),
                (void *) &skipProdigalTaxa,
                "^.*$",
                MMseqsParameter::COMMAND_ALIGN),
        GV_BINS(GV_BINS_ID,
                "--gv-bins",
                "Use prodigal-gv giant-virus/gut-phage models for viral genomes (0: off, 1: on)",
                "1: during build, gene prediction of species under the virus clade (--virus-taxid) also considers the prodigal-gv models (NCLDVs, gut phages with genetic codes 15/11). Non-viral species are unaffected. 0: stock Prodigal models only.",
                typeid(int),
                (void *) &gvBins,
                "^[0-1]{1}$",
                MMseqsParameter::COMMAND_ALIGN),
        MIN_EUK_CONTIG_LEN(MIN_EUK_CONTIG_LEN_ID,
                "--min-euk-contig-len",
                "Skip eukaryotic scaffolds shorter than this length (bp) during build (0: off)",
                "During build, skip scaffolds/contigs shorter than this length (bp) from genomes under Eukaryota (0: off). Small eukaryotic scaffolds are frequently contamination. Sequences whose header mentions 'plasmid' are exempt.",
                typeid(int),
                (void *) &minEukContigLen,
                "^[0-9]+$",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        MIN_PROK_CONTIG_LEN(MIN_PROK_CONTIG_LEN_ID,
                "--min-prok-contig-len",
                "Skip prokaryotic contigs shorter than this length (bp) during build (0: off)",
                "During build, skip scaffolds/contigs shorter than this length (bp) from prokaryotic genomes -- species NOT under Eukaryota and NOT under Viruses (0: off). Small contigs in prokaryotic assemblies are frequently contamination or low-quality fragments. Sequences whose header mentions 'plasmid' are exempt.",
                typeid(int),
                (void *) &minProkContigLen,
                "^[0-9]+$",
                MMseqsParameter::COMMAND_CLUSTLINEAR),
        PACK_INFO(PACK_INFO_ID,
                "--pack-info",
                "Pack final info index",
                "Pack final info index. Set to 0 to keep the legacy uint32 info file.",
                typeid(int),
                (void *) &packInfo,
                "[0-1]"),
        SDUST_T(SDUST_T_ID,
                "--sdust-t",
                "SDUST score threshold (used with --mask 2)",
                "SDUST score threshold for low-complexity masking; only used when --mask 2 (SDUST) is set.",
                typeid(int),
                (void *) &sdustT,
                "^[0-9]+$",
                MMseqsParameter::COMMAND_CLUST),
        SDUST_W(SDUST_W_ID,
                "--sdust-w",
                "SDUST window length (used with --mask 2)",
                "SDUST window length for low-complexity masking; only used when --mask 2 (SDUST) is set.",
                typeid(int),
                (void *) &sdustW,
                "^[0-9]+$",
                MMseqsParameter::COMMAND_CLUST),
        NEW_TAXA(NEW_TAXA_ID,
                "--new-taxa",
                "TSV file of new taxa to be added",
                "TSV file of new taxa to be added",
                typeid(std::string),
                (void *) &newTaxa,
                "^.*$"),
        TEST_RANK(TEST_RANK_ID,
                  "--test-rank",
                  ".",
                  "csv of ranks to be tested",
                  typeid(std::string),
                  (void *) &testRank,
                  "^.*$"),
        TEST_TYPE(TEST_TYPE_ID,
                  "--test-type",
                  ".",
                  "Test Type",
                  typeid(std::string),
                  (void *) &testType,
                  "^.*$"),
        READID_COL(READID_COL_ID,
                   "--readid-col",
                   "Column number of accession in classification result",
                   "Column number of accession in classification result",
                   typeid(int),
                   (void *) &readIdCol,
                   "^[0-9]+$"),
        TAXID_COL(TAXID_COL_ID,
                  "--taxid-col",
                  "Tax ID column index (1-based).",
                  "Tax ID column index (1-based).",
                  typeid(int),
                  (void *) &taxidCol,
                  "^[0-9]+$"),
        PRINT_COLUMNS(PRINT_COLUMNS_ID,
                      "--print-columns",
                      "CSV of columns to print",
                      "CSV of columns to print",
                      typeid(std::string),
                      (void *) &printColumns,
                      "^.*$"),
        CLADE_RANK(CLADE_RANK_ID,
                     "--clade-rank",
                     "Rank of clade to be tested",
                     "Rank of clade to be tested",
                     typeid(std::string),
                     (void *) &cladeRank,
                     "^.*$"),
        SKIP_SECONDARY(SKIP_SECONDARY_ID,
                          "--skip-secondary",
                          "Skip the results of already observed reads. (0: No, 1: Yes)",
                          "Skip secondary classification",
                          typeid(int),
                          (void *) &skipSecondary,
                          "[0-1]"),
        TOP_HIT_ONLY(TOP_HIT_ONLY_ID,
                          "--top-hit-only",
                          "evaluate-candidates: score only the top candidate per read (0: use all candidates, 1: top hit only)",
                          "evaluate-candidates: score only the top-scoring candidate per read instead of all candidates",
                          typeid(int),
                          (void *) &topHitOnly,
                          "^[0-1]$"),
        PRINT_MODE(PRINT_MODE_ID,
                        "--print-mode",
                       "[1] Only filtered reads [2] Both filtered and removed reads",
                       "[1] Only filtered reads [2] Both filtered and removed reads",
                       typeid(int),
                       (void *) &printMode,
                       "[1-2]"),
        SUB_DB_LIST(SUB_DB_LIST_ID,
                   "--sub-dbs",
                   "Comma-separated sub-DB names (default: all)",
                   "Comma-separated sub-DB names to select. Default: every k-mer list in the DB directory.",
                     typeid(std::string),
                        (void *) &subDbList,
                        "^.*$"),
        OUT_SUB_DB(OUT_SUB_DB_ID,
                   "--out-sub-db",
                   "Write result as a new sub-DB, keeping the source (default: in-place)",
                   "Write the re-encoded k-mer list to kmer-lists/<name>/ instead of overwriting the source, keeping the original for A/B testing.",
                     typeid(std::string),
                        (void *) &outSubDb,
                        "^.*$"),
        INFO_BEGIN(INFO_BEGIN_ID,
                "--info-begin",
                "Begin of the info to print",
                "Begin of the info to print",
                typeid(size_t),
                (void *) &infoBegin,
                "^[0-9]+$"), 
        INFO_END(INFO_END_ID,
                "--info-end",
                "End of the info to print",
                "End of the info to print",
                typeid(size_t),
                (void *) &infoEnd,
                "^[0-9]+$"),
        KMER_BEGIN(KMER_BEGIN_ID,
                "--kmer-begin",
                "First k-mer to print",
                "First k-mer to print",
                typeid(size_t),
                (void *) &kmerBegin,
                "^[0-9]+$"),
        KMER_END(KMER_END_ID,
                "--kmer-end",
                "Last k-mer to print",
                "Last k-mer to print",
                typeid(size_t),
                (void *) &kmerEnd,
                "^[0-9]+$"),
        REMOVE_UNCLASSIFIED(REMOVE_UNCLASSIFIED_ID,
                "--remove-unclassified",
                "Remove unclassified reads",
                "Remove unclassified reads",
                typeid(bool),
                (void *) &removeUnclassified,
                ""),
        EXCLUDE_TAXID(EXCLUDE_TAXID_ID,
                "--exclude-taxid",
                "Exclude taxId as well as its children",
                "Exclude taxId as well as its children",
                typeid(std::string),
                (void *) &excludeTaxid,
                "^.*$"),
        SELECT_TAXID(SELECT_TAXID_ID,
                "--select-taxid",
                "Select taxId as well as its children",
                "Select taxId as well as its children",
                typeid(std::string),
                (void *) &selectTaxid,
                "^.*$"),
        SELECT_COLUMNS(SELECT_COLUMNS_ID,
                "--select-columns",
                "Columns to print (0-based csv)",
                "Columns to print (0-based csv)",
                typeid(std::string),
                (void *) &selectColumns,
                "^.*$"),
        REPORT(REPORT_ID,
                "--report",
                "Make report of refined classification file",
                "Make report of refined classification file",
                typeid(bool),
                (void *) &report,
                ""),
        RANK(RANK_ID,
                "--rank",
                "Adjust classification to the specified rank",
                "Adjust classification to the specified rank",
                typeid(std::string),
                (void *) &rank,
                "^.*$"),
        HIGHER_RANK_FILE(HIGHER_RANK_FILE_ID,
                "--rank-file-type",
                "0: without higher rank, 1: with higher rank, 2: separate file for higher rank classification",
                "0: without higher rank, 1: with higher rank, 2: separate file for higher rank classification",
                typeid(int),
                (void *) &higherRankFile,
                "^[0-2]$"),
        ASSACC2TAXID(ASSACC2TAXID_ID,
                    "--assacc2taxid",
                    "Path to the file mapping from accession to tax ID",
                    "Path to the file mapping from accession to tax ID",
                    typeid(std::string),
                    (void *) &assacc2taxid,
                    "^.*$"),
        RANDOM_SEED(RANDOM_SEED_ID,
                    "--random-seed",
                    "Random seed for random number generation",
                    "Random seed for random number generation",
                    typeid(int),
                    (void *) &randomSeed,
                    "^[0-9]+$")
  {
    // Widen --mask beyond the mmseqs 0/1 range; done here so the mmseqs
    // submodule regex/description stay untouched across upstream syncs.
    // 3 = auto: tantan for eukaryotic species, SDUST for everything else
    // (queries cannot be domain-routed, so query masking uses SDUST).
    overrideParameterDescription(PARAM_MASK_RESIDUES,
                                 "Mask low complexity regions: 0: off, 1: tantan, 2: SDUST, 3: tantan for Eukaryota + SDUST for others",
                                 "^[0-3]{1}", 0);
    PARAM_MASK_RESIDUES.replaceCategory(MMseqsParameter::COMMAND_CLUST);
    PARAM_MASK_PROBABILTY.replaceCategory(MMseqsParameter::COMMAND_CLUST);
    // Initialize the parameters
    candidateOnly = false;
    minAdjEvenness = 0.5f;
    minEukContigLen = 0;
    minProkContigLen = 0;
    inspectMacroCov = 0;
    inspectMacroStrongCov = 0.0f;
    inspectAvgScore = 0;
    inspectUniqueRatio = 0;
    inspectUnifiedScore = 0;
    inspectAdjEvenness = 0;
    trimBreadth = 0.0f;
    uniqueBreadth = 0;
    minBreadthRatio = 0.0f;
    minUniqueTop = 0;
    minUniqueAvgScore = 0.0f;
    maxTieCredit = 0;
    minLociFrac = 0.0f;
    minUniqAdjEvenness = 0.0f;
    minUniqueBreadthRatio = 0.0f;
    minGenusUniqRatio = 0.0f;
    baitFilter = 0;
    baitScore = 0.9f;
    baitMinReads = 10;
    baitFrac = 0.5f;
    topN = 0;
    covAlpha = 0.0f;
    noiseTau = 0.2f;
    noiseInit = 0.05f;
    emMaxIter = 300;
    bestLeak = 0.2f;
    lcaRatio = 0.8f;
    deltaMax = 0.5f;
    multiBreadth = 0;
    windowRuns = 0;
    uniqGap = 0;
    inspectGenusUniqRatio = 0;
    trimRescue = 0.0f;
    uniqSoleExempt = 0.0f;
    uniqGapExempt = 0.0f;
    strongScore = 0.0f;
    minStrongLociFrac = 0.0f;
    minStrongBreadthRatio = 0.0f;
    minStrongUniqBreadthRatio = 0.0f;
    expTieBreak = 0;
    // Superkingdom taxonomy id
    bacteriaTaxId = 2;
    archaeaTaxId = 2157;

    // Build: prodigal-gv bins off by default (byte-identical legacy builds)
    gvBins = 0;


    // Classify
    seqMode = 2;
    minScore = 0;
    hammingMargin = 0;
    minSpScore = 0;
    ramUsage = defaultRamUsage();
    printLog = 0;
    matchPerKmer = 0;
    maxHdist = -1;
    minSSMatch = 0;
    tieRatio = 0;
    minScoreRatio = 0.0f;

    // Database creation
    tinfoPath = "";
    libraryPath = "";
    taxonomyPath = "";
    dbName = "";
    dbDate = "";
    splitNum = 0;
    bufferSize = 0;
    packInfo = 1;
    sdustT = 20;  // SDUST defaults (lh3/sdust)
    sdustW = 64;

    // Test parameters
    testRank = "";
    testType = "";
    printColumns = "";
    readIdCol = 0;
    taxidCol = 0;
    scoreCol = 0;
    cladeRank = "";
    skipSecondary = 0;

    // Add to library
    assembly = false;

    // Filter
    printMode = 0;

    // Sub-DB selection
    subDbList = "";
    outSubDb = "";

    // Lazy info reads

    // classified to full taxonomy
    removeUnclassified = false;
    excludeTaxid = "";
    selectTaxid = "";
    selectColumns = "";
    report = false;
    rank = "";
    higherRankFile = 0;

    buildUnirefDb.push_back(&UNIREF_XML);
    buildUnirefDb.push_back(&PARAM_THREADS);
    buildUnirefDb.push_back(&TAXONOMY_PATH);
    buildUnirefDb.push_back(&SPLIT_NUM);
    buildUnirefDb.push_back(&DB_NAME);
    buildUnirefDb.push_back(&DB_DATE);
    buildUnirefDb.push_back(&RAM_USAGE);
    buildUnirefDb.push_back(&VALIDATE_DB);

    buildUnirefTree.push_back(&UNIREF_NUMBERS);
    

    // build
    build.push_back(&PARAM_THREADS);
    build.push_back(&PARAM_MASK_PROBABILTY);
    build.push_back(&PARAM_MASK_RESIDUES);
    build.push_back(&DB_NAME);
    build.push_back(&DB_DATE);
    build.push_back(&CDS_INFO);
    build.push_back(&RAM_USAGE);
    build.push_back(&MAKE_LIBRARY);
    build.push_back(&GTDB);
    build.push_back(&VALIDATE_INPUT);
    build.push_back(&VALIDATE_DB);
    build.push_back(&SYNCMER);
    build.push_back(&SMER_LEN);
    build.push_back(&PARAM_CUSTOM_METAMER);
    build.push_back(&SPACE_MASK);
    build.push_back(&READING_FRAME);
    build.push_back(&STORE_KMER_POS);
    build.push_back(&REP_GENOME_LIST);
    build.push_back(&NO_MASK_TAXA);
    build.push_back(&SKIP_PRODIGAL_TAXA);
    build.push_back(&GV_BINS);
    build.push_back(&MIN_EUK_CONTIG_LEN);
    build.push_back(&MIN_PROK_CONTIG_LEN);
    build.push_back(&SDUST_T);
    build.push_back(&SDUST_W);

    createCommonKmerList.push_back(&PARAM_THREADS);
    createCommonKmerList.push_back(&PARAM_MASK_PROBABILTY);
    createCommonKmerList.push_back(&PARAM_MASK_RESIDUES);
    createCommonKmerList.push_back(&RAM_USAGE);
    createCommonKmerList.push_back(&SYNCMER);
    createCommonKmerList.push_back(&SMER_LEN);
    createCommonKmerList.push_back(&GTDB);
    createCommonKmerList.push_back(&CDS_INFO);
    createCommonKmerList.push_back(&KMER_FORMAT);

    // updateDB
    updateDB.push_back(&PARAM_THREADS);
    updateDB.push_back(&PARAM_MASK_PROBABILTY);
    updateDB.push_back(&PARAM_MASK_RESIDUES);
    updateDB.push_back(&DB_NAME);
    updateDB.push_back(&DB_DATE);
    updateDB.push_back(&CDS_INFO);
    updateDB.push_back(&RAM_USAGE);
    updateDB.push_back(&NEW_TAXA);
    updateDB.push_back(&MAKE_LIBRARY);
    updateDB.push_back(&GTDB);
    updateDB.push_back(&VALIDATE_INPUT);
    updateDB.push_back(&VALIDATE_DB);
    updateDB.push_back(&NO_MASK_TAXA);
    updateDB.push_back(&SKIP_PRODIGAL_TAXA);
    updateDB.push_back(&GV_BINS);
    updateDB.push_back(&MIN_EUK_CONTIG_LEN);
    updateDB.push_back(&MIN_PROK_CONTIG_LEN);

    // add-sub-db (same build options as updateDB)
    addSubDb = updateDB;

    //classify
    classify.push_back(&PARAM_THREADS);
    classify.push_back(&SEQ_MODE);
    classify.push_back(&INTERLEAVED);
    classify.push_back(&PRECISION_MODE);
    classify.push_back(&MIN_SCORE);
    classify.push_back(&MIN_SP_SCORE);
    classify.push_back(&MIN_AA_MATCH);
    classify.push_back(&MIN_AA_MATCH_EUK);
    classify.push_back(&TAXONOMY_PATH);
    classify.push_back(&PARAM_MASK_RESIDUES);
    classify.push_back(&PARAM_MASK_PROBABILTY);
    classify.push_back(&SDUST_T);
    classify.push_back(&SDUST_W);
    classify.push_back(&RAM_USAGE);
    classify.push_back(&MATCH_PER_KMER);
    classify.push_back(&TIE_RATIO);
    classify.push_back(&PRINT_LINEAGE);
    classify.push_back(&MIN_AVG_SCORE);
    classify.push_back(&VALIDATE_INPUT);
    classify.push_back(&VALIDATE_DB);
    classify.push_back(&SYNCMER);
    classify.push_back(&SMER_LEN);
    classify.push_back(&PARAM_SUB_MAT);
    // classify.push_back(&KMER_FORMAT);
    classify.push_back(&PRINT_LOG);
    classify.push_back(&PMD_KMER);
    classify.push_back(&DISABLE_TRIMMING);
    classify.push_back(&SCORE_MODE);
    classify.push_back(&MAX_E_VALUE);
    classify.push_back(&TIE_BRAKER);
    classify.push_back(&USE_ALL_MATCHES);
    classify.push_back(&MAX_HDIST);
    classify.push_back(&TOP_SPECIES);
    classify.push_back(&MAPPING_OUTPUT);
    classify.push_back(&UNCLASSIFIED);
    // classify.push_back(&PDM_KMER);
    // classify.push_back(&SCORE_MODE);
    
    classify.push_back(&DB_TOTAL_LENGTH);
    classify.push_back(&MAX_SHIFT);
    classify.push_back(&GAP_PENALTY);
    classify.push_back(&SUB_DB_LIST);

    //classify-candidates
    classifyCandidates.push_back(&PARAM_THREADS);
    classifyCandidates.push_back(&PRECISION_MODE);
    // Normally inherited from the candidate DB (recorded by create-candidates);
    // exposed to override it or to set it for pre-v3 candidate DBs.
    classifyCandidates.push_back(&SEQ_MODE);
    classifyCandidates.push_back(&MIN_AVG_SCORE);
    classifyCandidates.push_back(&MIN_SCORE);
    classifyCandidates.push_back(&MIN_SP_SCORE);
    classifyCandidates.push_back(&TIE_RATIO);
    classifyCandidates.push_back(&PRINT_LINEAGE);
    classifyCandidates.push_back(&MAX_E_VALUE);
    classifyCandidates.push_back(&TIE_BRAKER);
    classifyCandidates.push_back(&DB_TOTAL_LENGTH);
    classifyCandidates.push_back(&UNCLASSIFIED);
    classifyCandidates.push_back(&QUERY_FILE);
    // Experiment: gated "true" species win true-vs-other ties. The gate reuses
    // filter-candidates' thresholds, but nothing is removed.
    classifyCandidates.push_back(&EXP_TIEBREAK);
    classifyCandidates.push_back(&MIN_COUNT);
    classifyCandidates.push_back(&MIN_UNIQUE_RATIO);
    classifyCandidates.push_back(&UNIQ_GATE_MIN_READS);
    classifyCandidates.push_back(&MIN_BREADTH_RATIO);
    classifyCandidates.push_back(&MIN_UNIQUE_BREADTH_RATIO);
    classifyCandidates.push_back(&STRONG_SCORE);
    classifyCandidates.push_back(&MIN_STRONG_UNIQ_BREADTH_RATIO);

    // create-candidates (generates the species-candidate DB only)
    createCandidates.push_back(&PARAM_THREADS);
    createCandidates.push_back(&SEQ_MODE);
    createCandidates.push_back(&INTERLEAVED);
    createCandidates.push_back(&MIN_AA_MATCH);
    createCandidates.push_back(&MIN_AA_MATCH_EUK);
    createCandidates.push_back(&PARAM_MASK_RESIDUES);
    createCandidates.push_back(&PARAM_MASK_PROBABILTY);
    createCandidates.push_back(&SDUST_T);
    createCandidates.push_back(&SDUST_W);
    createCandidates.push_back(&RAM_USAGE);
    createCandidates.push_back(&MATCH_PER_KMER);
    createCandidates.push_back(&VALIDATE_INPUT);
    createCandidates.push_back(&VALIDATE_DB);
    createCandidates.push_back(&SYNCMER);
    createCandidates.push_back(&SMER_LEN);
    createCandidates.push_back(&PRINT_LOG);
    createCandidates.push_back(&PMD_KMER);
    createCandidates.push_back(&DISABLE_TRIMMING);
    // createCandidates.push_back(&SCORE_MODE);
    createCandidates.push_back(&MAX_E_VALUE);
    createCandidates.push_back(&USE_ALL_MATCHES);
    createCandidates.push_back(&MAX_HDIST);
    createCandidates.push_back(&TOP_SPECIES);
    createCandidates.push_back(&MIN_SCORE_RATIO);
    createCandidates.push_back(&MAX_SHIFT);
    createCandidates.push_back(&GAP_PENALTY);
    createCandidates.push_back(&SUB_DB_LIST);

    // filter-candidates (prune a species-candidate DB)
    filterCandidates.push_back(&PARAM_THREADS);
    filterCandidates.push_back(&MAX_E_VALUE);
    
    filterCandidates.push_back(&MIN_SCORE);
    filterCandidates.push_back(&MIN_COUNT);
    filterCandidates.push_back(&MIN_AVG_SCORE);
    filterCandidates.push_back(&MIN_ADJ_EVENNESS);
    filterCandidates.push_back(&MIN_BREADTH_RATIO);

    
    filterCandidates.push_back(&MIN_UNIQUE_TOP);
    filterCandidates.push_back(&MIN_UNIQUE_AVG_SCORE);
    filterCandidates.push_back(&MIN_UNIQ_ADJ_EVENNESS);    
    filterCandidates.push_back(&MIN_UNIQUE_BREADTH_RATIO);
    filterCandidates.push_back(&MIN_GENUS_UNIQ_RATIO);
    filterCandidates.push_back(&BAIT_FILTER);
    filterCandidates.push_back(&BAIT_SCORE);
    filterCandidates.push_back(&BAIT_MIN_READS);
    filterCandidates.push_back(&BAIT_FRAC);
    filterCandidates.push_back(&TOP_N);
    filterCandidates.push_back(&MIN_SCORE_RATIO);
    filterCandidates.push_back(&TRIM_BREADTH);
    filterCandidates.push_back(&TRIM_RESCUE);
    filterCandidates.push_back(&UNIQ_SOLE_EXEMPT);
    filterCandidates.push_back(&UNIQ_GAP_EXEMPT);
    filterCandidates.push_back(&STRONG_SCORE);
    filterCandidates.push_back(&MIN_STRONG_LOCI_FRAC);
    filterCandidates.push_back(&MIN_STRONG_BREADTH_RATIO);
    filterCandidates.push_back(&MIN_STRONG_UNIQ_BREADTH_RATIO);
    filterCandidates.push_back(&TAXONOMY_PATH);
    filterCandidates.push_back(&MIN_UNIQUE_RATIO);
    

    filterCandidates.push_back(&UNIQ_GATE_MIN_READS);
    filterCandidates.push_back(&MAX_TIE_CREDIT);
    filterCandidates.push_back(&MIN_LOCI_FRAC);    
    filterCandidates.push_back(&DROP_EMPTIED);
    filterCandidates.push_back(&TIE_RATIO);
    // shared with classify-candidates: keep --tie-ratio/--min-score consistent
    // across the two steps so a species that survives filtering resolves the same
    // way at classification time.
    

    // em2 (generative abundance EM over a species-candidate DB)
    em2.push_back(&PARAM_THREADS);
    em2.push_back(&TAXONOMY_PATH);
    em2.push_back(&MIN_SCORE);
    em2.push_back(&MAX_E_VALUE);
    em2.push_back(&COV_ALPHA);
    em2.push_back(&NOISE_TAU);
    em2.push_back(&NOISE_INIT);
    em2.push_back(&EM_MAX_ITER);
    em2.push_back(&BEST_LEAK);
    em2.push_back(&LCA_RATIO);
    em2.push_back(&DELTA_MAX);
    em2.push_back(&MIN_UNIQUE_TOP);
    em2.push_back(&MIN_GENUS_UNIQ_RATIO);
    em2.push_back(&TIE_RATIO);

    // view-candidates (dump a species-candidate DB to human-readable TSV)
    viewCandidates.push_back(&PARAM_THREADS);
    viewCandidates.push_back(&TAXONOMY_PATH);

    // inspect-candidates (per-species metrics from a candidate DB)
    inspectCandidates.push_back(&PARAM_THREADS);
    inspectCandidates.push_back(&TAXONOMY_PATH);
    // same tie margin as classify-candidates / filter-candidates so credited
    // read sets match what those commands would compute
    inspectCandidates.push_back(&TIE_RATIO);
    inspectCandidates.push_back(&MACRO_COV);
    inspectCandidates.push_back(&MACRO_STRONG_COV);
    inspectCandidates.push_back(&MULTI_BREADTH);
    inspectCandidates.push_back(&WINDOW_RUNS);
    inspectCandidates.push_back(&UNIQ_GAP);
    inspectCandidates.push_back(&GENUS_UNIQ_RATIO);
    inspectCandidates.push_back(&UNIFIED_SCORE);
    inspectCandidates.push_back(&UNIQUE_BREADTH);
    inspectCandidates.push_back(&ADJ_EVENNESS);
    inspectCandidates.push_back(&MAX_TIE_CREDIT);
    inspectCandidates.push_back(&TRIM_BREADTH);
    inspectCandidates.push_back(&AVG_SCORE);
    inspectCandidates.push_back(&UNIQUE_RATIO);

    // extract-unique-candidates (subset uniquely mapped to a species)
    extractUniqueCandidates.push_back(&PARAM_THREADS);
    extractUniqueCandidates.push_back(&TAXONOMY_PATH);
    extractUniqueCandidates.push_back(&TARGET_TAX_ID);
    extractUniqueCandidates.push_back(&TIE_RATIO);
    extractUniqueCandidates.push_back(&MIN_SCORE);

    assignUniref.push_back(&PARAM_THREADS);
    assignUniref.push_back(&RAM_USAGE);
    assignUniref.push_back(&MATCH_PER_KMER);
    assignUniref.push_back(&VALIDATE_INPUT);


    // extract
    extract.push_back(&TAXONOMY_PATH);
    extract.push_back(&SEQ_MODE);
    extract.push_back(&INTERLEAVED);
    extract.push_back(&TARGET_TAX_ID);
    extract.push_back(&EXCLUDE_TAXID);
    extract.push_back(&EXTRACT_MODE);
    extract.push_back(&PARAM_OUTDIR);

    //groupGeneration
    groupGeneration.push_back(&PARAM_THREADS);
    groupGeneration.push_back(&SEQ_MODE);
    groupGeneration.push_back(&RAM_USAGE);
    groupGeneration.push_back(&MATCH_PER_KMER);
    groupGeneration.push_back(&PARAM_MASK_RESIDUES);
    groupGeneration.push_back(&PARAM_MASK_PROBABILTY);
    groupGeneration.push_back(&VALIDATE_INPUT);
    groupGeneration.push_back(&SYNCMER);
    groupGeneration.push_back(&SMER_LEN);
    groupGeneration.push_back(&MIN_EDGE_WEIGHT);
    groupGeneration.push_back(&NEIGHBOR_KMERS);
    groupGeneration.push_back(&PRINT_LOG);
    groupGeneration.push_back(&PARAM_MAJORITY);
    groupGeneration.push_back(&MIN_VOTE_SCORE);
    groupGeneration.push_back(&SCORE_COL);
    groupGeneration.push_back(&WEIGHT_MODE);
 

    //updateTargetDB
    exclusiontest_hiv.push_back(&TEST_RANK);

    // grade
    grade.push_back(&TEST_RANK);
    grade.push_back(&TEST_TYPE);
    grade.push_back(&PARAM_THREADS);
    grade.push_back(&READID_COL);
    grade.push_back(&TAXID_COL);
    grade.push_back(&PARAM_V);
    grade.push_back(&SCORE_COL);
    grade.push_back(&PRINT_COLUMNS);
    grade.push_back(&CLADE_RANK);
    grade.push_back(&SKIP_SECONDARY);
    grade.push_back(&TOP_HIT_ONLY);

    // Apply thresholds
    applyThreshold.push_back(&MIN_SP_SCORE);
    applyThreshold.push_back(&MIN_SCORE);

    // Binning to report
    binning2report.push_back(&READID_COL);
    binning2report.push_back(&TAXID_COL);

    // add to library
    addToLibrary.push_back(&IS_ASSEMBLY);
    addToLibrary.push_back(&TAXONOMY_PATH);
    addToLibrary.push_back(&LIBRARY_PATH);

    // db report
    databaseReport.push_back(&TAXONOMY_PATH);
    databaseReport.push_back(&SUB_DB_LIST);

    // printInfo
    printInfo.push_back(&INFO_BEGIN);
    printInfo.push_back(&INFO_END);
    printInfo.push_back(&PARAM_THREADS);

    // expand_diffidx
    expand_diffidx.push_back(&KMER_BEGIN);
    expand_diffidx.push_back(&KMER_END);
    expand_diffidx.push_back(&PARAM_THREADS);

    // reformat-db
    reformatDb.push_back(&PARAM_THREADS);
    reformatDb.push_back(&SUB_DB_LIST);
    reformatDb.push_back(&OUT_SUB_DB);

    query2reference.push_back(&TEST_RANK);

    classifiedRefiner.push_back(&REMOVE_UNCLASSIFIED);
    classifiedRefiner.push_back(&EXCLUDE_TAXID);
    classifiedRefiner.push_back(&SELECT_TAXID);
    classifiedRefiner.push_back(&SELECT_COLUMNS);
    classifiedRefiner.push_back(&REPORT);
    classifiedRefiner.push_back(&RANK);
    classifiedRefiner.push_back(&HIGHER_RANK_FILE);
    classifiedRefiner.push_back(&PARAM_THREADS);
    classifiedRefiner.push_back(&MIN_SCORE);
    classifiedRefiner.push_back(&MAX_E_VALUE);
    classifiedRefiner.push_back(&PRINT_LINEAGE);
    classifiedRefiner.push_back(&TAXONOMY_PATH);

    refineReport.push_back(&MIN_AVG_SCORE);
    refineReport.push_back(&MIN_CLADE_COUNT);
    refineReport.push_back(&MIN_CLADE_PROPORTION);
    refineReport.push_back(&PRINT_FILTERED_RESULTS);
    refineReport.push_back(&EXCLUDE_TAXID);
    refineReport.push_back(&MIN_SCORE);
    refineReport.push_back(&MAX_E_VALUE);

    makeBenchmarkSet.push_back(&RANDOM_SEED);
    makeBenchmarkSet.push_back(&ASSACC2TAXID);
    makeBenchmarkSet.push_back(&TEST_TYPE);

    mergeAssemblyFiles.push_back(&DB_NAME);

    createTaxDb.push_back(&GTDB);

    accession2taxid.push_back(&GTDB);
}

void LocalParameters::printParameters(const std::string &module, int argc, const char* pargv[],
                                 const std::vector<MMseqsParameter*> &par){
    if (Debug::debugLevel < Debug::INFO) {
        return;
    }

    Debug(Debug::INFO) << module << " ";
    for (int i = 0; i < argc; i++) {
        // don't expose users to the interal b64 masking of whitespace characters
        if (strncmp("b64:", pargv[i], 4) == 0) {
            Debug(Debug::INFO) << "'" << base64_decode(pargv[i] + 4, strlen(pargv[i]) - 4) << "' ";
        } else {
            Debug(Debug::INFO) << pargv[i] << " ";
        }
    }
    Debug(Debug::INFO) << "\n\n";

    if (CommandCaller::getCallDepth() > 0) {
        return;
    }

    size_t maxWidth = 0;
    for(size_t i = 0; i < par.size(); i++) {
        maxWidth = std::max(strlen(par[i]->display), maxWidth);
    }

    std::stringstream ss;
    ss << std::boolalpha;

    ss << std::setw(maxWidth) << std::left  << "Metabuli Version (commit):" << "\t" << version << "\n";

    for (size_t i = 0; i < par.size(); i++) {
        if (par[i]->category & MMseqsParameter::COMMAND_HIDDEN) {
            continue;
        }
        ss << std::setw(maxWidth) << std::left << par[i]->display << "\t";
        if (typeid(int) == par[i]->type ) {
            ss << *((int *)par[i]->value);
        } else if(typeid(size_t) == par[i]->type ){
            ss << *((size_t *)par[i]->value);
        } else if(typeid(ByteParser) == par[i]->type) {
            ss << ByteParser::format(*((size_t *)par[i]->value), 'a', 'h');
        } else if(PARAM_SUB_MAT.uniqid == par[i]->uniqid || PARAM_SEED_SUB_MAT.uniqid == par[i]->uniqid) {
            MultiParam<NuclAA<std::string>>* param = ((MultiParam<NuclAA<std::string>>*) par[i]->value);
            MultiParam<NuclAA<std::string>> tmpPar(NuclAA<std::string>(
                BaseMatrix::unserializeName(param->values.aminoacid().c_str()),
                BaseMatrix::unserializeName(param->values.nucleotide().c_str())
            ));
            ss << MultiParam<NuclAA<std::string>>::format(tmpPar);
        } else if(typeid(MultiParam<NuclAA<std::string>>) == par[i]->type) {
            ss << MultiParam<NuclAA<std::string>>::format(*((MultiParam<NuclAA<std::string>> *)par[i]->value));
        } else if(typeid(MultiParam<NuclAA<int>>) == par[i]->type) {
            ss << MultiParam<NuclAA<int>>::format(*((MultiParam<NuclAA<int>> *)par[i]->value));
        } else if(typeid(MultiParam<NuclAA<float>>) == par[i]->type) {
            ss << MultiParam<NuclAA<float>>::format(*((MultiParam<NuclAA<float>> *)par[i]->value));
        } else if(typeid(MultiParam<SeqProf<int>>) == par[i]->type) {
            ss << MultiParam<SeqProf<int>>::format(*((MultiParam<SeqProf<int>> *)par[i]->value));
        } else if(typeid(MultiParam<PseudoCounts>) == par[i]->type) {
            ss << MultiParam<PseudoCounts>::format(*((MultiParam<PseudoCounts> *)par[i]->value));
        } else if(typeid(float) == par[i]->type) {
            ss << *((float *)par[i]->value);
        } else if(typeid(double) == par[i]->type) {
            ss << *((double *)par[i]->value);
        } else if(typeid(std::string) == par[i]->type) {
            ss << *((std::string *) par[i]->value);
        } else if (typeid(bool) == par[i]->type) {
            ss << *((bool *)par[i]->value);
        }
        ss << "\n";
    }

    Debug(Debug::INFO) << ss.str() << "\n";
}


void LocalParameters::printUsageMessage(const Command& command, const unsigned int outputFlag, const char* extraText) {
    const std::vector<MMseqsParameter*>& parameters = *command.params;
    std::ostringstream ss;
    ss << "usage: " << binary_name << " " << command.cmd << " " << command.usage << (parameters.size() > 0 ? " [options]" : "") << "\n";
    if (extraText != NULL) {
        ss << extraText;
    }
    if (outputFlag == 0xFFFFFFFF) {
        ss << " By " << command.author << "\n";
    }
    ss << "options:\n";

    // Metabuli group titles; the bits reuse mmseqs category constants that
    // Metabuli does not use otherwise. Parameters without an explicit group
    // keep the default COMMAND_MISC and appear under "misc".
    struct {
        const char* title;
        unsigned int category;
    } categories[] = {
            {"k-mer/index",     MMseqsParameter::COMMAND_PREFILTER},
            {"gene prediction", MMseqsParameter::COMMAND_ALIGN},
            {"masking",         MMseqsParameter::COMMAND_CLUST},
            {"input/output",    MMseqsParameter::COMMAND_CLUSTLINEAR},
            {"misc",            MMseqsParameter::COMMAND_MISC},
            {"common",          MMseqsParameter::COMMAND_COMMON},
            {"expert",          MMseqsParameter::COMMAND_EXPERT}
    };
    const size_t categoryCount = sizeof(categories) / sizeof(categories[0]);

    const bool printExpert = MMseqsParameter::COMMAND_EXPERT & outputFlag;
    size_t maxParamWidth = 0;
    for (size_t i = 0; i < categoryCount; ++i) {
        for (size_t j = 0; j < parameters.size(); j++) {
            const MMseqsParameter *par = parameters[j];
            bool isExpert = (par->category & MMseqsParameter::COMMAND_EXPERT);
            if (par->category & categories[i].category && (printExpert || isExpert == false)) {
                maxParamWidth = std::max(strlen(parameters[j]->name), maxParamWidth);
            }
        }
    }
    maxParamWidth += 6;
    std::map<int, bool> alreadyPrintMap;
    ss << std::setprecision(3) << std::fixed;
    std::string paramString;
    paramString.reserve(100);
    bool hasExpert = false;
    for (size_t i = 0; i < categoryCount; ++i) {
        bool categoryFound = false;
        for (size_t j = 0; j < parameters.size(); j++) {
            const MMseqsParameter * par = parameters[j];
            bool isExpert = (par->category & MMseqsParameter::COMMAND_EXPERT);
            bool alreadyPrint = alreadyPrintMap[par->uniqid];
            if (par->category & categories[i].category && (printExpert || isExpert == false ) && alreadyPrint == false ) {
                categoryFound = true;
                break;
            }
        }
        if (categoryFound) {
            // Group title on every usage print, not only the full help.
            paramString.clear();
            paramString.append(categories[i].title).append(":");
            ss << paramString << std::string(maxParamWidth < paramString.size()? 1 : maxParamWidth - paramString.size(), ' ');
            ss << std::endl;
            for (size_t j = 0; j < parameters.size(); j++) {
                paramString.clear();
                const MMseqsParameter * par = parameters[j];
                bool isExpert = (par->category & MMseqsParameter::COMMAND_EXPERT);
                hasExpert |= isExpert;
                bool alreadyPrint = alreadyPrintMap[par->uniqid];
                if (par->category & categories[i].category && (printExpert || isExpert == false) && alreadyPrint == false ) {
                    paramString.append(par->name);
                    std::string valueString;
                    if (par->type == typeid(int)) {
                        paramString.append(" INT");
                        valueString = SSTR(*(int *) par->value);
                    } else if (par->type == typeid(size_t)) {
                        paramString.append(" INT");
                        valueString = SSTR(*(size_t *) par->value);
                    } else if (par->type == typeid(float)) {
                        paramString.append(" FLOAT");
                        valueString = SSTR(*(float *) par->value);
                    } else if (par->type == typeid(double)) {
                        paramString.append(" DOUBLE");
                        valueString = SSTR(*(double *) par->value);
                    } else if (par->type == typeid(ByteParser)) {
                        paramString.append(" BYTE");
                        valueString = ByteParser::format(*((size_t *) par->value), 'a', 'h');
                    } else if (par->type == typeid(bool)) {
                        paramString.append(" BOOL");
                        valueString = SSTR(*(bool *)par->value);
                    } else if (par->type == typeid(std::string)) {
                        paramString.append(" STR");
                        valueString = *((std::string *) par->value);
                    }
                    ss << " " << paramString << std::string(maxParamWidth < paramString.size()? 1 : maxParamWidth - paramString.size(), ' ');
                    ss << " ";
                    const char* description = par->description;
                    while (description != NULL && *description != '\0') {
                        ss.put(*description);
                        if (*description == '\n') {
                            ss << std::string(maxParamWidth + 2, ' ');
                        }
                        description++;
                    }
                    ss << " [" << valueString << "]";
                    ss << std::endl;
                    alreadyPrintMap[par->uniqid] = true;
                }
            }
            ss << std::endl; // blank line between groups
        }
    }

    if (command.examples) {
        ss << "\nexamples:\n ";
        const char *data = command.examples;
        while (*data != '\0') {
            ss.put(*data);
            if (*data == '\n') {
                ss.put(' ');
            }
            data++;
        }
        if (*(data - 1) != '\n') {
            ss.put('\n');
        }
    }
    if (command.citations > 0) {
        ss << "\nreferences:\n";
        for (unsigned int pos = 0; pos != sizeof(command.citations) * CHAR_BIT; ++pos) {
            unsigned int citation = 1U << pos;
            if (command.citations & citation && citations.find(citation) != citations.end()) {
                ss << " - " << citations.at(citation) << "\n";
            }
        }
    }
    if (printExpert == false && hasExpert) {
        ss << "\n" << "Show an extended list of options by calling '" << binary_name << " " << command.cmd << " -h'.\n";
    }
    Debug(Debug::INFO) << ss.str();
}

void LocalParameters::parseParameters(int argc, const char *pargv[], const Command &command, bool printPar, int parseFlags,
                                 int outputFlags) {
    filenames.clear();
    std::vector<MMseqsParameter*> & par = *command.params;

    bool canHandleHelp = false;
    for (size_t parIdx = 0; parIdx < par.size(); parIdx++) {
        if (par[parIdx]->uniqid == PARAM_HELP_ID || par[parIdx]->uniqid == PARAM_HELP_LONG_ID) {
            canHandleHelp = true;
        }
    }

    size_t parametersFound = 0;
    for (int argIdx = 0; argIdx < argc; argIdx++) {
        // it is a parameter if it starts with - or --
        const bool longParameter = (pargv[argIdx][0] == '-' && pargv[argIdx][1] == '-');
        if (longParameter || (pargv[argIdx][0] == '-')) {
            if ((parseFlags & PARSE_REST) && longParameter && pargv[argIdx][2] == '\0') {
                restArgv = pargv + argIdx + 1;
                restArgc = argc - (argIdx + 1);
                break;
            }
            std::string parameter(pargv[argIdx]);
            if (canHandleHelp == false && (parameter.compare("-h") == 0 || parameter.compare("--help") == 0)) {
                printUsageMessage(command, 0xFFFFFFFF);
                EXIT(EXIT_SUCCESS);
            }

            bool hasUnrecognizedParameter = true;
            for (size_t parIdx = 0; parIdx < par.size(); parIdx++) {
                if(parameter.compare(par[parIdx]->name) == 0) {
                    if (typeid(bool) != par[parIdx]->type && argIdx + 1 == argc) {
                        printUsageMessage(command, outputFlags);
                        Debug(Debug::ERROR) << "Missing argument " << par[parIdx]->name << "\n";
                        EXIT(EXIT_FAILURE);
                    }

                    if (par[parIdx]->wasSet) {
                        printUsageMessage(command, outputFlags);
                        Debug(Debug::ERROR) << "Duplicate parameter " << par[parIdx]->name << "\n";
                        EXIT(EXIT_FAILURE);
                    }

                    if (typeid(int) == par[parIdx]->type) {
                        regex_t regex;
                        compileRegex(&regex, par[parIdx]->regex);
                        int nomatch = regexec(&regex, pargv[argIdx+1], 0, NULL, 0);
                        regfree(&regex);
                        // if no match found or two matches found (we want exactly one match)
                        if (nomatch){
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in argument " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        }else{
                            *((int *) par[parIdx]->value) = atoi(pargv[argIdx+1]);
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    } else if (typeid(size_t) == par[parIdx]->type) {
                        regex_t regex;
                        compileRegex(&regex, par[parIdx]->regex);
                        int nomatch = regexec(&regex, pargv[argIdx+1], 0, NULL, 0);
                        regfree(&regex);
                        // if no match found or two matches found (we want exactly one match)
                        if (nomatch){
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in argument " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        }else{
                            *((size_t *) par[parIdx]->value) = strtoull(pargv[argIdx+1], nullptr, 10); //atoi(pargv[argIdx+1]);
                            // std::cout << "Value: " << *((size_t *) par[parIdx]->value) << std::endl;
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    } else if (typeid(ByteParser) == par[parIdx]->type) {
                        regex_t regex;
                        compileRegex(&regex, par[parIdx]->regex);
                        int nomatch = regexec(&regex, pargv[argIdx+1], 0, NULL, 0);
                        regfree(&regex);

                        // if no match found or two matches found (we want exactly one match)
                        if (nomatch){
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in argument regex " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        } else {
                            size_t value = ByteParser::parse(pargv[argIdx+1]);
                            if (value == ByteParser::INVALID_SIZE) {
                                printUsageMessage(command, 0xFFFFFFFF);
                                Debug(Debug::ERROR) << "Error in value parsing " << par[parIdx]->name << "\n";
                                EXIT(EXIT_FAILURE);
                            } else {
                                *((size_t *) par[parIdx]->value) = value;
                                par[parIdx]->wasSet = true;
                            }
                        }
                        argIdx++;
                    } else if (typeid(MultiParam<NuclAA<std::string>>) == par[parIdx]->type) {
                        std::string val(pargv[argIdx+1]);
                        if (Util::startWith("b64:", val)) {
                            val = base64_decode(val.c_str() + 4, val.size() - 4);
                        }
                        NuclAA<std::string> value = MultiParam<NuclAA<std::string>>(val.c_str()).values;
                        if (value.first == "INVALID" || value.second == "INVALID") {
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in value parsing " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        } else {
                            *((MultiParam<NuclAA<std::string>> *) par[parIdx]->value) = value;
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    }else if (typeid(MultiParam<NuclAA<int>>) == par[parIdx]->type) {
                        NuclAA<int> value = MultiParam<NuclAA<int>>(pargv[argIdx+1]).values;
                        if (value.first == INT_MAX || value.second == INT_MAX) {
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in value parsing " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        } else {
                            *((MultiParam<NuclAA<int>> *) par[parIdx]->value) = value;
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    }else if (typeid(MultiParam<NuclAA<float>>) == par[parIdx]->type) {
                        NuclAA<float> value = MultiParam<NuclAA<float>>(pargv[argIdx + 1]).values;
                        if (value.first == FLT_MAX || value.second == FLT_MAX) {
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in value parsing " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        } else {
                            *((MultiParam<NuclAA<float>> *) par[parIdx]->value) = value;
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    }else if (typeid(MultiParam<SeqProf<int>>) == par[parIdx]->type) {
                        SeqProf<int> value = MultiParam<SeqProf<int>>(pargv[argIdx+1]).values;
                        *((MultiParam<SeqProf<int>> *) par[parIdx]->value) = value;
                        par[parIdx]->wasSet = true;
                        argIdx++;
                    }else if (typeid(MultiParam<PseudoCounts>) == par[parIdx]->type) {
                        PseudoCounts value = MultiParam<PseudoCounts>(pargv[argIdx + 1]).values;
                        if (value.first == FLT_MAX || value.second == FLT_MAX) {
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in value parsing " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        } else {
                            *((MultiParam<PseudoCounts> *) par[parIdx]->value) = value;
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    }else if (typeid(float) == par[parIdx]->type) {
                        regex_t regex;
                        compileRegex(&regex, par[parIdx]->regex);
                        int nomatch = regexec(&regex, pargv[argIdx+1], 0, NULL, 0);
                        regfree(&regex);
                        if (nomatch){
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in argument " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        }else{
                            double input = strtod(pargv[argIdx+1], NULL);
                            *((float *) par[parIdx]->value) = static_cast<float>(input);
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    } else if (typeid(double) == par[parIdx]->type) {
                        regex_t regex;
                        compileRegex(&regex, par[parIdx]->regex);
                        int nomatch = regexec(&regex, pargv[argIdx+1], 0, NULL, 0);
                        regfree(&regex);
                        if (nomatch){
                            printUsageMessage(command, 0xFFFFFFFF);
                            Debug(Debug::ERROR) << "Error in argument " << par[parIdx]->name << "\n";
                            EXIT(EXIT_FAILURE);
                        }else{
                            *((double *) par[parIdx]->value) = strtod(pargv[argIdx+1], NULL);
                            par[parIdx]->wasSet = true;
                        }
                        argIdx++;
                    } else if (typeid(std::string) == par[parIdx]->type) {
                        std::string val(pargv[argIdx+1]);
                        if (Util::startWith("b64:", val)) {
                            val = base64_decode(val.c_str() + 4, val.size() - 4);
                        }
                        std::string* currVal = (std::string*)par[parIdx]->value;
                        currVal->assign(val);
                        par[parIdx]->wasSet = true;
                        argIdx++;
                    } else if (typeid(bool) == par[parIdx]->type) {
                        bool *value = (bool *) par[parIdx]->value;
                        if (argIdx + 1 == argc || pargv[argIdx+1][0] == '-') {
                            *value = !*value;
                        } else {
                            *value = parseBool(pargv[argIdx+1]);
                            argIdx++;
                        }
                        par[parIdx]->wasSet = true;
                    } else {
                        Debug(Debug::ERROR) << "Wrong parameter type in parseParameters. Please inform the developers\n";
                        EXIT(EXIT_FAILURE);
                    }

                    hasUnrecognizedParameter = false;
                    continue;
                }
            }

            if (hasUnrecognizedParameter) {
                printUsageMessage(command, 0xFFFFFFFF);

                // Suggest some parameter that the user might have meant
                std::vector<MMseqsParameter *>::const_iterator index = par.end();
                int maxDistance = 0;
                for (std::vector<MMseqsParameter *>::const_iterator it = par.begin(); it != par.end(); ++it) {
                    int distance = DistanceCalculator::localLevenshteinDistance(parameter, (*it)->name);
                    if (distance > maxDistance) {
                        maxDistance = distance;
                        index = it;
                    }
                }

                Debug(Debug::ERROR) << "Unrecognized parameter \"" << parameter << "\"";
                if (index != par.end()) {
                    Debug(Debug::ERROR) << ". Did you mean \"" << (*index)->name << "\" (" << (*index)->display << ")?\n";
                } else {
                    Debug(Debug::ERROR) << "\n";
                }

                EXIT(EXIT_FAILURE);
            }

            parametersFound++;
        } else {
            // parameter is actually a filename
#ifdef __CYGWIN__
            // normalize windows paths to cygwin unix paths
            const char *path = pargv[argIdx];
            ssize_t size = cygwin_conv_path(CCP_WIN_A_TO_POSIX | CCP_RELATIVE, path, NULL, 0);
            if (size < 0) {
                Debug(Debug::ERROR) << "Could not convert cygwin path!\n";
                EXIT(EXIT_FAILURE);
            } else {
                char *posix = new char[size];
                if (cygwin_conv_path(CCP_WIN_A_TO_POSIX | CCP_RELATIVE, path, posix, size)) {
                    Debug(Debug::ERROR) << "Could not convert cygwin path!\n";
                    EXIT(EXIT_FAILURE);
                }
                filenames.emplace_back(posix);
                delete posix;
            }
#else
            filenames.emplace_back(pargv[argIdx]);
#endif
        }
    }

    if (MMseqsMPI::isMaster()) {
        Debug::setDebugLevel(verbosity);
    }

#ifdef OPENMP
    omp_set_num_threads(threads);
#endif
#ifndef OPENMP
    threads = 1;
#endif


    bool ignorePathCountChecks = command.databases.empty() == false && command.databases[0].specialType & DbType::ZERO_OR_ALL && filenames.size() == 0;
    const size_t MAX_DB_PARAMETER = 6;
    if (ignorePathCountChecks == false && command.databases.size() > MAX_DB_PARAMETER) {
        Debug(Debug::ERROR) << "Use argv if you need more than " << MAX_DB_PARAMETER << " db parameters" << "\n";
        EXIT(EXIT_FAILURE);
    }

    if (ignorePathCountChecks == false && filenames.size() < command.databases.size()){
        printUsageMessage(command, outputFlags);
        Debug(Debug::ERROR) << "Not enough input paths provided. ";
        if (command.databases.size() == 1) {
            Debug(Debug::ERROR) << "1 path is required.\n";
        } else {
            Debug(Debug::ERROR) << command.databases.size() << " paths are required.\n";
        }
        EXIT(EXIT_FAILURE);
    }

    bool isVar = false;
    bool isStartVar = false;
    bool isMiddleVar = false;
    bool isEndVar = false;
    if(command.databases.empty() == false && command.databases[0].validator != NULL) {
        if (command.databases.size() >= 2) {
            for(size_t i = 0; i < command.databases.size();i++){
                if(i == 0){
                    isStartVar |= (command.databases[i].specialType & DbType::VARIADIC);
                } else if(i == command.databases.size() - 1){
                    isEndVar |= (command.databases[i].specialType & DbType::VARIADIC);
                } else {
                    isMiddleVar |= (command.databases[i].specialType & DbType::VARIADIC);
                }

            }
            isVar = isStartVar | isMiddleVar | isEndVar;
        }
        if (ignorePathCountChecks == false && isVar == false && filenames.size() > command.databases.size()) {
            printUsageMessage(command, outputFlags);
            Debug(Debug::ERROR) << "Too many input paths provided. Only " << SSTR(command.databases.size()) << " are allowed\n";
            EXIT(EXIT_FAILURE);
        }
    }
    switch (std::min(filenames.size(), MAX_DB_PARAMETER)) {
        case 6:
            db6 = filenames[5];
            db6Index = db6;
            db6Index.append(".index");
            db6dbtype = db6;
            db6dbtype.append(".dbtype");
            hdr6 = db6;
            hdr6.append("_h");
            hdr6Index = hdr6;
            hdr6Index.append(".index");
            hdr6dbtype = hdr6;
            hdr6dbtype.append(".dbtype");
            // FALLTHROUGH
        case 5:
            db5 = filenames[4];
            db5Index = db5;
            db5Index.append(".index");
            db5dbtype = db5;
            db5dbtype.append(".dbtype");
            hdr5 = db5;
            hdr5.append("_h");
            hdr5Index = hdr5;
            hdr5Index.append(".index");
            hdr5dbtype = hdr5;
            hdr5dbtype.append(".dbtype");
            // FALLTHROUGH
        case 4:
            db4 = filenames[3];
            db4Index = db4;
            db4Index.append(".index");
            db4dbtype = db4;
            db4dbtype.append(".dbtype");
            hdr4 = db4;
            hdr4.append("_h");
            hdr4Index = hdr4;
            hdr4Index.append(".index");
            hdr4dbtype = hdr4;
            hdr4dbtype.append(".dbtype");
            // FALLTHROUGH
        case 3:
            db3 = filenames[2];
            db3Index = db3;
            db3Index.append(".index");
            db3dbtype = db3;
            db3dbtype.append(".dbtype");
            hdr3 = db3;
            hdr3.append("_h");
            hdr3Index = hdr3;
            hdr3Index.append(".index");
            hdr3dbtype = hdr3;
            hdr3dbtype.append(".dbtype");
            // FALLTHROUGH
        case 2:
            db2 = filenames[1];
            db2Index = db2;
            db2Index.append(".index");
            db2dbtype = db2;
            db2dbtype.append(".dbtype");
            hdr2 = db2;
            hdr2.append("_h");
            hdr2Index = hdr2;
            hdr2Index.append(".index");
            hdr2dbtype = hdr2;
            hdr2dbtype.append(".dbtype");
            // FALLTHROUGH
        case 1:
            db1 = filenames[0];
            db1Index = db1;
            db1Index.append(".index");
            db1dbtype = db1;
            db1dbtype.append(".dbtype");
            hdr1 = db1;
            hdr1.append("_h");
            hdr1Index = hdr1;
            hdr1Index.append(".index");
            hdr1dbtype = hdr1;
            hdr1dbtype.append(".dbtype");
            break;
        default:
            // Do not abort execution if we expect a variable amount of parameters
            if (parseFlags & PARSE_VARIADIC)
                break;
            // FALLTHROUGH
        case 0:
            if (parseFlags & PARSE_ALLOW_EMPTY)
                break;
            printUsageMessage(command, outputFlags);
            printParameters(command.cmd, argc, pargv, par);
            Debug(Debug::ERROR) << "Unrecognized parameters!" << "\n";
            EXIT(EXIT_FAILURE);
    }

    initMatrices();

    if (ignorePathCountChecks == false) {
        checkIfDatabaseIsValid(command, argc, pargv, isStartVar, isMiddleVar, isEndVar);
    }

    if (printPar == true) {
        printParameters(command.cmd, argc, pargv, par);
    }
}
