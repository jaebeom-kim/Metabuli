#include "Classifier.h"
#include "Command.h"
#include "FileUtil.h"
#include "LocalParameters.h"
#include "validateDatabase.h"

void setClassifyDefaults(LocalParameters &par);

int classifyCandidates(int argc, const char **argv, const Command& command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    setClassifyDefaults(par);
    // Fallback only: the candidate DB records the --seq-mode it was created with
    // (format v3+) and assignTaxonomyFromCandidateDB adopts it. This default is
    // used for pre-v3 candidate DBs, and an explicit --seq-mode overrides both.
    par.seqMode = 1;
    par.storeKmerPos = 0;
    par.topSpecies = 0;
    par.mappingOutput = "";
    // --exp-tiebreak gate defaults (parity with filter-candidates)
    par.minCount = 0;
    par.minUniqueRatio = 0.0f;
    par.uniqGateMinReads = 10;
    par.minUniqueBreadthRatio = 0.0f;
    par.strongScore = 0.0f;
    par.minStrongUniqBreadthRatio = 0.0f;
    setCpuThreadDefault(par); // default threads = available CPUs (pre-parse so --threads overrides)
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_ALLOW_EMPTY, 0);

    const std::string &candidateDb = par.filenames[0];
    const std::string &dbDir = par.filenames[1];
    const std::string &outDir = par.filenames[2];

    if (!FileUtil::fileExists(candidateDb.c_str())) {
        std::cout << "Error: " << candidateDb << " is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::fileExists((candidateDb + ".index").c_str())) {
        std::cout << "Error: " << candidateDb + ".index" << " is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::directoryExists(outDir.c_str())) {
        FileUtil::makeDir(outDir.c_str());
    }

    // --unclassified needs the original reads, which the candidate DB does not store.
    if (par.unclassified) {
        if (par.queryFile.empty()) {
            std::cout << "Error: --unclassified requires --query-file for classify-candidates "
                      << "(the original FASTA/Q read file(s) used to build the candidate DB; "
                      << "comma-separate two files for paired-end)." << std::endl;
            return 1;
        }
        for (const std::string &queryFile : Util::split(par.queryFile, ",")) {
            if (!FileUtil::fileExists(queryFile.c_str())) {
                std::cout << "Error: query file " << queryFile << " (from --query-file) is not found." << std::endl;
                return 1;
            }
        }
    }

    if (par.validateDb) {
        if (validateDatabase(dbDir) != 0) {
            std::cout << "Error: Database validation failed." << std::endl;
            return 1;
        }
    } else {
        if (!FileUtil::directoryExists(dbDir.c_str())) {
            std::cout << "Error: " << dbDir << " is not found." << std::endl;
            return 1;
        }

        const std::string taxonomyDb = dbDir + "/taxonomyDB";
        const std::string taxonomyDir = dbDir + "/taxonomy";
        if (!FileUtil::fileExists(taxonomyDb.c_str())
            && par.taxonomyPath.empty()
            && !FileUtil::fileExists((taxonomyDir + "/merged.dmp").c_str())) {
            std::cout << "Error: taxonomy files are not found." << std::endl;
            std::cout << "       One of the followings should be provided:" << std::endl;
            std::cout << "       1. File: " << taxonomyDb << std::endl;
            std::cout << "       2. Dir : " << taxonomyDir << std::endl;
            std::cout << "       3. Specify --taxonomy-path" << std::endl;
            return 1;
        }
    }

#ifdef OPENMP
    omp_set_num_threads(par.threads);
#endif

    Classifier classifier(par, true /* candidateMode: no k-mer search machinery */);
    return classifier.classifyCandidates(candidateDb) ? 0 : 1;
}
