#include "LocalParameters.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "common.h"
#include "CoverageMetrics.h"
#include "CandidateDBReader.h"
#include "Reporter.h"
#include "TaxonomyWrapper.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef OPENMP
#include <omp.h>
#endif

// em2: generative abundance EM over a species-candidate DB, designed around
// three failure modes of score-weighted EM observed on the sample0 benchmark:
//
//  1. A fixed score weight lets a small score gap beat any abundance ratio, so
//     a slightly diverged true strain loses its reads to a 1.0-scoring shadow.
//     Here the score is an OBSERVATION: each species carries a learned typical
//     divergence delta_s, and a read is judged by how well its score fits that
//     species' usual identity (truncated Laplace around 1 - delta_s with a
//     per-species learned spread). Consistency is evidence; absolute height
//     is not. When two species fit a read equally well, abundance decides.
//     Forgiving divergence entirely, however, lets a large species' learned
//     spread swallow its smaller sisters' reads (their inter-species distance
//     matches its own strain distance), so a BOUNDED dominance factor remains:
//     a candidate outscored beyond the tie margin pays --best-leak (the
//     reference-gap leak probability). Being constant, it cannot reproduce the
//     exponential score-weight pathology.
//
//  2. Junk reads (bait, conserved noise) are mostly single-candidate, so
//     redistribution alone can never remove them. A "none of the above" noise
//     class with density ~ exp(-bestScore/tau) gives every read an exit; its
//     mass theta_0 is re-estimated like any other component, and reads it wins
//     come out unclassified.
//
//  3. Species presence decisions must happen INSIDE the loop: a junk read tied
//     across twenty junk species looks shared until nineteen are pruned, then
//     it points at the twentieth. Every PRUNE_PERIOD iterations (and at
//     convergence) species failing the validated support gates -- posterior
//     sole-evidence floor, genus-relative unique fraction -- are removed for
//     good; their reads re-divide and the loop continues. Removals are
//     monotone, so the alternation settles.
//
// Optional (--cov-alpha > 0): reads landing in a species' over-crowded genome
// windows are down-weighted by (meanWindowMass / windowMass)^alpha; tempered
// because positions within a fragment are correlated. Off by default.
int em2(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.minScore = 0.0f;
    par.maxEValue = 0; // off: the noise class replaces hard per-candidate cuts
    par.minUniqueTop = 3;
    par.minGenusUniqRatio = 0.01f;
    par.tieRatio = 0.99;
    // Sweet spot on sample0 (TRUE/FALSE of kept species): 0.07 -> 204/46,
    // 0.1 -> 186/28, 0.05 -> 202/54, vs 223/410 for the default filter gates.
    par.noiseTau = 0.07f;
    setCpuThreadDefault(par);
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_ALLOW_EMPTY, 0);

    const std::string inputDb = par.filenames[0];
    const std::string dbDir = par.filenames[1];
    const std::string outPrefix = par.filenames[2];

    if (!FileUtil::fileExists(inputDb.c_str())
        || !FileUtil::fileExists((inputDb + ".index").c_str())) {
        std::cerr << "Error: candidate DB " << inputDb << " (+.index) is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::directoryExists(dbDir.c_str())) {
        std::cerr << "Error: database directory " << dbDir << " is not found." << std::endl;
        return 1;
    }
    const std::string outParent = FileUtil::dirName(outPrefix);
    if (!outParent.empty() && !FileUtil::directoryExists(outParent.c_str())) {
        FileUtil::makeDir(outParent.c_str());
    }

    const int threadCnt = par.threads <= 0 ? 1 : par.threads;
#ifdef OPENMP
    omp_set_num_threads(threadCnt);
#endif

    // Model constants (not worth knobs; see header comment).
    constexpr double POSTERIOR_SOLE = 0.9;     // responsibility that counts as sole evidence
    constexpr double CONV_TOL = 1e-7;          // max |delta theta| to declare convergence
    constexpr int PRUNE_PERIOD = 10;           // iterations between support checks
    constexpr double DELTA_PRIOR = 0.05;       // typical same-species reference distance
    constexpr double DELTA_PRIOR_READS = 20.0; // shrinkage strength (pseudo-reads)
    // Laplace scale of the per-species score spread. A normal density is too
    // thin-tailed here: deeply sampled species with tight scores collapse the
    // spread estimate, and every read 3+ spreads from its species' typical
    // score leaks to the noise class (observed: 43% noise mass). The Laplace
    // tail keeps moderately-off reads with their species; the scale is
    // per-species, shrunk toward a prior like delta.
    constexpr double B_PRIOR = 0.05;
    constexpr double B_PRIOR_READS = 20.0;
    constexpr double B_FLOOR = 0.03;
    constexpr double B_MAX = 0.3;
    constexpr uint64_t GENUS_ANCHOR_MIN_UNIQ = 50;

    CandidateDBReader reader(inputDb, threadCnt);
    if (!reader.open(DBReader<unsigned int>::SORT_BY_ID)) {
        std::cerr << "Error: failed to open candidate DB " << inputDb << std::endl;
        return 1;
    }
    const size_t entryCount = reader.size();
    std::cout << "Candidate DB entries   : " << entryCount << std::endl;

    std::unique_ptr<TaxonomyWrapper> taxonomy(loadTaxonomy(dbDir, par.taxonomyPath));
    const std::unordered_map<TaxID, uint64_t> sp2genomeSize = loadSpeciesGenomeSizes(dbDir);

    // ---- Load every read's candidates into one flat CSR array --------------
    struct Hit {
        uint32_t sp;    // dense species index
        float score;    // idScore
        uint16_t locus; // coverageLocus (0 = none)
    };
    const bool useEvalue = par.maxEValue > 0;
    const float logMaxE = useEvalue ? static_cast<float>(std::log(par.maxEValue)) : 0.0f;

    std::vector<Hit> hits;
    std::vector<uint64_t> readOffset(entryCount + 1, 0);
    std::unordered_map<TaxID, uint32_t> spIndex;
    std::vector<TaxID> spTaxId;
    {
        struct RawHit {
            TaxID sp;
            float score;
            uint16_t locus;
        };
        constexpr size_t CHUNK = 8192;
        const size_t chunkCnt = (entryCount + CHUNK - 1) / CHUNK;
        std::vector<std::vector<RawHit>> chunkHits(chunkCnt);
#ifdef OPENMP
#pragma omp parallel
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
                        if (candidate.idScore < par.minScore
                            || (useEvalue && candidate.logE > logMaxE)) {
                            continue;
                        }
                        out.push_back({candidate.speciesId, candidate.idScore,
                                       coverageLocus(candidate.kmerPositions)});
                        ++cnt;
                    }
                    readOffset[i + 1] = cnt;
                }
            }
        }
        for (const std::vector<RawHit> &ch : chunkHits) {
            for (const RawHit &h : ch) {
                if (spIndex.emplace(h.sp, 0u).second) {
                    spTaxId.push_back(h.sp);
                }
            }
        }
        std::sort(spTaxId.begin(), spTaxId.end());
        for (uint32_t s = 0; s < spTaxId.size(); ++s) {
            spIndex[spTaxId[s]] = s;
        }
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
    }
    const uint32_t S = static_cast<uint32_t>(spTaxId.size());
    std::cout << "Candidate species      : " << S << std::endl;

    // Genome-length normalization (relative to the median known size, so the
    // magnitudes stay near 1; unknown sizes fall back to the median).
    std::vector<double> lenNorm(S, 1.0);
    {
        std::vector<uint64_t> known;
        for (uint32_t s = 0; s < S; ++s) {
            const auto it = sp2genomeSize.find(spTaxId[s]);
            if (it != sp2genomeSize.end() && it->second > 0) {
                known.push_back(it->second);
            }
        }
        if (!known.empty()) {
            std::nth_element(known.begin(), known.begin() + known.size() / 2, known.end());
            const double medianLen = static_cast<double>(known[known.size() / 2]);
            for (uint32_t s = 0; s < S; ++s) {
                const auto it = sp2genomeSize.find(spTaxId[s]);
                if (it != sp2genomeSize.end() && it->second > 0) {
                    lenNorm[s] = static_cast<double>(it->second) / medianLen;
                }
            }
        }
    }

    // Genus of each species (0 = none; exempt from the genus gate).
    std::vector<TaxID> spGenus(S, 0);
    for (uint32_t s = 0; s < S; ++s) {
        const TaxID g = taxonomy->getTaxIdAtRank(spTaxId[s], "genus");
        if (g == 0) continue;
        const TaxonNode *node = taxonomy->taxonNode(g, false);
        if (node != nullptr && std::string(taxonomy->getString(node->rankIdx)) == "genus") {
            spGenus[s] = g;
        }
    }

    // ---- Initialization -----------------------------------------------------
    // theta from top-hit counts (the classification EM would start from);
    // reads with no candidates sit in the noise class from the start.
    // delta is initialized from each species' TOP-HIT SCORES, not from the
    // prior: EM is a local optimizer, and a species whose reads sit far from
    // the initial center never gets to own them (the noise class takes them at
    // iteration 1, so delta never moves -- observed as ~79% unclassified in
    // species-exclusion runs, where sibling matches score 0.25-0.5). Seeding
    // delta at 1 - meanTopScore lets such a species hold its reads from the
    // start; well-matched species get the same ~0.05 start as before. The
    // M-step shrinks toward this per-species seed, not the global prior, so
    // a distant-relative center isn't dragged back up.
    std::vector<double> theta(S, 0.0);
    std::vector<double> deltaSeed(S, DELTA_PRIOR);
    std::vector<double> bSeed(S, B_PRIOR);
    double theta0 = std::max(0.001f, par.noiseInit);
    size_t readsWithHits = 0;
    {
        std::vector<uint64_t> topCnt(S, 0);
        std::vector<double> topScoreSum(S, 0.0);
        std::vector<double> topScoreSqSum(S, 0.0);
        for (size_t i = 0; i < entryCount; ++i) {
            const uint64_t b = readOffset[i], e = readOffset[i + 1];
            if (b == e) continue;
            ++readsWithHits;
            uint64_t best = b;
            for (uint64_t idx = b + 1; idx < e; ++idx) {
                if (hits[idx].score > hits[best].score) best = idx;
            }
            ++topCnt[hits[best].sp];
            topScoreSum[hits[best].sp] += hits[best].score;
            topScoreSqSum[hits[best].sp] +=
                static_cast<double>(hits[best].score) * hits[best].score;
        }
        for (uint32_t s = 0; s < S; ++s) {
            theta[s] = (1.0 - theta0) * static_cast<double>(topCnt[s])
                       / std::max<size_t>(readsWithHits, 1);
            if (topCnt[s] > 0) {
                const double n = static_cast<double>(topCnt[s]);
                const double rawDelta = 1.0 - topScoreSum[s] / n;
                deltaSeed[s] = (n * rawDelta + DELTA_PRIOR_READS * DELTA_PRIOR)
                               / (n + DELTA_PRIOR_READS);
                deltaSeed[s] = std::min(std::max(deltaSeed[s], 0.0),
                                        static_cast<double>(par.deltaMax));
                // Spread seed, for the same reason as the center seed: the
                // scale only learns from reads the species already owns, so a
                // broad score distribution (exclusion-style sibling capture)
                // loses its tails to the noise class before b can widen.
                const double mean = topScoreSum[s] / n;
                const double var = std::max(0.0, topScoreSqSum[s] / n - mean * mean);
                const double rawB = std::sqrt(var) * 0.70710678118654752; // Laplace b from sd
                bSeed[s] = (n * rawB + B_PRIOR_READS * B_PRIOR) / (n + B_PRIOR_READS);
                bSeed[s] = std::min(std::max(bSeed[s], B_FLOOR), B_MAX);
            }
        }
    }
    std::vector<double> delta(deltaSeed);
    std::vector<double> bScale(bSeed);
    std::vector<uint8_t> alive(S, 1);

    // Noise score density on [0, 1]: exp(-phi/tau), normalized.
    const double tau = std::max(0.01f, par.noiseTau);
    const double noiseNorm = tau * (1.0 - std::exp(-1.0 / tau));
    const auto noiseDensity = [tau, noiseNorm](double phi) {
        return std::exp(-phi / tau) / noiseNorm;
    };
    // Truncated-Laplace score density on [0, 1], centered at the species'
    // typical identity mu = 1 - delta_s with per-species scale b.
    const auto scoreDensity = [](double phi, double mu, double b) {
        const double norm = b * (2.0 - std::exp(-mu / b) - std::exp(-(1.0 - mu) / b));
        return std::exp(-std::fabs(phi - mu) / b) / std::max(norm, 1e-12);
    };

    const double covAlpha = par.covAlpha;
    std::vector<double> winMass;      // S * 256 posterior window mass (coverage term)
    std::vector<double> spWinMean(S, 0.0);
    if (covAlpha > 0.0) {
        winMass.assign(static_cast<size_t>(S) * 256, 0.0);
    }

    // ---- EM ------------------------------------------------------------------
    struct Accum {
        std::vector<double> g;     // sum of responsibilities
        std::vector<double> gPhi;  // ... weighted by score
        std::vector<double> gAbs;  // ... weighted by |score - mu_s| (Laplace scale)
        std::vector<uint64_t> soleCnt; // reads with responsibility >= POSTERIOR_SOLE
        std::vector<double> win;   // posterior window mass (only when covAlpha > 0)
        double g0 = 0.0;
        void reset(uint32_t S, bool cov) {
            g.assign(S, 0.0);
            gPhi.assign(S, 0.0);
            gAbs.assign(S, 0.0);
            soleCnt.assign(S, 0);
            if (cov) win.assign(static_cast<size_t>(S) * 256, 0.0);
            g0 = 0.0;
        }
    };
    std::vector<Accum> locals(threadCnt);

    std::vector<double> weightBuf; // reused per read (per-thread below)
    (void)weightBuf;

    size_t prunedUnique = 0, prunedGenus = 0;
    int iter = 0;
    bool converged = false;
    std::vector<double> gFinal(S, 0.0); // expected reads at the last iteration
    double g0Final = 0.0;

    for (iter = 0; iter < par.emMaxIter; ++iter) {
#ifdef OPENMP
#pragma omp parallel
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            Accum &acc = locals[threadIdx];
            acc.reset(S, covAlpha > 0.0);
            std::vector<double> w;
            std::vector<uint64_t> wIdx;
#ifdef OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t i = 0; i < entryCount; ++i) {
                const uint64_t b = readOffset[i], e = readOffset[i + 1];
                if (b == e) continue;
                w.clear();
                wIdx.clear();
                // Best score over ALL stored candidates (dead or alive): the
                // score contest is a sequence-level fact about the read.
                double bestPhi = 0.0;
                for (uint64_t idx = b; idx < e; ++idx) {
                    bestPhi = std::max(bestPhi, static_cast<double>(hits[idx].score));
                }
                const double leakBar = bestPhi * tieMarginFactor(bestPhi, par.tieRatio);
                double total = 0.0;
                for (uint64_t idx = b; idx < e; ++idx) {
                    const Hit &h = hits[idx];
                    if (!alive[h.sp]) continue;
                    double wt = theta[h.sp] / lenNorm[h.sp]
                                * scoreDensity(h.score, 1.0 - delta[h.sp], bScale[h.sp]);
                    if (h.score < leakBar) wt *= par.bestLeak;
                    if (covAlpha > 0.0 && h.locus != 0 && spWinMean[h.sp] > 0.0) {
                        const double occ = winMass[static_cast<size_t>(h.sp) * 256 + (h.locus >> 8)];
                        if (occ > spWinMean[h.sp]) {
                            wt *= std::pow(spWinMean[h.sp] / occ, covAlpha);
                        }
                    }
                    w.push_back(wt);
                    wIdx.push_back(idx);
                    total += wt;
                }
                const double w0 = theta0 * noiseDensity(bestPhi);
                total += w0;
                if (total <= 0.0) {
                    acc.g0 += 1.0;
                    continue;
                }
                acc.g0 += w0 / total;
                for (size_t k = 0; k < w.size(); ++k) {
                    const double gamma = w[k] / total;
                    if (gamma <= 0.0) continue;
                    const Hit &h = hits[wIdx[k]];
                    const double phi = h.score;
                    acc.g[h.sp] += gamma;
                    acc.gPhi[h.sp] += gamma * phi;
                    acc.gAbs[h.sp] += gamma * std::fabs(phi - (1.0 - delta[h.sp]));
                    if (gamma >= POSTERIOR_SOLE) acc.soleCnt[h.sp] += 1;
                    if (covAlpha > 0.0 && h.locus != 0) {
                        acc.win[static_cast<size_t>(h.sp) * 256 + (h.locus >> 8)] += gamma;
                    }
                }
            }
        }
        // Merge (fixed thread order; static schedule keeps per-thread read sets
        // stable, so results are reproducible for a given thread count).
        std::vector<double> g(S, 0.0), gPhi(S, 0.0), gAbs(S, 0.0);
        std::vector<uint64_t> soleCnt(S, 0);
        double g0 = 0.0;
        if (covAlpha > 0.0) std::fill(winMass.begin(), winMass.end(), 0.0);
        for (const Accum &acc : locals) {
            if (acc.g.empty()) continue;
            for (uint32_t s = 0; s < S; ++s) {
                g[s] += acc.g[s];
                gPhi[s] += acc.gPhi[s];
                gAbs[s] += acc.gAbs[s];
                soleCnt[s] += acc.soleCnt[s];
            }
            if (covAlpha > 0.0) {
                for (size_t k = 0; k < winMass.size(); ++k) winMass[k] += acc.win[k];
            }
            g0 += acc.g0;
        }

        // ---- M-step ----------------------------------------------------------
        const double N = static_cast<double>(readsWithHits);
        double maxDelta = 0.0;
        for (uint32_t s = 0; s < S; ++s) {
            if (!alive[s]) continue;
            const double newTheta = g[s] / N;
            maxDelta = std::max(maxDelta, std::fabs(newTheta - theta[s]));
            theta[s] = newTheta;
            // Divergence: shrunk posterior-weighted mean distance from 1.0.
            const double rawDelta = g[s] > 0.0 ? 1.0 - gPhi[s] / g[s] : deltaSeed[s];
            delta[s] = (g[s] * rawDelta + DELTA_PRIOR_READS * deltaSeed[s])
                       / (g[s] + DELTA_PRIOR_READS);
            delta[s] = std::min(std::max(delta[s], 0.0), static_cast<double>(par.deltaMax));
            // Per-species Laplace scale (spread about the PREVIOUS mean --
            // one-step lag), shrunk toward the prior like delta.
            bScale[s] = (gAbs[s] + B_PRIOR_READS * bSeed[s]) / (g[s] + B_PRIOR_READS);
            bScale[s] = std::min(std::max(bScale[s], B_FLOOR), B_MAX);
            if (covAlpha > 0.0) {
                const auto it = sp2genomeSize.find(spTaxId[s]);
                const int W = (it != sp2genomeSize.end() && it->second > 0)
                                  ? genomeWindowCount(it->second) : 256;
                double mass = 0.0;
                for (int wn = 0; wn < 256; ++wn) {
                    mass += winMass[static_cast<size_t>(s) * 256 + wn];
                }
                spWinMean[s] = W > 0 ? mass / W : 0.0;
            }
        }
        const double newTheta0 = g0 / N;
        maxDelta = std::max(maxDelta, std::fabs(newTheta0 - theta0));
        theta0 = newTheta0;
        gFinal = g;
        g0Final = g0;
        converged = maxDelta < CONV_TOL;

        // ---- Support pruning (periodic and at convergence) --------------------
        if ((iter + 1) % PRUNE_PERIOD == 0 || converged || iter + 1 == par.emMaxIter) {
            bool prunedAny = false;
            // Sole-evidence floor: nobody relies on this species alone.
            if (par.minUniqueTop > 0) {
                for (uint32_t s = 0; s < S; ++s) {
                    if (!alive[s]) continue;
                    if (soleCnt[s] < static_cast<uint64_t>(par.minUniqueTop)) {
                        alive[s] = 0;
                        theta[s] = 0.0;
                        ++prunedUnique;
                        prunedAny = true;
                    }
                }
            }
            // Genus-relative sole evidence (leakage null): a shadow holds only
            // a leak-sized fraction of its genus champion's exclusive reads.
            if (par.minGenusUniqRatio > 0.0f) {
                std::unordered_map<TaxID, uint64_t> genusMax;
                for (uint32_t s = 0; s < S; ++s) {
                    if (!alive[s] || spGenus[s] == 0) continue;
                    uint64_t &m = genusMax[spGenus[s]];
                    m = std::max(m, soleCnt[s]);
                }
                for (uint32_t s = 0; s < S; ++s) {
                    if (!alive[s] || spGenus[s] == 0) continue;
                    const uint64_t mx = genusMax[spGenus[s]];
                    if (mx < GENUS_ANCHOR_MIN_UNIQ || soleCnt[s] == mx) continue;
                    if (static_cast<double>(soleCnt[s])
                        < static_cast<double>(par.minGenusUniqRatio) * static_cast<double>(mx)) {
                        alive[s] = 0;
                        theta[s] = 0.0;
                        ++prunedGenus;
                        prunedAny = true;
                    }
                }
            }
            if (prunedAny) {
                converged = false; // reads re-divide; keep iterating
            } else if (converged) {
                ++iter;
                break;
            }
        }
    }
    std::cout << "EM iterations          : " << iter
              << (converged ? " (converged)" : " (max-iter reached)") << std::endl;
    std::cout << "Noise mass (theta0)    : " << theta0 << std::endl;
    std::cout << "Species pruned         : sole-evidence " << prunedUnique
              << ", genus-relative " << prunedGenus << std::endl;

    // ---- Outputs --------------------------------------------------------------
    // Abundance table: every candidate species, survivors first by theta.
    {
        const std::string path = outPrefix + "_abundance.tsv";
        std::ofstream out(path);
        out << "taxID\tname\ttheta\treadFrac\texpectedReads\tdelta\tstatus\n";
        std::vector<uint32_t> order(S);
        for (uint32_t s = 0; s < S; ++s) order[s] = s;
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            if (alive[a] != alive[b]) return alive[a] > alive[b];
            if (theta[a] != theta[b]) return theta[a] > theta[b];
            return spTaxId[a] < spTaxId[b];
        });
        // Cell-level abundance: theta normalized over surviving species only.
        double thetaSum = 0.0;
        for (uint32_t s = 0; s < S; ++s) {
            if (alive[s]) thetaSum += theta[s];
        }
        const double N = static_cast<double>(std::max<size_t>(readsWithHits, 1));
        for (const uint32_t s : order) {
            const TaxonNode *node = taxonomy->taxonNode(spTaxId[s], false);
            out << taxonomy->getOriginalTaxID(spTaxId[s]) << '\t'
                << (node != nullptr ? taxonomy->getString(node->nameIdx) : "-") << '\t'
                << (alive[s] && thetaSum > 0.0 ? theta[s] / thetaSum : 0.0) << '\t'
                << gFinal[s] / N << '\t'
                << gFinal[s] << '\t'
                << delta[s] << '\t'
                << (alive[s] ? "kept" : "pruned") << '\n';
        }
        out << "0\tunclassified(noise)\t0\t" << g0Final / N << '\t' << g0Final
            << "\t-\tnoise\n";
        std::cout << "Abundance table        : " << path << std::endl;
    }

    // Per-read classifications (classify-compatible column layout: the score
    // column is the assigned candidate's idScore; column 6 carries the
    // posterior). Reads the noise class wins come out unclassified; several
    // surviving species within LCA_POSTERIOR_RATIO of the top collapse to
    // their LCA.
    std::unordered_map<TaxID, unsigned int> taxCnt; // final per-taxon read counts (0 = unclassified)
    {
        const std::string path = outPrefix + "_classifications.tsv";
        std::ofstream out(path);
        CandidateDBEntry entry;
        std::vector<double> w;
        std::vector<uint64_t> wIdx;
        std::vector<TaxID> lcaSet;
        for (size_t i = 0; i < entryCount; ++i) {
            if (!reader.getByIndex(i, entry, 0)) continue;
            const uint64_t b = readOffset[i], e = readOffset[i + 1];
            double bestPhi = 0.0, total = 0.0;
            w.clear();
            wIdx.clear();
            for (uint64_t idx = b; idx < e; ++idx) {
                bestPhi = std::max(bestPhi, static_cast<double>(hits[idx].score));
            }
            const double leakBar = bestPhi * tieMarginFactor(bestPhi, par.tieRatio);
            for (uint64_t idx = b; idx < e; ++idx) {
                const Hit &h = hits[idx];
                if (!alive[h.sp]) continue;
                double wt = theta[h.sp] / lenNorm[h.sp]
                            * scoreDensity(h.score, 1.0 - delta[h.sp], bScale[h.sp]);
                if (h.score < leakBar) wt *= par.bestLeak;
                if (covAlpha > 0.0 && h.locus != 0 && spWinMean[h.sp] > 0.0) {
                    const double occ = winMass[static_cast<size_t>(h.sp) * 256 + (h.locus >> 8)];
                    if (occ > spWinMean[h.sp]) {
                        wt *= std::pow(spWinMean[h.sp] / occ, covAlpha);
                    }
                }
                w.push_back(wt);
                wIdx.push_back(idx);
                total += wt;
            }
            const double w0 = b == e ? 1.0 : theta0 * noiseDensity(bestPhi);
            total += w0;
            double topGamma = 0.0;
            size_t topK = 0;
            for (size_t k = 0; k < w.size(); ++k) {
                if (w[k] > w[topK]) topK = k;
            }
            if (!w.empty()) topGamma = w[topK] / total;
            if (w.empty() || w0 / total >= topGamma) {
                out << "0\t" << entry.queryName << "\t0\t" << entry.queryLength
                    << "\t0\t0\t-\t-\n";
                ++taxCnt[0];
                continue;
            }
            lcaSet.clear();
            for (size_t k = 0; k < w.size(); ++k) {
                if (w[k] >= static_cast<double>(par.lcaRatio) * w[topK]) {
                    lcaSet.push_back(spTaxId[hits[wIdx[k]].sp]);
                }
            }
            TaxID assigned = lcaSet.front();
            if (lcaSet.size() > 1) {
                const TaxonNode *lcaNode = taxonomy->LCA(lcaSet);
                if (lcaNode != nullptr) assigned = lcaNode->taxId;
            }
            const TaxonNode *node = taxonomy->taxonNode(assigned, false);
            out << "1\t" << entry.queryName << '\t' << taxonomy->getOriginalTaxID(assigned)
                << '\t' << entry.queryLength << '\t' << hits[wIdx[topK]].score << '\t'
                << topGamma << '\t'
                << (node != nullptr ? taxonomy->getString(node->rankIdx) : "-") << "\t-\n";
            ++taxCnt[assigned];
        }
        std::cout << "Classifications        : " << path << std::endl;
    }

    // Kraken-style report over the final per-read assignments.
    {
        const std::string path = outPrefix + "_report.tsv";
        Reporter reporter(par, taxonomy.get(), path);
        reporter.writeReportFile(static_cast<int>(entryCount), taxCnt, ReportType::Default);
        std::cout << "Report                 : " << path << std::endl;
    }

    reader.close();
    return 0;
}
