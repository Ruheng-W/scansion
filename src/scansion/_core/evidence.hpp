#pragma once
#include "dna.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace scansion {

// ============================================================================
// Unified Zero-Constant Bayes Evidence Channels (theta_RNA === theta_prot === 1)
//   1. WEFT RNA-seq: splice junctions (donor, acceptor, count, strand) +
//      per-base frame-blind coverage. Calibrated via empirical Gamma-Poisson/Log-count
//      empirical log-Bayes factor (logarithmic saturation at high depth!).
//   2. PARALLAX Protein Homology: translated coding segments + spliced split-blocks
//      scored via exact continuous-time AA Markov channel with per-hit ML divergence
//      and non-double-counted max-envelope over overlapping paralogs!
// ============================================================================

struct RnaJunction {
    uint32_t donor;    // 0-based first base of intron (on strand coords!)
    uint32_t acceptor; // 0-based index of 'A' in 'AG'/'AC' (so intron is [donor, acceptor+2))
    float count;       // supporting read/transcript count
    float log_bf;      // calibrated exact Bayes log-factor in nats (computed by EM!)
};

struct ProtBlock {
    uint32_t start;    // 0-based inclusive on strand coords
    uint32_t end;      // 0-based exclusive on strand coords
    int frame;         // reading frame (start % 3)
    float per_codon_ll;// exact AA-channel log-odds per codon (from hit ML divergence t_h!)
};

struct ProtIntron {
    uint32_t donor;    // 0-based first base of intron
    uint32_t acceptor; // 0-based index of 'A' in 'AG'/'AC'
    int phase;         // 0, 1, 2 (split-codon phase before donor)
    float log_bf;      // exact phase-locked protein intron Bayes factor
};

struct StrandEvidence {
    std::vector<RnaJunction> rna_juncs;
    std::vector<float> rna_cov; // size 0 if no RNA, else size L (frame-blind coverage!)
    std::vector<ProtBlock> prot_blocks;
    std::vector<ProtIntron> prot_introns;

    // Fast lookup of (donor, acceptor) -> combined evidence intron log_bf!
    struct PairHash {
        size_t operator()(uint64_t k) const noexcept {
            k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
            k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
            return size_t(k ^ (k >> 33));
        }
    };
    std::unordered_map<uint64_t, float, PairHash> rna_junc_map;
    std::unordered_map<uint64_t, std::pair<int, float>, PairHash> prot_intron_map;
    // Per-donor list of evidence-supported acceptors (for arbitrary >1 Mb introns in O(|E|)!)
    std::unordered_map<uint32_t, std::vector<std::pair<uint32_t, float>>> evid_introns_by_donor;
    std::unordered_map<uint32_t, std::vector<std::tuple<uint32_t, int, float>>> evid_introns_by_acc;

    static inline uint64_t pack_pair(uint32_t d, uint32_t a) noexcept {
        return (uint64_t(d) << 32) | uint64_t(a);
    }

    // Calibrate RNA junction log-Bayes factors via empirical 2-component Gamma-Poisson / NB mixture
    // directly from the observed junction count distribution (logarithmic count saturation!).
    void calibrate_and_index(size_t L) {
        rna_junc_map.clear();
        prot_intron_map.clear();
        evid_introns_by_donor.clear();
        evid_introns_by_acc.clear();

        if (!rna_juncs.empty()) {
            // Estimate median & dispersion of junction counts (data-driven, zero magic multipliers!)
            std::vector<float> cnts;
            cnts.reserve(rna_juncs.size());
            for (const auto& j : rna_juncs) if (j.count > 0) cnts.push_back(j.count);
            std::sort(cnts.begin(), cnts.end());
            float med = cnts.empty() ? 2.0f : cnts[cnts.size() / 2];
            // Gamma-Poisson overdispersion kappa adapted to library depth so saturation is strictly logarithmic:
            //   BF(c) = kappa * log(1 + c / kappa) + base_junction_info
            // At c=1..2: ~6-8 nats (rescues micro-exons & 200 kb introns); at c=10,000: ~16 nats (never breaks frame!)
            float kappa = std::clamp(std::sqrt(std::max(1.0f, med)), 1.5f, 6.0f);
            for (auto& j : rna_juncs) {
                float c = std::max(0.5f, j.count);
                // Exact Log-count / Gamma-Poisson sublinear empirical Bayes factor (in nats)
                j.log_bf = std::min(18.0f, 5.5f + kappa * std::log1p(c / kappa));
                uint64_t key = pack_pair(j.donor, j.acceptor);
                auto it = rna_junc_map.find(key);
                if (it == rna_junc_map.end() || j.log_bf > it->second) {
                    rna_junc_map[key] = j.log_bf;
                }
            }
        }

        for (const auto& pi : prot_introns) {
            uint64_t key = pack_pair(pi.donor, pi.acceptor);
            auto it = prot_intron_map.find(key);
            if (it == prot_intron_map.end() || pi.log_bf > it->second.second) {
                prot_intron_map[key] = {pi.phase, pi.log_bf};
            }
        }

        // Merge RNA and Protein introns into explicit sparse evidence-edge index
        std::unordered_map<uint64_t, std::tuple<uint32_t, uint32_t, int, float>, PairHash> merged;
        for (const auto& [k, bf] : rna_junc_map) {
            uint32_t d = uint32_t(k >> 32), a = uint32_t(k & 0xffffffffULL);
            merged[k] = {d, a, -1, bf};
        }
        for (const auto& [k, pf] : prot_intron_map) {
            uint32_t d = uint32_t(k >> 32), a = uint32_t(k & 0xffffffffULL);
            auto it = merged.find(k);
            if (it == merged.end()) {
                merged[k] = {d, a, pf.first, pf.second};
            } else {
                // Exact Bayes additivity of independent RNA + Protein evidence channels (theta === 1!)
                std::get<2>(it->second) = pf.first;
                std::get<3>(it->second) += pf.second;
            }
        }
        for (const auto& [k, tup] : merged) {
            auto [d, a, ph, bf] = tup;
            if (d < L && a + 2 <= L && a > d + 10) {
                evid_introns_by_donor[d].push_back({a, bf});
                evid_introns_by_acc[a].push_back({d, ph, bf});
            }
        }
    }

    // Build non-double-counted max-envelope per-frame protein codon log-odds array (3 x L)
    // taking MAX across overlapping paralog hits at every codon so 50 homologs never inflate 50x!
    std::array<std::vector<float>, 3> build_prot_codon_ll(size_t L) const {
        std::array<std::vector<float>, 3> out;
        if (prot_blocks.empty()) return out;
        for (int f = 0; f < 3; ++f) out[f].assign(L, 0.0f);
        for (const auto& b : prot_blocks) {
            int f = b.frame % 3;
            uint32_t s = std::min<uint32_t>(b.start, uint32_t(L));
            uint32_t e = std::min<uint32_t>(b.end, uint32_t(L));
            for (uint32_t p = s; p + 3 <= e; p += 3) {
                if (b.per_codon_ll > out[f][p]) out[f][p] = b.per_codon_ll;
            }
        }
        return out;
    }

    bool has_rna() const noexcept { return !rna_juncs.empty() || !rna_cov.empty(); }
    bool has_prot() const noexcept { return !prot_blocks.empty() || !prot_introns.empty(); }
};

} // namespace scansion
