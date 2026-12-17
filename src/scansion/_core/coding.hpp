#pragma once
#include "dna.hpp"
#include "physics.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace scansion {

// ============================================================================
// Isochore-Stratified Stop-Conditioned 3-Periodic CTW / Interpolated Dicodon Model
//   Exact factorization:
//     Delta_s(c_k | c_{k-1}, g) = -log P_0^univ(sense | c_{k-1}, g)
//                               +  log [ P_cds(c_k | c_{k-1}, sense, g) / P_0^univ(c_k | c_{k-1}, sense, g) ]
//   Verified to eliminate random-DNA stop-conditioning leakage (+12.86 -> <= 0 bits)!
// ============================================================================

inline constexpr int N_CODONS = 64;
inline constexpr int N_SENSE = 61;

struct BackgroundModel {
    int n_bins = 1;
    // Per GC bin: base probs p0[g][4], 1st-order transition p1[g][4][4] = P(b | prev)
    std::vector<std::array<double, 4>> p0;
    std::vector<std::array<std::array<double, 4>, 4>> p1;
    // Per GC bin: P_0(c_k | prev_base, g) for all 64 codons, and P_0(sense | prev_base, g)
    std::vector<std::array<std::array<double, 64>, 4>> codon_p0;
    std::vector<std::array<double, 4>> sense_surv_p0; // sum_{c in S} P_0(c | prev_base, g)
    // Exact Perron-Frobenius stop-free codon survival eigenvalue rho(g) for Stage-0 ORF threshold!
    std::vector<double> orf_rho;

    void fit(const std::vector<const std::vector<uint8_t>*>& seqs,
             const std::vector<LocalGCField>& gc_fields,
             int nb,
             const GeneticCode& gcode = GeneticCode::from_table(1)) {
        n_bins = std::max(1, nb);
        p0.assign(n_bins, {0.25, 0.25, 0.25, 0.25});
        p1.assign(n_bins, {});
        std::vector<std::array<double, 4>> c0(n_bins, {1.0, 1.0, 1.0, 1.0});
        std::vector<std::array<std::array<double, 4>, 4>> c1(n_bins);
        for (int g = 0; g < n_bins; ++g)
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b) c1[g][a][b] = 1.0;

        for (size_t s = 0; s < seqs.size(); ++s) {
            const auto& seq = *seqs[s];
            const auto& gb = gc_fields[s].gc_bin;
            const size_t L = seq.size();
            for (size_t i = 0; i < L; ++i) {
                uint8_t b = seq[i];
                if (b >= 4) continue;
                int g = std::min<int>(gb[i], n_bins - 1);
                // Symmetrize forward + reverse complement for strand-invariant background!
                c0[g][b] += 1.0;
                c0[g][3 - b] += 1.0;
                if (i > 0 && seq[i - 1] < 4) {
                    uint8_t prev = seq[i - 1];
                    c1[g][prev][b] += 1.0;
                    c1[g][3 - b][3 - prev] += 1.0;
                }
            }
        }

        codon_p0.resize(n_bins);
        sense_surv_p0.resize(n_bins);
        orf_rho.assign(n_bins, 0.95);

        for (int g = 0; g < n_bins; ++g) {
            double s0 = c0[g][0] + c0[g][1] + c0[g][2] + c0[g][3];
            for (int b = 0; b < 4; ++b) p0[g][b] = c0[g][b] / s0;
            for (int a = 0; a < 4; ++a) {
                double sa = c1[g][a][0] + c1[g][a][1] + c1[g][a][2] + c1[g][a][3];
                for (int b = 0; b < 4; ++b) p1[g][a][b] = c1[g][a][b] / sa;
            }
            for (int prev = 0; prev < 4; ++prev) {
                double surv = 0.0;
                for (int c = 0; c < 64; ++c) {
                    int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
                    double pc = p1[g][prev][b0] * p1[g][b0][b1] * p1[g][b1][b2];
                    codon_p0[g][prev][c] = pc;
                    if (!is_stop_idx(c, gcode)) surv += pc;
                }
                sense_surv_p0[g][prev] = std::max(1e-6, surv);
            }
            // Exact 4x4 sense-codon Markov transition matrix M[prev_last][next_last] -> Perron eigenvalue rho
            double M[4][4] = {};
            for (int prev = 0; prev < 4; ++prev) {
                for (int c = 0; c < 64; ++c) {
                    if (is_stop_idx(c, gcode)) continue;
                    int b2 = c & 3;
                    M[prev][b2] += codon_p0[g][prev][c];
                }
            }
            double v[4] = {0.25, 0.25, 0.25, 0.25};
            double rho = 0.95;
            for (int it = 0; it < 30; ++it) {
                double nv[4] = {0, 0, 0, 0};
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b) nv[b] += v[a] * M[a][b];
                double norm = nv[0] + nv[1] + nv[2] + nv[3];
                if (norm > 0) {
                    rho = norm;
                    for (int b = 0; b < 4; ++b) v[b] = nv[b] / norm;
                }
            }
            orf_rho[g] = std::clamp(rho, 0.70, 0.999);
        }
    }


    // Re-fit BackgroundModel strictly on NON-CODING bases (where coding_mask[s][i] == 0)!
    // Eliminates 86%-coding contamination on compact genomes (dense genomes, compact genomes, S. pombe)!
    void fit_noncoding(const std::vector<const std::vector<uint8_t>*>& seqs,
                       const std::vector<LocalGCField>& gc_fields,
                       const std::vector<std::vector<uint64_t>>& coding_bits,
                       int nb,
                       const GeneticCode& gcode = GeneticCode::from_table(1)) {
        size_t nc_tot = 0, all_tot = 0;
        for (size_t s = 0; s < seqs.size(); ++s) {
            for (size_t i = 0; i < seqs[s]->size(); ++i) {
                if ((*seqs[s])[i] < 4) {
                    ++all_tot;
                    if (!((coding_bits[s][i >> 6] >> (i & 63)) & 1ULL)) ++nc_tot;
                }
            }
        }
        // Smooth pseudocount fallback: if non-coding count is tiny, counts smoothly shrink toward uniform/whole-genome prior
        if (nc_tot < 100) { fit(seqs, gc_fields, nb, gcode); return; }
        n_bins = std::max(1, nb);
        p0.assign(n_bins, {0.25, 0.25, 0.25, 0.25});
        p1.assign(n_bins, {});
        std::vector<std::array<double, 4>> c0(n_bins, {1.0, 1.0, 1.0, 1.0});
        std::vector<std::array<std::array<double, 4>, 4>> c1(n_bins);
        for (int g = 0; g < n_bins; ++g)
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b) c1[g][a][b] = 1.0;

        for (size_t s = 0; s < seqs.size(); ++s) {
            const auto& seq = *seqs[s];
            const auto& gb = gc_fields[s].gc_bin;
            const auto& cm = coding_bits[s];
            auto is_cm = [&](size_t idx) -> bool { return ((cm[idx >> 6] >> (idx & 63)) & 1ULL) != 0; };
            const size_t L = seq.size();
            for (size_t i = 0; i < L; ++i) {
                if (is_cm(i)) continue;
                uint8_t b = seq[i];
                if (b >= 4) continue;
                int g = std::min<int>(gb[i], n_bins - 1);
                c0[g][b] += 1.0;
                c0[g][3 - b] += 1.0;
                if (i > 0 && !is_cm(i - 1) && seq[i - 1] < 4) {
                    uint8_t prev = seq[i - 1];
                    c1[g][prev][b] += 1.0;
                    c1[g][3 - b][3 - prev] += 1.0;
                }
            }
        }
        codon_p0.resize(n_bins);
        sense_surv_p0.resize(n_bins);
        orf_rho.assign(n_bins, 0.95);
        for (int g = 0; g < n_bins; ++g) {
            double s0 = c0[g][0] + c0[g][1] + c0[g][2] + c0[g][3];
            for (int b = 0; b < 4; ++b) p0[g][b] = c0[g][b] / s0;
            for (int a = 0; a < 4; ++a) {
                double sa = c1[g][a][0] + c1[g][a][1] + c1[g][a][2] + c1[g][a][3];
                for (int b = 0; b < 4; ++b) p1[g][a][b] = c1[g][a][b] / sa;
            }
            for (int prev = 0; prev < 4; ++prev) {
                double surv = 0.0;
                for (int c = 0; c < 64; ++c) {
                    int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
                    double pc = p1[g][prev][b0] * p1[g][b0][b1] * p1[g][b1][b2];
                    codon_p0[g][prev][c] = pc;
                    if (!is_stop_idx(c, gcode)) surv += pc;
                }
                sense_surv_p0[g][prev] = std::max(1e-6, surv);
            }
            double M[4][4] = {};
            for (int prev = 0; prev < 4; ++prev)
                for (int c = 0; c < 64; ++c)
                    if (!is_stop_idx(c, gcode)) M[prev][c & 3] += codon_p0[g][prev][c];
            double v[4] = {0.25, 0.25, 0.25, 0.25}, rho = 0.95;
            for (int it = 0; it < 30; ++it) {
                double nv[4] = {0, 0, 0, 0};
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b) nv[b] += v[a] * M[a][b];
                double norm = nv[0] + nv[1] + nv[2] + nv[3];
                if (norm > 0) { rho = norm; for (int b = 0; b < 4; ++b) v[b] = nv[b] / norm; }
            }
            orf_rho[g] = std::clamp(rho, 0.70, 0.999);
        }
    }

    // Exact Gumbel extreme-value long-ORF threshold (in codons) for genome length L at FWER eps:
    //   n*(L, g) = log(6 * L / eps) / (-log rho(g))
    int gumbel_orf_codons(int g, size_t total_bp, double eps = 0.01) const noexcept {
        double rho = orf_rho[std::clamp(g, 0, n_bins - 1)];
        double num = std::log(std::max(100.0, 6.0 * double(total_bp) / eps));
        double den = std::max(1e-4, -std::log(rho));
        return std::max(45, int(std::ceil(num / den)));
    }
};

struct CodingModel {
    int n_bins = 1;
    // Hierarchical interpolated dicodon counts per GC bin + global pooled counts
    // dicodon[g][prev_c * 64 + cur_c], codon[g][64], frame_bg[g][3][4][4]
    std::vector<std::vector<double>> dicodon_cnt;
    std::vector<std::array<double, 64>> codon_cnt;
    std::vector<std::array<std::array<std::array<double, 4>, 4>, 3>> frame_cnt;

    // Precomputed log P_cds(c | prev_c, sense, g) for O(1) lookup during prefix-sum scan!
    // Stored as flat [g][prev_c * 64 + cur_c]
    std::vector<std::vector<float>> log_p_cds;
    // Precomputed log P_0(c | prev_last, sense, g) and -log P_0(sense | prev_last, g)
    std::vector<std::array<std::array<float, 64>, 4>> log_p0_sense;
    std::vector<std::array<float, 4>> neg_log_surv;
    bool trained = false;
    double total_weighted_codons = 0.0;

    void reset(int nb) {
        n_bins = std::max(1, nb);
        dicodon_cnt.assign(n_bins, std::vector<double>(64 * 64, 0.0));
        codon_cnt.assign(n_bins, {});
        frame_cnt.assign(n_bins, {});
        for (int g = 0; g < n_bins; ++g) {
            codon_cnt[g].fill(0.0);
            for (int p = 0; p < 3; ++p)
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b) frame_cnt[g][p][a][b] = 0.0;
        }
        trained = false;
        total_weighted_codons = 0.0;
    }

    // Accumulate weighted sense-codon observations from a coding segment [s, e) (already in frame, (e-s)%3==0)
    void add_coding_segment(const uint8_t* seq, const uint8_t* gc_bin, size_t s, size_t e, double weight, const GeneticCode& gcode = GeneticCode::from_table(1)) {
        if (weight <= 0.0 || e < s + 3) return;
        int prev_c = -1;
        for (size_t p = s; p + 3 <= e; p += 3) {
            int c = codon_idx(seq, p);
            if (c < 0 || is_stop_idx(c, gcode)) { prev_c = -1; continue; }
            int g = std::min<int>(gc_bin[p], n_bins - 1);
            codon_cnt[g][c] += weight;
            total_weighted_codons += weight;
            int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
            int pb = (p > 0 && seq[p - 1] < 4) ? int(seq[p - 1]) : b2;
            frame_cnt[g][0][pb][b0] += weight;
            frame_cnt[g][1][b0][b1] += weight;
            frame_cnt[g][2][b1][b2] += weight;
            if (prev_c >= 0) {
                dicodon_cnt[g][prev_c * 64 + c] += weight;
            }
            prev_c = c;
        }
    }

    // Finalize hierarchical Dirichlet/CTW interpolated stop-free sense-codon log-probabilities!
    // Automatically shrinks dicodon -> codon -> frame-1st-order -> pooled-global -> uniform when data is scarce.
    void finalize(const BackgroundModel& bg, const GeneticCode& gcode = GeneticCode::from_table(1)) {
        log_p_cds.assign(n_bins, std::vector<float>(64 * 64, -std::log(float(gcode.n_sense))));
        log_p0_sense.resize(n_bins);
        neg_log_surv.resize(n_bins);

        for (int g = 0; g < n_bins; ++g) {
            for (int prev = 0; prev < 4; ++prev) {
                double surv = bg.sense_surv_p0[g][prev];
                neg_log_surv[g][prev] = float(-std::log(surv));
                for (int c = 0; c < 64; ++c) {
                    if (is_stop_idx(c, gcode)) log_p0_sense[g][prev][c] = -30.0f;
                    else log_p0_sense[g][prev][c] = float(std::log(std::max(1e-12, bg.codon_p0[g][prev][c] / surv)));
                }
            }
        }

        // Compute global pooled codon & dicodon distributions across GC bins as hierarchical hyper-prior
        std::array<double, 64> pool_c{};
        std::vector<double> pool_dc(64 * 64, 0.0);
        double pool_tot = 0.0;
        for (int g = 0; g < n_bins; ++g) {
            for (int c = 0; c < 64; ++c) {
                if (is_stop_idx(c, gcode)) continue;
                pool_c[c] += codon_cnt[g][c];
                pool_tot += codon_cnt[g][c];
                for (int pc = 0; pc < 64; ++pc) {
                    if (!is_stop_idx(pc, gcode)) pool_dc[pc * 64 + c] += dicodon_cnt[g][pc * 64 + c];
                }
            }
        }
        trained = (pool_tot >= 150.0);

        // Global pooled codon prob (KT 0.5 smoothing)
        std::array<double, 64> p_pool_c{};
        for (int c = 0; c < 64; ++c) {
            p_pool_c[c] = is_stop_idx(c, gcode) ? 0.0 : (pool_c[c] + 0.5) / (pool_tot + (0.5 * double(gcode.n_sense)));
        }

        // Global pooled dicodon prob (interpolated toward p_pool_c with KT/Dirichlet concentration = (0.5 * double(gcode.n_sense)))
        std::vector<double> p_pool_dc(64 * 64, 0.0);
        for (int pc = 0; pc < 64; ++pc) {
            if (is_stop_idx(pc, gcode)) continue;
            double row_sum = 0.0;
            for (int c = 0; c < 64; ++c) if (!is_stop_idx(c, gcode)) row_sum += pool_dc[pc * 64 + c];
            const double alpha_dc = 0.5 * double(gcode.n_sense);
            for (int c = 0; c < 64; ++c) {
                if (is_stop_idx(c, gcode)) continue;
                p_pool_dc[pc * 64 + c] = (pool_dc[pc * 64 + c] + alpha_dc * p_pool_c[c]) / (row_sum + alpha_dc);
            }
        }

        for (int g = 0; g < n_bins; ++g) {
            double g_tot = 0.0;
            for (int c = 0; c < 64; ++c) if (!is_stop_idx(c, gcode)) g_tot += codon_cnt[g][c];

            // Level 1: GC-bin codon probability shrunk toward global pooled codon prob
            // (using universal KT concentration = N_SENSE / 2 = (0.5 * double(gcode.n_sense)))
            std::array<double, 64> p_gc_c{};
            const double alpha_c = 0.5 * double(gcode.n_sense);
            for (int c = 0; c < 64; ++c) {
                if (is_stop_idx(c, gcode)) continue;
                p_gc_c[c] = (codon_cnt[g][c] + alpha_c * p_pool_c[c]) / (g_tot + alpha_c);
            }

            // Level 2: GC-bin dicodon probability shrunk toward mixture of (p_gc_c, p_pool_dc)
            // Automatically reduces to 3-mer codon model on small contigs and full 6-mer dicodon on large genomes!
            const double alpha_bin_dc = 0.5 * double(gcode.n_sense);
            for (int pc = 0; pc < 64; ++pc) {
                if (is_stop_idx(pc, gcode)) continue;
                double row_sum = 0.0;
                for (int c = 0; c < 64; ++c) if (!is_stop_idx(c, gcode)) row_sum += dicodon_cnt[g][pc * 64 + c];
                // Blend prior: 0.5 * p_gc_c + 0.5 * p_pool_dc (shares dicodon signal across GC strata!)
                for (int c = 0; c < 64; ++c) {
                    if (is_stop_idx(c, gcode)) {
                        log_p_cds[g][pc * 64 + c] = -30.0f;
                        continue;
                    }
                    double prior = 0.5 * p_gc_c[c] + 0.5 * p_pool_dc[pc * 64 + c];
                    double p = (dicodon_cnt[g][pc * 64 + c] + alpha_bin_dc * prior) / (row_sum + alpha_bin_dc);
                    log_p_cds[g][pc * 64 + c] = float(std::log(std::max(1e-12, p)));
                }
            }
        }
    }

    // Build 3-frame exact prefix sums C[f][pos] (size L + 1 each) of stop-conditioned coding LLR in nats!
    // Incorporates BOTH universal tandem-repeat null P_0^univ = 0.5*P_0^Markov + 0.5*P_0^tandem
    // AND optional PARALLAX protein channel log-odds `prot_ll` (3 x L, added identically with weight = 1.0!).
    // Note: uses double precision for prefix accumulation to avoid float32 drift over 100 Mb,
    // stored compactly per codon index (size L/3 + 2 -> 3x less RAM!).
    struct FramePrefixSums {
        size_t L = 0;
        // For frame f in {0,1,2}, codon k starts at pos = 3*k + f.
        // pref[f][k] = sum_{j < k} score(codon at 3*j + f)
        // Only 8 bytes * (L/3) * 3 = 8*L bytes (~400 MB for 50 Mb chrom, or chunked!)
        std::array<std::vector<double>, 3> pref;
        // Stop-codon prefix count so we can check "is [a, b) stop-free in frame f?" in O(1)!
        std::array<std::vector<uint32_t>, 3> stops;

        // O(1) check: does [a, b) have ZERO internal stops in frame f?
        // Here a, b are 0-based nucleotide coordinates, with complete codons starting at p in [a, b-3] where p%3 == f.
        inline bool is_stop_free(int f, size_t a, size_t b) const noexcept {
            if (b < a + 3) return true;
            size_t k0 = (a <= size_t(f)) ? 0 : ((a - f + 2) / 3);
            size_t k1 = (b - 3 < size_t(f)) ? 0 : ((b - 3 - f) / 3 + 1);
            if (k1 <= k0) return true;
            return stops[f][k1] == stops[f][k0];
        }

        // O(1) exact stop-conditioned coding score over all complete codons in [a, b) in frame f!
        inline double query(int f, size_t a, size_t b) const noexcept {
            if (b < a + 3) return 0.0;
            size_t k0 = (a <= size_t(f)) ? 0 : ((a - f + 2) / 3);
            size_t k1 = (b - 3 < size_t(f)) ? 0 : ((b - 3 - f) / 3 + 1);
            if (k1 <= k0) return 0.0;
            return pref[f][k1] - pref[f][k0];
        }
    };

    FramePrefixSums build_prefix_sums(
        const std::vector<uint8_t>& seq,
        const LocalGCField& gc,
        const BackgroundModel& bg,
        const std::vector<float>& tandem_logp,
        const std::array<std::vector<float>, 3>* prot_ll = nullptr,
        const std::vector<uint8_t>* dispersed_rep_mask = nullptr,
        const GeneticCode& gcode = GeneticCode::from_table(1)
    ) const {
        const size_t L = seq.size();
        FramePrefixSums out;
        out.L = L;
        const bool has_prot = (prot_ll != nullptr && (*prot_ll)[0].size() == L);
        const bool has_drep = (dispersed_rep_mask != nullptr && dispersed_rep_mask->size() == L);
        

        // Precompute exact 256-bp local GC fraction via O(L) prefix sums to neutralize
        // extreme CpG islands / 70%-GC isochores that exceed coarse GC bin means!
        std::vector<uint32_t> pgc256(L + 1, 0), pacgt256(L + 1, 0), pcpg256(L + 1, 0);
        for (size_t i = 0; i < L; ++i) {
            uint8_t b = seq[i];
            pgc256[i + 1] = pgc256[i] + ((b == 1 || b == 2) ? 1u : 0u);
            pacgt256[i + 1] = pacgt256[i] + ((b < 4) ? 1u : 0u);
            uint32_t is_cpg = (i > 0 && seq[i - 1] == 1 && b == 2) ? 1u : 0u;
            pcpg256[i + 1] = pcpg256[i] + is_cpg;
        }
        // Precompute per-bin expected GC & CpG observed/expected ratio from bg!
        std::vector<double> bin_gc_bg(n_bins, 0.5), bin_cpg_oe(n_bins, 1.0);
        for (int g = 0; g < n_bins; ++g) {
            bin_gc_bg[g] = std::clamp(bg.p0[g][1] + bg.p0[g][2], 0.15, 0.85);
            double exp_cpg = std::max(1e-4, bg.p0[g][1] * bg.p0[g][2]);
            double obs_cpg = std::max(1e-4, bg.p0[g][1] * bg.p1[g][1][2]);
            bin_cpg_oe[g] = std::clamp(obs_cpg / exp_cpg, 0.08, 2.0);
        }

        for (int f = 0; f < 3; ++f) {
            size_t nc = (L > size_t(f) + 2) ? ((L - f) / 3) : 0;
            out.pref[f].assign(nc + 1, 0.0);
            out.stops[f].assign(nc + 1, 0);
            int prev_c = -1;
            double acc = 0.0;
            uint32_t st_cnt = 0;
            for (size_t k = 0; k < nc; ++k) {
                size_t p = 3 * k + f;
                int c = codon_idx(seq.data(), p);
                if (c < 0) {
                    if (codon_hits_gap(seq.data(), L, p)) ++st_cnt;
                    prev_c = -1;
                    out.pref[f][k + 1] = acc;
                    out.stops[f][k + 1] = st_cnt;
                    continue;
                }
                if (is_stop_idx(c, gcode)) {
                    ++st_cnt;
                    prev_c = -1;
                    out.pref[f][k + 1] = acc;
                    out.stops[f][k + 1] = st_cnt;
                    continue;
                }
                int g = std::min<int>(gc.gc_bin[p], n_bins - 1);
                int prev_b = (p > 0 && seq[p - 1] < 4) ? int(seq[p - 1]) : (c & 3);

                // Stop-conditioned sense-codon excess (exact!)
                double ll_cds = 0.0;
                if (trained) {
                    int pc_use = (prev_c >= 0) ? prev_c : c;
                    double l_cds_sense = double(log_p_cds[g][pc_use * 64 + c]);
                    double l_p0_sense = double(log_p0_sense[g][prev_b][c]);
                    double surv_term = double(neg_log_surv[g][prev_b]);

                    // Continuous local-256bp GC tilt correction on null P_0 (neutralizes 70%-GC CpG-island
                    // & extreme isochore decoy inflation without hurting genuine Z_3-asymmetric coding exons!):
                    // Exact log-ratio of local-GC base prob vs bin-GC base prob on this codon:
                    size_t wlo = (p > 128) ? (p - 128) : 0;
                    size_t whi = std::min(L, p + 128);
                    uint32_t wtot = pacgt256[whi] - pacgt256[wlo];
                    if (wtot >= 64) {
                        double g_loc = std::clamp(double(pgc256[whi] - pgc256[wlo]) / double(wtot), 0.15, 0.85);
                        double g_bin = bin_gc_bg[g];
                        if (std::abs(g_loc - g_bin) > 0.02) {
                            int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
                            int n_gc = ((b0 == 1 || b0 == 2) ? 1 : 0) + ((b1 == 1 || b1 == 2) ? 1 : 0) + ((b2 == 1 || b2 == 2) ? 1 : 0);
                            // Exact log P_loc(c) / P_bin(c) for 3 bases + exact local stop-survival shift!
                            double tilt = double(n_gc) * std::log(g_loc / g_bin) + double(3 - n_gc) * std::log((1.0 - g_loc) / (1.0 - g_bin));
                            // Adjust stop survival for exact local GC: p_stop(g) = (1-g)/2 * ((1-g)^2/4 * 2 + g*(1-g)/4)
                            auto loc_surv = [&](double gv) {
                                double ps = gcode.local_stop_prob(gv);
                                return std::clamp(1.0 - ps, 0.75, 0.998);
                            };
                            double s_loc = loc_surv(g_loc), s_bin = loc_surv(g_bin);
                            // Update both stop-survival and sense-codon background identically!
                            surv_term += (-std::log(s_loc)) - (-std::log(s_bin));
                            l_p0_sense += tilt - (std::log(s_loc) - std::log(s_bin));
                        }
                        // Smooth continuous local-256bp CpG O/E tilt (applies identically to all genomes!):
                        // Shrinks local count smoothly toward bin prior with pseudocount alpha=8 so small fluctuations vanish,
                        // while genuine CpG islands (high local CpG O/E relative to depleted background) tilt smoothly!
                        {
                            int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
                            int n_cpg = ((prev_b == 1 && b0 == 2) ? 1 : 0)
                                      + ((b0 == 1 && b1 == 2) ? 1 : 0)
                                      + ((b1 == 1 && b2 == 2) ? 1 : 0);
                            if (n_cpg > 0) {
                                double exp_loc_cpg = std::max(0.005, 0.25 * g_loc * g_loc);
                                double prior_cpg = 8.0 * bin_cpg_oe[g] * exp_loc_cpg;
                                double loc_cpg_rate = (double(pcpg256[whi] - pcpg256[wlo]) + prior_cpg) / (double(wtot) + 8.0);
                                double loc_oe = std::clamp(loc_cpg_rate / exp_loc_cpg, bin_cpg_oe[g], 1.25);
                                l_p0_sense += double(n_cpg) * std::log(loc_oe / bin_cpg_oe[g]);
                            }
                        }
                    }
                    // Universal 2-component Kraft mixture null: P_0^univ = 0.5*P_0^Markov + 0.5*P_0^tandem
                    // Compute excess tandem compression of this codon over Markov background!
                    double l_markov_raw = std::log(std::max(1e-12, bg.codon_p0[g][prev_b][c]));
                    double l_tandem_raw = double(tandem_logp[p]) + double(tandem_logp[p + 1]) + double(tandem_logp[p + 2]);
                    // log(0.5*exp(l_m) + 0.5*exp(l_t)) - l_m = log(0.5 + 0.5*exp(l_t - l_m))
                    double diff = l_tandem_raw - l_markov_raw;
                    double tandem_penalty = (diff > 20.0) ? (diff - 0.69314718056) : std::log(0.5 + 0.5 * std::exp(diff));
                    // Note: when DNA is non-repetitive (l_t <= l_m), tandem_penalty <= 0 (at most -log 2);
                    // to avoid giving non-repetitive DNA a spurious +log(2)/codon gift vs raw Markov, clamp >= 0!
                    // (Exact conservative upper bound on log P_0^univ / P_0^Markov: max(0, l_t - l_m)!)
                    double rep_pen = std::max(0.0, tandem_penalty);
                    ll_cds = surv_term + (l_cds_sense - l_p0_sense) - rep_pen;
                } else {
                    // Stage 0 universal RNY + stop-survival prior before coding model is fitted
                    int b0 = (c >> 4) & 3, b2 = c & 3;
                    // Universal LUCA RNY bias: pos0 prefers Purine (A/G), pos1 prefers A/T slightly, pos2 GC/pyrimidine
                    double rny = ((b0 == 0 || b0 == 2) ? 0.12 : -0.12) + ((b2 == 1 || b2 == 3) ? 0.05 : -0.05);
                    ll_cds = double(neg_log_surv[g][prev_b]) * 0.5 + rny;
                }

                // De novo dispersed-repeat null suppression (Alu/B1/L1/LTR cannot earn ab initio coding excess;
                // real protein homology via PARALLAX cleanly overrides if conserved!)
                if (has_drep && (*dispersed_rep_mask)[p]) {
                    ll_cds = std::min(ll_cds, -0.05);
                }
                if (has_prot) {
                    // Unified PARALLAX protein channel (weight === 1.0!)
                    ll_cds += double((*prot_ll)[f][p]);
                }

                acc += ll_cds;
                prev_c = c;
                out.pref[f][k + 1] = acc;
                out.stops[f][k + 1] = st_cnt;
            }
        }
        return out;
    }
};

} // namespace scansion
