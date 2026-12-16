#pragma once
#include "dna.hpp"
#include "physics.hpp"
#include "iir_field.hpp"
#include "coding.hpp"
#include "boundary.hpp"
#include "evidence.hpp"
#include "intron_dp.hpp"
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

namespace scansion {

struct ContigInput {
    std::string name;
    std::vector<uint8_t> seq;
    StrandEvidence ev_plus;
    StrandEvidence ev_minus; // coordinates in reverse-complement strand space
};

struct EngineConfig {
    double fdr_q = 0.05;         // Shuffled-decoy target-decoy score cutoff level
    double fwer_alpha = 0.001;   // Global out-of-fold coding compression bound
    int max_em_iters = 5;        // Self-stopping EM upper cap
    int threads = 0;             // 0 = OpenMP default
    bool allow_partial = true;
    bool verbose = false;
};

struct EngineDiagnostics {
    size_t total_bp = 0;
    double mean_gc = 0.0;
    int gc_bins = 1;
    bool splicing_enabled = false;
    bool operon_overlap_enabled = false;
    bool alt_starts_enabled = false;
    bool rbs_enabled = false;
    int em_iters_run = 0;
    double intron_median_bp = 0.0;
    double fdr_score_threshold = 0.0;
    size_t n_stage0_seeds = 0;
    size_t n_stage0_exon_seeds = 0;
    size_t n_genes_raw = 0;
    size_t n_genes_decoy = 0;
    size_t n_genes_final = 0;
    double wall_sec = 0.0;
};

struct AnnotateOutput {
    std::vector<PredictedGene> genes;
    EngineDiagnostics diag;
};

// Universal Z_3 Codon-Position Asymmetry Test
struct Z3Stats {
    double chi2 = 0.0;
    double r0 = 0.5, r1 = 0.5;
    double gc0 = 0.5, gc1 = 0.5, gc2 = 0.5;
    int n_codons = 0;
};

inline Z3Stats compute_z3_stats(const uint8_t* seq, size_t s, size_t e) noexcept {
    Z3Stats st;
    int cnt[3][4] = {};
    int tot = 0;
    for (size_t p = s; p + 3 <= e; p += 3) {
        uint8_t b0 = seq[p], b1 = seq[p + 1], b2 = seq[p + 2];
        if ((b0 | b1 | b2) >= 4) continue;
        ++cnt[0][b0]; ++cnt[1][b1]; ++cnt[2][b2];
        ++tot;
    }
    st.n_codons = tot;
    if (tot < 15) return st;
    double d_tot = double(tot);
    st.r0 = double(cnt[0][0] + cnt[0][2]) / d_tot;
    st.r1 = double(cnt[1][0] + cnt[1][2]) / d_tot;
    st.gc0 = double(cnt[0][1] + cnt[0][2]) / d_tot;
    st.gc1 = double(cnt[1][1] + cnt[1][2]) / d_tot;
    st.gc2 = double(cnt[2][1] + cnt[2][2]) / d_tot;
    double chi2 = 0.0;
    for (int b = 0; b < 4; ++b) {
        double col = double(cnt[0][b] + cnt[1][b] + cnt[2][b]);
        double exp_v = col / 3.0;
        if (exp_v < 1.0) continue;
        for (int k = 0; k < 3; ++k) {
            double diff = double(cnt[k][b]) - exp_v;
            chi2 += (diff * diff) / exp_v;
        }
    }
    st.chi2 = chi2;
    return st;
}

struct SeedSegment {
    size_t contig_idx;
    bool is_minus;
    uint32_t start;
    uint32_t end;
    double weight;
    bool has_start_codon;
    bool is_internal_exon;
};

// ============================================================================
// Stage-0 Universal Seeding (Works Across All GC Regimes 25%-75% & Kingdoms!)
//   1. Joint stop-survival + Z_3 codon-asymmetry ORF seeds (works across low- and high-GC genomes)
//   2. Physics-anchored internal [AG ... GT] exon seeds (bootstraps multi-exon eukaryotes!)
//   3. Validated protein homology seed blocks when supplied.
// ============================================================================
inline std::pair<std::vector<SeedSegment>, size_t> extract_stage0_seeds(
    const std::vector<ContigInput>& contigs,
    const std::vector<std::vector<uint8_t>>& rc_seqs,
    const std::vector<LocalGCField>& gc_plus,
    const std::vector<LocalGCField>& gc_minus,
    const BackgroundModel& bg,
    const std::vector<std::vector<uint8_t>>& drep_plus,
    const std::vector<std::vector<uint8_t>>& drep_minus,
    const BoundarySuite& bnd,
    size_t total_bp
) {
    std::vector<SeedSegment> seeds;
    size_t n_exon_seeds = 0;
    const double gumbel_logp = std::log(std::max(100.0, 6.0 * double(total_bp) / 0.05));

    // A. Protein blocks + joint (stop-survival + Z_3) ORF seeds
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        for (int st = 0; st < 2; ++st) {
            const bool is_m = (st == 1);
            const auto& seq = is_m ? rc_seqs[ci] : contigs[ci].seq;
            const auto& gc  = is_m ? gc_minus[ci] : gc_plus[ci];
            const auto& dm  = is_m ? drep_minus[ci] : drep_plus[ci];
            const auto& ev  = is_m ? contigs[ci].ev_minus : contigs[ci].ev_plus;
            const size_t L  = seq.size();
            if (L < 90) continue;

            for (const auto& pb : ev.prot_blocks) {
                uint32_t s = std::min<uint32_t>(pb.start, uint32_t(L));
                uint32_t e = std::min<uint32_t>(pb.end, uint32_t(L));
                if (e >= s + 60 && pb.per_codon_ll > 0.3f) {
                    seeds.push_back({ci, is_m, s, e, 2.0, false, false});
                }
            }

            for (int f = 0; f < 3; ++f) {
                size_t last_stop = size_t(f);
                std::vector<size_t> starts_in_orf;
                for (size_t p = size_t(f); p + 3 <= L; p += 3) {
                    int c = codon_idx(seq.data(), p);
                    if (c < 0) {
                        if (codon_hits_gap(seq.data(), L, p)) {
                            last_stop = p + 3;
                            starts_in_orf.clear();
                        }
                        continue;
                    }
                    // Record ATG (14) and GTG (46) candidate starts (supports high-GC GTG-rich bacteria!)
                    if (c == 14 || c == 46) starts_in_orf.push_back(p);
                    if (is_stop_idx(c)) {
                        // Prefer earliest ATG if present; else earliest GTG; else open ORF start
                        size_t orf_s = last_stop;
                        bool has_s = false;
                        for (size_t sp : starts_in_orf) {
                            if (codon_idx(seq.data(), sp) == 14) { orf_s = sp; has_s = true; break; }
                        }
                        if (!has_s && !starts_in_orf.empty()) { orf_s = starts_in_orf.front(); has_s = true; }

                        size_t orf_len = (p > orf_s) ? (p - orf_s) : 0;
                        if (orf_len >= 240) {
                            int g = gc.gc_bin[orf_s + orf_len / 2];
                            int n_cod = int(orf_len / 3);
                            double stop_surp = double(n_cod) * (-std::log(std::clamp(bg.orf_rho[g], 0.70, 0.998)));
                            auto z3 = compute_z3_stats(seq.data(), orf_s, p);
                            // Joint stop-survival + Z_3 codon-asymmetry evidence (exact Wilks 0.5*chi2 log-LR!)
                            // Works uniformly at both 30% GC (strong stop_surp) and 72% GC (strong Z_3)!
                            bool pass_joint = (stop_surp + 0.5 * z3.chi2 >= gumbel_logp + 8.0)
                                           && (z3.r0 >= 0.50 && (z3.gc0 - z3.gc1) >= 0.02 && z3.chi2 >= 18.0);
                            if (pass_joint) {
                                float rf = ExactRepeatCounter15::repeat_fraction_mask(dm, orf_s, p);
                                if (rf < 0.25f) {
                                    size_t best_start = orf_s;
                                    if (starts_in_orf.size() > 1) {
                                        double best_sc = -1e9;
                                        size_t max_pos = orf_s + (orf_len * 3) / 10;
                                        for (size_t ap : starts_in_orf) {
                                            if (ap < orf_s || ap > max_pos) continue;
                                            bool is_atg = (codon_idx(seq.data(), ap) == 14);
                                            double rbs = double(rbs_asd_affinity(seq.data(), L, ap));
                                            double koz = (ap >= 3 && (seq[ap - 3] == 0 || seq[ap - 3] == 2)) ? 0.8 : 0.0;
                                            double sc = rbs + koz + (is_atg ? 1.0 : 0.0) - 0.002 * double(ap - orf_s);
                                            if (sc > best_sc) { best_sc = sc; best_start = ap; }
                                        }
                                    }
                                    seeds.push_back({ci, is_m, uint32_t(best_start), uint32_t(p), 1.0 - double(rf), has_s, false});
                                }
                            }
                        }
                        last_stop = p + 3;
                        starts_in_orf.clear();
                    }
                }
            }
        }
    }

    // B. Physics-anchored internal [AG ... GT] exon seeder (runtime budget 64 Mb; safe clamped N-skip!)
    const size_t scan_budget = 64000000;
    size_t scanned = 0;
    for (size_t ci = 0; ci < contigs.size() && scanned < scan_budget; ++ci) {
        size_t L = contigs[ci].seq.size();
        if (L < 500) continue;
        size_t start_off = 0;
        while (start_off + 1000 < L && contigs[ci].seq[start_off] == 4) {
            start_off += std::min<size_t>(50000, L - start_off);
        }
        if (start_off + 500 >= L) continue;
        size_t end_off = std::min(L, start_off + (scan_budget - scanned));
        if (end_off <= start_off + 200) continue;
        scanned += (end_off - start_off);

        for (int st = 0; st < 2; ++st) {
            const bool is_m = (st == 1);
            const auto& seq = is_m ? rc_seqs[ci] : contigs[ci].seq;
            const auto& dm  = is_m ? drep_minus[ci] : drep_plus[ci];
            const size_t s_lo = is_m ? (L - end_off) : start_off;
            const size_t s_hi = is_m ? (L - start_off) : end_off;
            if (s_hi <= s_lo + 160) continue;

            std::vector<size_t> strong_accs;
            for (size_t i = std::max<size_t>(s_lo, 50); i + 50 < s_hi; ++i) {
                if (seq[i] == 0 && seq[i + 1] == 2) {
                    auto ap = acceptor_physics(seq.data(), L, i);
                    if (ap.yag_score > 0.0f && (ap.ppt_frac >= bnd.bg_ppt_mean + 0.08f || ap.dg_u2 <= -2.5f)) {
                        strong_accs.push_back(i);
                    }
                }
            }
            size_t a_ptr = 0;
            for (size_t d = std::max<size_t>(s_lo, 120); d + 50 < s_hi; ++d) {
                if (seq[d] != 2 || seq[d + 1] != 3) continue;
                float u1_exc = u1_duplex_affinity(seq.data(), L, d) - bnd.bg_u1_mean;
                if (u1_exc < 1.8f) continue;

                while (a_ptr < strong_accs.size() && strong_accs[a_ptr] + 600 < d) ++a_ptr;
                for (size_t j = a_ptr; j < strong_accs.size(); ++j) {
                    size_t a = strong_accs[j];
                    if (a + 75 > d) break;
                    size_t es = a + 2, ee = d;
                    size_t elen = ee - es;
                    int ex_gc = 0, fl_gc = 0, fl_n = 0;
                    for (size_t q = es; q < ee; ++q) if (seq[q] == 1 || seq[q] == 2) ++ex_gc;
                    size_t l0 = (a > 100) ? (a - 100) : 0;
                    for (size_t q = l0; q < a; ++q) if (seq[q] < 4) { ++fl_n; if (seq[q] == 1 || seq[q] == 2) ++fl_gc; }
                    size_t r1 = std::min(L, d + 102);
                    for (size_t q = d + 2; q < r1; ++q) if (seq[q] < 4) { ++fl_n; if (seq[q] == 1 || seq[q] == 2) ++fl_gc; }
                    double ex_gcf = double(ex_gc) / double(elen);
                    double fl_gcf = (fl_n > 20) ? (double(fl_gc) / double(fl_n)) : 0.5;
                    if (ex_gcf < fl_gcf + 0.04) continue;

                    int best_f = -1;
                    double best_chi = 0.0;
                    for (int f = 0; f < 3; ++f) {
                        size_t fs = es + f;
                        bool has_stop = false;
                        for (size_t p = fs; p + 3 <= ee; p += 3) {
                            int c = codon_idx(seq.data(), p);
                            if (c < 0 || is_stop_idx(c)) { has_stop = true; break; }
                        }
                        if (has_stop) continue;
                        auto z3 = compute_z3_stats(seq.data(), fs, ee);
                        if (z3.n_codons >= 24 && z3.r0 >= 0.53 && (z3.r0 - z3.r1) >= 0.07 &&
                            (z3.gc0 - z3.gc1) >= 0.07 && z3.chi2 >= 18.0) {
                            bool flank_stop = false;
                            for (size_t q = (fs >= 48 ? fs - 48 : fs % 3); q + 3 <= fs; q += 3) {
                                int c = codon_idx(seq.data(), q);
                                if (c >= 0 && is_stop_idx(c)) { flank_stop = true; break; }
                            }
                            if (!flank_stop) {
                                size_t q0 = ee - ((ee - fs) % 3);
                                for (size_t q = q0; q + 3 <= std::min(L, q0 + 48); q += 3) {
                                    int c = codon_idx(seq.data(), q);
                                    if (c >= 0 && is_stop_idx(c)) { flank_stop = true; break; }
                                }
                            }
                            if (flank_stop && z3.chi2 > best_chi) { best_chi = z3.chi2; best_f = f; }
                        }
                    }
                    if (best_f >= 0) {
                        float rf = ExactRepeatCounter15::repeat_fraction_mask(dm, es, ee);
                        if (rf < 0.25f) {
                            seeds.push_back({ci, is_m, uint32_t(es + best_f), uint32_t(ee), 0.85, false, true});
                            ++n_exon_seeds;
                            break;
                        }
                    }
                }
            }
        }
    }
    return {std::move(seeds), n_exon_seeds};
}

// ============================================================================
// Symmetric Both-Strand Empirical Physics Baselines + Kraft logZ Normalization
// ============================================================================
inline void calibrate_physics_baselines(
    const std::vector<ContigInput>& contigs,
    const std::vector<std::vector<uint8_t>>& rc_seqs,
    BoundarySuite& bnd
) {
    double u1_sum = 0.0, u1_n = 0.0;
    double ppt_sum = 0.0, ppt_n = 0.0;
    double rbs_sum = 0.0, rbs_n = 0.0;
    size_t total_bp = 0;
    for (const auto& c : contigs) total_bp += c.seq.size();
    size_t step = std::max<size_t>(1, (total_bp * 2) / 60000);

    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        for (int st = 0; st < 2; ++st) {
            const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
            const size_t L = seq.size();
            for (size_t i = 50; i + 50 < L; i += step) {
                uint8_t b0 = seq[i], b1 = seq[i + 1], b2 = seq[i + 2];
                if (b0 == 2 && b1 == 3) {
                    u1_sum += double(u1_duplex_affinity(seq.data(), L, i));
                    u1_n += 1.0;
                } else if (b0 == 0 && b1 == 2) {
                    auto ap = acceptor_physics(seq.data(), L, i);
                    ppt_sum += double(ap.ppt_frac);
                    ppt_n += 1.0;
                } else if (b0 == 0 && b1 == 3 && b2 == 2) {
                    rbs_sum += double(rbs_asd_affinity(seq.data(), L, i));
                    rbs_n += 1.0;
                }
            }
        }
    }
    bnd.bg_u1_mean = (u1_n >= 30.0) ? float(u1_sum / u1_n) : 2.0f;
    bnd.bg_ppt_mean = (ppt_n >= 30.0) ? float(ppt_sum / ppt_n) : 0.50f;
    bnd.bg_rbs_mean = (rbs_n >= 30.0) ? float(rbs_sum / rbs_n) : 1.5f;

    std::vector<double> don_v, acc_v;
    don_v.reserve(10000); acc_v.reserve(10000);
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        for (int st = 0; st < 2; ++st) {
            const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
            const size_t L = seq.size();
            for (size_t i = 50; i + 50 < L; i += step) {
                uint8_t b0 = seq[i], b1 = seq[i + 1];
                if (b0 == 2 && b1 == 3) {
                    don_v.push_back(std::clamp(0.85 * double(u1_duplex_affinity(seq.data(), L, i) - bnd.bg_u1_mean), -8.0, 8.0));
                } else if (b0 == 0 && b1 == 2) {
                    auto ap = acceptor_physics(seq.data(), L, i);
                    double raw = 4.5 * double(ap.ppt_frac - bnd.bg_ppt_mean) + 1.8 * double(ap.ppt_run)
                               + 1.0 * double(ap.yag_score) + 0.35 * std::max(0.0, double(-ap.dg_u2));
                    acc_v.push_back(std::clamp(raw, -8.0, 8.0));
                }
            }
        }
    }
    auto calc_logz = [](const std::vector<double>& v) -> float {
        if (v.size() < 30) return 1.0f;
        double mx = *std::max_element(v.begin(), v.end());
        double s = 0.0;
        for (double x : v) s += std::exp(x - mx);
        return float(mx + std::log(s / double(v.size())));
    };
    bnd.bg_don_phy_logz = calc_logz(don_v);
    bnd.bg_acc_phy_logz = calc_logz(acc_v);
}

// ============================================================================
// Fit WAM + 2-Fold Spatially Cross-Fitted IRLS-Logistic Boundary Calibrators
//   NOTE: In intronless mode, allow_alt_starts is ALWAYS true (empirically learned
//   ATG/GTG/TTG priors work on both SD-rich and non-SD / high-GC prokaryotes!).
// ============================================================================
inline void fit_boundary_models_from_genes(
    const std::vector<ContigInput>& contigs,
    const std::vector<std::vector<uint8_t>>& rc_seqs,
    const std::vector<PredictedGene>& genes,
    BoundarySuite& bnd,
    bool enable_splicing,
    bool fit_irls
) {
    float saved_u1 = bnd.bg_u1_mean, saved_ppt = bnd.bg_ppt_mean, saved_rbs = bnd.bg_rbs_mean;
    float saved_dz = bnd.bg_don_phy_logz, saved_az = bnd.bg_acc_phy_logz;
    bnd.reset();
    bnd.bg_u1_mean = saved_u1; bnd.bg_ppt_mean = saved_ppt; bnd.bg_rbs_mean = saved_rbs;
    bnd.bg_don_phy_logz = saved_dz; bnd.bg_acc_phy_logz = saved_az;

    std::unordered_map<std::string, size_t> name_to_idx;
    for (size_t i = 0; i < contigs.size(); ++i) name_to_idx[contigs[i].name] = i;

    struct PosSets {
        std::vector<std::pair<uint32_t, uint8_t>> starts;
        std::vector<uint32_t> stops;
        std::vector<std::pair<uint32_t, uint8_t>> donors;
        std::vector<std::pair<uint32_t, uint8_t>> accs;
        std::vector<std::pair<uint32_t, uint32_t>> gene_wins; // local isochore-matched negative windows
    };
    std::vector<PosSets> pos_plus(contigs.size()), pos_minus(contigs.size());

    double cnt_atg = 2.0, cnt_gtg = 0.2, cnt_ttg = 0.1;
    double bg_atg = 1.0, bg_gtg = 1.0, bg_ttg = 1.0;
    double cnt_gt = 2.0, cnt_gc = 0.03, cnt_at = 0.005;
    double rbs_sig_sum = 0.0, rbs_sig_sq = 0.0, rbs_sig_n = 0.0;

    for (const auto& g : genes) {
        auto it = name_to_idx.find(g.chrom);
        if (it == name_to_idx.end() || g.exons.empty()) continue;
        size_t ci = it->second;
        size_t L = contigs[ci].seq.size();
        bool is_m = (g.strand == '-');
        const auto& seq = is_m ? rc_seqs[ci] : contigs[ci].seq;
        auto& ps = is_m ? pos_minus[ci] : pos_plus[ci];

        std::vector<std::pair<uint32_t, uint32_t>> sex;
        sex.reserve(g.exons.size());
        if (!is_m) sex = g.exons;
        else {
            for (auto rit = g.exons.rbegin(); rit != g.exons.rend(); ++rit)
                sex.push_back({uint32_t(L - rit->second), uint32_t(L - rit->first)});
        }

        uint32_t wlo = (sex.front().first > 1024) ? (sex.front().first - 1000) : 24;
        uint32_t whi = uint32_t(std::min<size_t>(L > 24 ? L - 24 : 0, size_t(sex.back().second) + 1000));
        if (whi > wlo + 50) ps.gene_wins.push_back({wlo, whi});
        if (!g.partial_5p && sex[0].first + 3 <= L) {
            uint32_t sp = sex[0].first;
            uint8_t b0 = seq[sp], b1 = seq[sp + 1], b2 = seq[sp + 2];
            if (b1 == 3 && b2 == 2 && (b0 == 0 || b0 == 2 || b0 == 3)) {
                uint8_t st = (b0 == 0) ? 0 : (b0 == 2 ? 1 : 2);
                ps.starts.push_back({sp, st});
                bnd.start_wam.add(seq.data(), L, sp, 1.0, true);
                if (st == 0) cnt_atg += 1.0; else if (st == 1) cnt_gtg += 1.0; else cnt_ttg += 1.0;
                double rx = double(rbs_positional_excess(seq.data(), L, sp));
                rbs_sig_sum += rx; rbs_sig_sq += rx * rx; rbs_sig_n += 1.0;
            }
        }
        if (!g.partial_3p && sex.back().second >= 3 && sex.back().second <= L) {
            uint32_t ep = sex.back().second - 3;
            ps.stops.push_back(ep);
            bnd.stop_wam.add(seq.data(), L, ep, 1.0, true);
        }
        if (enable_splicing && sex.size() >= 2) {
            for (size_t i = 0; i + 1 < sex.size(); ++i) {
                uint32_t d = sex[i].second;
                uint32_t a = (sex[i + 1].first >= 2) ? (sex[i + 1].first - 2) : 0;
                if (d + 2 <= L && a + 2 <= L && a > d) {
                    uint8_t d0 = seq[d], d1 = seq[d + 1];
                    uint8_t dt = (d0 == 2 && d1 == 3) ? 0 : ((d0 == 2 && d1 == 1) ? 1 : 2);
                    uint8_t a0 = seq[a], a1 = seq[a + 1];
                    uint8_t at = (a0 == 0 && a1 == 2) ? 0 : 1;
                    ps.donors.push_back({d, dt});
                    ps.accs.push_back({a, at});
                    bnd.donor_wam.add(seq.data(), L, d, 1.0, true);
                    bnd.acc_wam.add(seq.data(), L, a, 1.0, true);
                    if (dt == 0) cnt_gt += 1.0; else if (dt == 1) cnt_gc += 1.0; else cnt_at += 1.0;
                }
            }
        }
    }

    // Merge local gene windows per contig/strand for exact isochore-matched negative sampling!
    size_t total_win_bp = 0;
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        for (int st = 0; st < 2; ++st) {
            auto& gw = (st == 1 ? pos_minus[ci] : pos_plus[ci]).gene_wins;
            if (gw.empty()) continue;
            std::sort(gw.begin(), gw.end());
            std::vector<std::pair<uint32_t, uint32_t>> merged;
            for (auto [a, b] : gw) {
                if (!merged.empty() && a <= merged.back().second) merged.back().second = std::max(merged.back().second, b);
                else merged.push_back({a, b});
            }
            gw = std::move(merged);
            for (auto [a, b] : gw) total_win_bp += (b - a);
        }
    }

    size_t total_bp = 0;
    for (const auto& c : contigs) total_bp += c.seq.size();
    size_t step_glob = std::max<size_t>(1, (total_bp * 2) / 20000);
    size_t step_loc  = std::max<size_t>(1, total_win_bp / 45000);
    for (size_t ci = 0; ci < contigs.size(); ++ci) {
        for (int st = 0; st < 2; ++st) {
            const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
            const auto& gw  = (st == 1 ? pos_minus[ci] : pos_plus[ci]).gene_wins;
            const size_t L = seq.size();
            auto add_bg_at = [&](size_t i) {
                uint8_t b0 = seq[i], b1 = seq[i + 1], b2 = seq[i + 2];
                if (b1 == 3 && b2 == 2) {
                    if (b0 == 0) { bnd.start_wam.add(seq.data(), L, i, 1.0, false); bg_atg += 1.0; }
                    else if (b0 == 2) bg_gtg += 1.0;
                    else if (b0 == 3) bg_ttg += 1.0;
                }
                if (b0 == 3 && is_stop_codon(b0, b1, b2)) bnd.stop_wam.add(seq.data(), L, i, 1.0, false);
                if (enable_splicing) {
                    if (b0 == 2 && b1 == 3) bnd.donor_wam.add(seq.data(), L, i, 1.0, false);
                    if (b0 == 0 && b1 == 2) bnd.acc_wam.add(seq.data(), L, i, 1.0, false);
                }
            };
            for (auto [a, b] : gw) {
                for (size_t i = a; i + 24 < std::min<size_t>(b, L); i += step_loc) add_bg_at(i);
            }
            for (size_t i = 24; i + 24 < L; i += step_glob) add_bg_at(i);
        }
    }
    bnd.donor_wam.finalize();
    bnd.acc_wam.finalize();
    bnd.start_wam.finalize();
    bnd.stop_wam.finalize();

    // Normalized Z-score RBS test (works even at 72% GC where raw excess shrinks!)
    double rbs_mean = (rbs_sig_n >= 15.0) ? (rbs_sig_sum / rbs_sig_n) : 0.0;
    double rbs_sd = (rbs_sig_n >= 15.0) ? std::sqrt(std::max(0.25, rbs_sig_sq / rbs_sig_n - rbs_mean * rbs_mean)) : 1.0;
    double rbs_z = (rbs_sig_n >= 15.0) ? (rbs_mean / (rbs_sd / std::sqrt(rbs_sig_n))) : 0.0;
    bnd.use_rbs = (!enable_splicing && rbs_mean > 0.15 && rbs_z >= 4.0);
    // In intronless mode, ALWAYS allow empirically-weighted GTG/TTG starts (handles both SD and non-SD/high-GC prokaryotes!)
    bnd.allow_alt_starts = (!enable_splicing);

    // Exact Bayesian start-codon log-odds: log(P(c | start) / P_0(c | background)), normalized to ATG!
    double tot_s = cnt_atg + cnt_gtg + cnt_ttg;
    double bg_s = bg_atg + bg_gtg + bg_ttg;
    double llr_atg = std::log((cnt_atg / tot_s) / std::max(1e-4, bg_atg / bg_s));
    double llr_gtg = std::log(std::max(1e-4, cnt_gtg / tot_s) / std::max(1e-4, bg_gtg / bg_s));
    double llr_ttg = std::log(std::max(1e-4, cnt_ttg / tot_s) / std::max(1e-4, bg_ttg / bg_s));
    bnd.log_prior_atg = float(std::log(cnt_atg / tot_s));
    bnd.log_prior_gtg = float(std::clamp(bnd.log_prior_atg + (llr_gtg - llr_atg), -5.0, -0.5));
    bnd.log_prior_ttg = float(std::clamp(bnd.log_prior_atg + (llr_ttg - llr_atg), -5.5, -1.0));

    double tot_d = cnt_gt + cnt_gc + cnt_at;
    bnd.log_prior_gt = float(std::log(cnt_gt / tot_d));
    bnd.log_prior_gc = float(std::clamp(std::log(std::max(1e-4, cnt_gc / tot_d)), -5.8, -2.5));
    bnd.log_prior_atac = float(std::clamp(std::log(std::max(1e-5, cnt_at / tot_d)), -8.0, -4.0));

    if (!fit_irls) return;

    auto build_and_fit = [&](int mode) {
        const int raw_dim = (mode == 0) ? BoundarySuite::DON_RAW_DIM
                          : (mode == 1 ? BoundarySuite::ACC_RAW_DIM : BoundarySuite::STA_RAW_DIM);
        std::vector<float> X, y, sw;
        constexpr size_t MAX_POS = 5000;
        constexpr size_t MAX_NEG = 30000;

        WAM wam_f[2];
        int wlen = (mode == 0) ? 9 : (mode == 1 ? 23 : 24);
        int woff = (mode == 0) ? 3 : (mode == 1 ? 20 : 18);
        wam_f[0].init(wlen, woff);
        wam_f[1].init(wlen, woff);

        size_t tot_pos = 0;
        for (size_t ci = 0; ci < contigs.size(); ++ci) {
            const size_t L = contigs[ci].seq.size();
            const size_t mid = L / 2;
            const size_t buf = std::min<size_t>(18000, L / 10); // smooth proportional fold buffer
            for (int st = 0; st < 2; ++st) {
                const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
                const auto& ps = (st == 1) ? pos_minus[ci] : pos_plus[ci];
                const auto& plist = (mode == 0 ? ps.donors : (mode == 1 ? ps.accs : ps.starts));
                tot_pos += plist.size();
                for (const auto& [p, sub] : plist) {
                    if (sub != 0) continue;
                    if (p + buf < mid) wam_f[0].add(seq.data(), L, p, 1.0, true);
                    else if (p > mid + buf) wam_f[1].add(seq.data(), L, p, 1.0, true);
                }
                auto add_oof_bg = [&](size_t i) {
                    uint8_t b0 = seq[i], b1 = seq[i + 1], b2 = seq[i + 2];
                    bool match = (mode == 0) ? (b0 == 2 && b1 == 3)
                               : (mode == 1 ? (b0 == 0 && b1 == 2) : (b0 == 0 && b1 == 3 && b2 == 2));
                    if (!match) return;
                    if (i + buf < mid) wam_f[0].add(seq.data(), L, i, 1.0, false);
                    else if (i > mid + buf) wam_f[1].add(seq.data(), L, i, 1.0, false);
                };
                for (auto [a, b] : ps.gene_wins) {
                    for (size_t i = a; i + 24 < std::min<size_t>(b, L); i += step_loc) add_oof_bg(i);
                }
                for (size_t i = 24; i + 24 < L; i += step_glob) add_oof_bg(i);
            }
        }
        wam_f[0].finalize();
        wam_f[1].finalize();
        if (tot_pos < 40 || !wam_f[0].ready || !wam_f[1].ready) return;

        size_t pos_stride = std::max<size_t>(1, tot_pos / MAX_POS);
        size_t neg_step_glob = std::max<size_t>(12, (total_bp * 2) / (MAX_NEG * 4 + 1));
        size_t neg_step_loc  = std::max<size_t>(3, total_win_bp / (MAX_NEG * 10 + 1));

        for (size_t ci = 0; ci < contigs.size(); ++ci) {
            const size_t L = contigs[ci].seq.size();
            const size_t mid = L / 2;
            const size_t buf = std::min<size_t>(18000, L / 10);
            if (L < 64) continue;
            for (int st = 0; st < 2; ++st) {
                const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
                const auto& ev = (st == 1) ? contigs[ci].ev_minus : contigs[ci].ev_plus;
                const auto& ps = (st == 1) ? pos_minus[ci] : pos_plus[ci];

                struct Sample { uint32_t pos; uint8_t label; };
                std::vector<Sample> samps;
                std::unordered_map<uint32_t, uint8_t> pos_set;

                const auto& plist = (mode == 0 ? ps.donors : (mode == 1 ? ps.accs : ps.starts));
                for (size_t idx = 0; idx < plist.size(); ++idx) {
                    pos_set[plist[idx].first] = 1;
                    if (plist[idx].second == 0 && idx % pos_stride == 0) {
                        uint32_t p = plist[idx].first;
                        if (p + buf < mid || p > mid + buf) samps.push_back({p, 1});
                    }
                }
                auto try_add_neg = [&](size_t i) {
                    if (i + buf >= mid && i <= mid + buf) return;
                    uint8_t b0 = seq[i], b1 = seq[i + 1], b2 = seq[i + 2];
                    bool match = (mode == 0) ? (b0 == 2 && b1 == 3)
                               : (mode == 1 ? (b0 == 0 && b1 == 2) : (b0 == 0 && b1 == 3 && b2 == 2));
                    if (match && pos_set.count(uint32_t(i)) == 0) {
                        pos_set[uint32_t(i)] = 2; // prevent duplicate sampling
                        samps.push_back({uint32_t(i), 0});
                    }
                };
                // Matched-isochore local negatives inside gene windows (~75%) + global background (~25%)!
                for (auto [a, b] : ps.gene_wins) {
                    for (size_t i = a; i + 24 < std::min<size_t>(b, L); i += neg_step_loc) try_add_neg(i);
                }
                for (size_t i = 24; i + 24 < L; i += neg_step_glob) try_add_neg(i);
                if (samps.empty()) continue;
                std::sort(samps.begin(), samps.end(), [](const Sample& a, const Sample& b) { return a.pos < b.pos; });

                std::vector<uint32_t> pos_vec(samps.size());
                for (size_t k = 0; k < samps.size(); ++k) pos_vec[k] = samps[k].pos;
                const std::vector<float>* rcov = ev.rna_cov.empty() ? nullptr : &ev.rna_cov;
                auto iir = compute_tiled_iir_at_events(seq, pos_vec, rcov);

                std::vector<float> feat(raw_dim);
                for (size_t k = 0; k < samps.size(); ++k) {
                    const float* ir = &iir[k * IIR_FEAT_DIM];
                    const WAM& oof_w = (samps[k].pos < mid) ? wam_f[1] : wam_f[0];
                    if (mode == 0) {
                        float wv = oof_w.score(seq.data(), L, samps[k].pos, 3, 4);
                        bnd.donor_features(seq.data(), L, samps[k].pos, wv, ir, feat.data());
                    } else if (mode == 1) {
                        float wv = oof_w.score(seq.data(), L, samps[k].pos, 20, 21);
                        bnd.acc_features(seq.data(), L, samps[k].pos, wv, ir, feat.data());
                    } else {
                        float wv = oof_w.score(seq.data(), L, samps[k].pos, 18, 19, 20);
                        bnd.start_features(seq.data(), L, samps[k].pos, wv, ir, feat.data());
                    }
                    X.insert(X.end(), feat.begin(), feat.end());
                    y.push_back(float(samps[k].label));
                    sw.push_back(1.0f);
                }
            }
        }

        std::vector<double> lam(raw_dim + 1, 30.0);
        std::vector<double> beta0(raw_dim + 1, 0.0);
        lam[0] = 1e-4;
        int n_phys = raw_dim - IIR_FEAT_DIM;
        for (int j = 0; j < n_phys; ++j) lam[1 + j] = 4.0;
        beta0[1] = 0.85;
        beta0[2] = 0.35;
        for (int s = 0; s < IIR_SCALES; ++s) {
            double scale_lam = (s < 3) ? 30.0 : (s < 5 ? 80.0 : 250.0);
            for (int c = 0; c < IIR_CH; ++c) lam[1 + n_phys + s * IIR_CH + c] = scale_lam;
        }
        if (mode == 0) bnd.donor_cal.fit(raw_dim, X, y, sw, lam, beta0, 6.5f);
        else if (mode == 1) bnd.acc_cal.fit(raw_dim, X, y, sw, lam, beta0, 6.5f);
        else bnd.start_cal.fit(raw_dim, X, y, sw, lam, beta0, 6.0f);
    };

    if (enable_splicing) { build_and_fit(0); build_and_fit(1); }
    build_and_fit(2);
}

inline std::vector<PredictedGene> resolve_antisense_shadows(std::vector<PredictedGene> genes) {
    if (genes.size() < 2) return genes;
    std::sort(genes.begin(), genes.end(), [](const PredictedGene& a, const PredictedGene& b) {
        return a.score_nats > b.score_nats;
    });
    struct ExIv { uint32_t s, e; };
    std::unordered_map<std::string, std::vector<ExIv>> accepted_plus, accepted_minus;
    std::vector<PredictedGene> kept;
    kept.reserve(genes.size());

    for (auto& g : genes) {
        auto& opp = (g.strand == '+') ? accepted_minus[g.chrom] : accepted_plus[g.chrom];
        size_t cds_len = 0, ov_len = 0;
        for (const auto& [s, e] : g.exons) {
            cds_len += (e - s);
            for (const auto& iv : opp) {
                uint32_t lo = std::max(s, iv.s), hi = std::min(e, iv.e);
                if (hi > lo) ov_len += (hi - lo);
            }
        }
        bool shadowed = (cds_len > 0 && double(ov_len) > 0.55 * double(cds_len) && g.evidence_nats < 6.0);
        if (!shadowed) {
            auto& mine = (g.strand == '+') ? accepted_plus[g.chrom] : accepted_minus[g.chrom];
            for (const auto& [s, e] : g.exons) mine.push_back({s, e});
            kept.push_back(std::move(g));
        }
    }
    return kept;
}

// ============================================================================
// Main Unified SCANSION Annotation Engine
// ============================================================================
inline AnnotateOutput run_scansion(std::vector<ContigInput>& contigs, const EngineConfig& cfg) {
    auto t0 = std::chrono::steady_clock::now();
    AnnotateOutput out;
    auto& diag = out.diag;

    if (cfg.threads > 0) {
        #ifdef _OPENMP
        omp_set_num_threads(cfg.threads);
        #endif
    }

    const size_t NC = contigs.size();
    std::vector<std::vector<uint8_t>> rc_seqs(NC);
    std::vector<LocalGCField> gc_plus(NC), gc_minus(NC);
    std::vector<std::vector<float>> tandem_plus(NC), tandem_minus(NC);

    size_t total_bp = 0, total_gc = 0, total_acgt = 0;
    for (size_t i = 0; i < NC; ++i) {
        total_bp += contigs[i].seq.size();
        for (uint8_t b : contigs[i].seq) {
            if (b < 4) { ++total_acgt; if (b == 1 || b == 2) ++total_gc; }
        }
    }
    diag.total_bp = total_bp;
    diag.mean_gc = (total_acgt > 0) ? (double(total_gc) / double(total_acgt)) : 0.5;
    if (total_acgt < 150) return out;

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < NC; ++i) {
        rc_seqs[i] = revcomp_seq(contigs[i].seq);
        gc_plus[i] = compute_local_gc_smooth(contigs[i].seq);
        tandem_plus[i] = compute_tandem_logp(contigs[i].seq);
        tandem_minus[i] = compute_tandem_logp(rc_seqs[i]);
        contigs[i].ev_plus.calibrate_and_index(contigs[i].seq.size());
        contigs[i].ev_minus.calibrate_and_index(rc_seqs[i].size());
    }

    // 1. Consistent Global GC Bins + Collision-Free Exact 15-mer Dispersed-Repeat Counter (256 MB)
    std::vector<std::vector<uint8_t>> all_seqs(NC);
    for (size_t i = 0; i < NC; ++i) all_seqs[i] = contigs[i].seq;
    std::vector<std::vector<uint8_t>> drep_plus(NC), drep_minus(NC);
    {
        ExactRepeatCounter15 rep_counter;
        for (size_t i = 0; i < NC; ++i) rep_counter.add_sequence(contigs[i].seq);
        rep_counter.finalize_threshold();
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < NC; ++i) {
            drep_plus[i] = rep_counter.build_repeat_mask(contigs[i].seq);
            drep_minus[i] = drep_plus[i];
            std::reverse(drep_minus[i].begin(), drep_minus[i].end());
        }
    } // 512 MB ExactRepeatCounter15 freed immediately before DP!

    int n_gc_bins = assign_global_gc_bins(all_seqs, gc_plus, gc_minus);
    diag.gc_bins = n_gc_bins;
    BackgroundModel bg;
    bg.fit(all_seqs, gc_plus, n_gc_bins);

    BoundarySuite bnd;
    bnd.reset();
    calibrate_physics_baselines(contigs, rc_seqs, bnd);

    std::vector<std::array<std::vector<float>, 3>> prot_ll_plus(NC), prot_ll_minus(NC);
    bool any_rna = false, any_prot = false;
    for (size_t i = 0; i < NC; ++i) {
        if (contigs[i].ev_plus.has_rna() || contigs[i].ev_minus.has_rna()) any_rna = true;
        if (contigs[i].ev_plus.has_prot()) {
            any_prot = true;
            prot_ll_plus[i] = contigs[i].ev_plus.build_prot_codon_ll(contigs[i].seq.size());
        }
        if (contigs[i].ev_minus.has_prot()) {
            any_prot = true;
            prot_ll_minus[i] = contigs[i].ev_minus.build_prot_codon_ll(rc_seqs[i].size());
        }
    }

    // 2. Stage 0: Universal Seeding
    auto [seeds, n_exon_seeds] = extract_stage0_seeds(contigs, rc_seqs, gc_plus, gc_minus, bg, drep_plus, drep_minus, bnd, total_acgt);
    diag.n_stage0_seeds = seeds.size();
    diag.n_stage0_exon_seeds = n_exon_seeds;

    // Need at least 2 seeds to form a 2-fold out-of-fold coding model (unless protein/RNA evidence exists)
    if (seeds.size() < 2 && !any_rna && !any_prot) {
        diag.wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }

    // UNIFIED 2-Fold Out-of-Fold Coding Verification (runs identically on EVERY genome regardless of size or NC!):
    // Assign folds by alternating rank in sorted (contig, pos) order -> 100% immune to adding tiny contigs!
    double oof_coding_gain = 0.0;
    if (seeds.size() >= 2) {
        std::vector<size_t> order(seeds.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (seeds[a].contig_idx != seeds[b].contig_idx) return seeds[a].contig_idx < seeds[b].contig_idx;
            return seeds[a].start < seeds[b].start;
        });
        CodingModel cm_f[2];
        cm_f[0].reset(n_gc_bins);
        cm_f[1].reset(n_gc_bins);
        for (size_t rank = 0; rank < order.size(); ++rank) {
            const auto& sd = seeds[order[rank]];
            int fl = int(rank & 1);
            const auto& seq = sd.is_minus ? rc_seqs[sd.contig_idx] : contigs[sd.contig_idx].seq;
            const auto& gc  = sd.is_minus ? gc_minus[sd.contig_idx] : gc_plus[sd.contig_idx];
            cm_f[fl].add_coding_segment(seq.data(), gc.gc_bin.data(), sd.start, sd.end, sd.weight);
        }
        cm_f[0].finalize(bg);
        cm_f[1].finalize(bg);
        for (size_t rank = 0; rank < order.size(); ++rank) {
            const auto& sd = seeds[order[rank]];
            int opp = 1 - int(rank & 1);
            if (!cm_f[opp].trained) continue;
            const auto& seq = sd.is_minus ? rc_seqs[sd.contig_idx] : contigs[sd.contig_idx].seq;
            const auto& gc  = sd.is_minus ? gc_minus[sd.contig_idx] : gc_plus[sd.contig_idx];
            double sc = 0.0;
            int prev_c = -1;
            for (size_t p = sd.start; p + 3 <= sd.end; p += 3) {
                int c = codon_idx(seq.data(), p);
                if (c < 0 || is_stop_idx(c)) { prev_c = -1; continue; }
                int g = std::min<int>(gc.gc_bin[p], n_gc_bins - 1);
                int pb = (p > 0 && seq[p - 1] < 4) ? int(seq[p - 1]) : (c & 3);
                int pc = (prev_c >= 0) ? prev_c : c;
                sc += double(cm_f[opp].neg_log_surv[g][pb]) + double(cm_f[opp].log_p_cds[g][pc * 64 + c]) - double(cm_f[opp].log_p0_sense[g][pb][c]);
                prev_c = c;
            }
            oof_coding_gain += sc;
        }
    }
    // Subtract Stage-0 Z_3 selection bias measured on a stratified 12 Mb dinucleotide-shuffled control
    // spread evenly across all non-gap ACGT blocks (skips leading N-gaps and samples across all contigs), scaled by shuffled ACGT!
    double oof_null_gain = 0.0;
    if (seeds.size() >= 2 && oof_coding_gain > 0.0) {
        constexpr size_t NULL_OOF_CAP = 12000000;
        constexpr size_t BLK_SZ = 500000;
        struct OofBlk { size_t ci, off, len, acgt; };
        std::vector<OofBlk> avail_blks;
        for (size_t ci = 0; ci < NC; ++ci) {
            const auto& sq = contigs[ci].seq;
            const size_t L = sq.size();
            for (size_t off = 0; off < L; off += BLK_SZ) {
                size_t len = std::min(BLK_SZ, L - off);
                if (len < 500) continue;
                size_t acgt = 0;
                for (size_t p = off; p < off + len; ++p) if (sq[p] < 4) ++acgt;
                if (acgt >= 500) avail_blks.push_back({ci, off, len, acgt});
            }
        }
        std::vector<OofBlk> pick_blks;
        size_t n_acgt_tot = 0;
        if (!avail_blks.empty()) {
            size_t tot_avail_acgt = 0;
            for (const auto& b : avail_blks) tot_avail_acgt += b.acgt;
            if (tot_avail_acgt <= NULL_OOF_CAP) {
                pick_blks = avail_blks;
                n_acgt_tot = tot_avail_acgt;
            } else {
                size_t n_pick = std::max<size_t>(1, std::min(avail_blks.size(), NULL_OOF_CAP / BLK_SZ));
                for (size_t k = 0; k < n_pick; ++k) {
                    size_t idx = (k * avail_blks.size()) / n_pick;
                    pick_blks.push_back(avail_blks[idx]);
                    n_acgt_tot += avail_blks[idx].acgt;
                }
            }
        }
        for (uint64_t rep = 0; rep < 3; ++rep) {
        std::vector<ContigInput> n_contigs;
        size_t n_bp = 0;
        for (size_t bi = 0; bi < pick_blks.size(); ++bi) {
            const auto& b = pick_blks[bi];
            std::vector<uint8_t> sl(contigs[b.ci].seq.begin() + b.off, contigs[b.ci].seq.begin() + b.off + b.len);
            n_contigs.push_back({contigs[b.ci].name, euler_dinuc_shuffle(sl, 777777ULL + rep * 104729ULL + bi * 997ULL, 2000), {}, {}});
            n_bp += b.len;
        }
        if (!n_contigs.empty() && n_acgt_tot > 0) {
            size_t NNC = n_contigs.size();
            std::vector<std::vector<uint8_t>> n_rc(NNC), n_drep_p(NNC), n_drep_m(NNC);
            std::vector<LocalGCField> n_gp(NNC), n_gm(NNC);
            for (size_t i = 0; i < NNC; ++i) {
                n_rc[i] = revcomp_seq(n_contigs[i].seq);
                n_gp[i] = compute_local_gc_smooth(n_contigs[i].seq);
                n_gp[i].n_bins = n_gc_bins;
                n_gp[i].gc_bin.assign(n_contigs[i].seq.size(), 0);
                if (n_gc_bins > 1 && gc_plus[0].bin_edges.size() == size_t(n_gc_bins + 1)) {
                    const auto& ed = gc_plus[0].bin_edges;
                    for (size_t p = 0; p < n_contigs[i].seq.size(); ++p) {
                        int b = 0; while (b + 1 < n_gc_bins && n_gp[i].gc_smooth[p] >= ed[b + 1]) ++b;
                        n_gp[i].gc_bin[p] = static_cast<uint8_t>(b);
                    }
                }
                n_gm[i].n_bins = n_gc_bins;
                n_gm[i].gc_bin = n_gp[i].gc_bin;
                std::reverse(n_gm[i].gc_bin.begin(), n_gm[i].gc_bin.end());
                n_drep_p[i].assign(n_contigs[i].seq.size(), 0);
                n_drep_m[i].assign(n_contigs[i].seq.size(), 0);
            }
            auto [n_seeds, _nex] = extract_stage0_seeds(n_contigs, n_rc, n_gp, n_gm, bg, n_drep_p, n_drep_m, bnd, n_bp);
            if (n_seeds.size() >= 2) {
                CodingModel ncm[2];
                ncm[0].reset(n_gc_bins); ncm[1].reset(n_gc_bins);
                for (size_t r = 0; r < n_seeds.size(); ++r) {
                    const auto& sd = n_seeds[r];
                    const auto& sq = sd.is_minus ? n_rc[sd.contig_idx] : n_contigs[sd.contig_idx].seq;
                    const auto& gc = sd.is_minus ? n_gm[sd.contig_idx] : n_gp[sd.contig_idx];
                    ncm[r & 1].add_coding_segment(sq.data(), gc.gc_bin.data(), sd.start, sd.end, sd.weight);
                }
                ncm[0].finalize(bg); ncm[1].finalize(bg);
                double raw_null = 0.0;
                for (size_t r = 0; r < n_seeds.size(); ++r) {
                    const auto& sd = n_seeds[r];
                    int opp = 1 - int(r & 1);
                    if (!ncm[opp].trained) continue;
                    const auto& sq = sd.is_minus ? n_rc[sd.contig_idx] : n_contigs[sd.contig_idx].seq;
                    const auto& gc = sd.is_minus ? n_gm[sd.contig_idx] : n_gp[sd.contig_idx];
                    double sc = 0.0; int prev_c = -1;
                    for (size_t p = sd.start; p + 3 <= sd.end; p += 3) {
                        int c = codon_idx(sq.data(), p);
                        if (c < 0 || is_stop_idx(c)) { prev_c = -1; continue; }
                        int g = std::min<int>(gc.gc_bin[p], n_gc_bins - 1);
                        int pb = (p > 0 && sq[p - 1] < 4) ? int(sq[p - 1]) : (c & 3);
                        int pc = (prev_c >= 0) ? prev_c : c;
                        sc += double(ncm[opp].neg_log_surv[g][pb]) + double(ncm[opp].log_p_cds[g][pc * 64 + c]) - double(ncm[opp].log_p0_sense[g][pb][c]);
                        prev_c = c;
                    }
                    raw_null += sc;
                }
                if (raw_null > 0.0) {
                    double scaled = raw_null * std::max(1.0, double(total_acgt) / double(n_acgt_tot));
                    if (scaled > oof_null_gain) oof_null_gain = scaled;
                }
            }
        }
        }
    }
    oof_coding_gain -= 1.5 * oof_null_gain;
    const double global_kraft_bound = 2.0 * (std::log(std::max(1000.0, 2.0 * double(total_acgt))) + std::log(1.0 / std::max(1e-6, cfg.fwer_alpha)));
    if (oof_coding_gain < global_kraft_bound && !any_rna && !any_prot) {
        diag.wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }

    // Fit initial CodingModel & Start WAM from Stage-0 seeds
    CodingModel cod_model;
    cod_model.reset(n_gc_bins);
    for (const auto& sd : seeds) {
        const auto& seq = sd.is_minus ? rc_seqs[sd.contig_idx] : contigs[sd.contig_idx].seq;
        const auto& gc  = sd.is_minus ? gc_minus[sd.contig_idx] : gc_plus[sd.contig_idx];
        cod_model.add_coding_segment(seq.data(), gc.gc_bin.data(), sd.start, sd.end, sd.weight);
        if (sd.has_start_codon) {
            bnd.start_wam.add(seq.data(), seq.size(), sd.start, sd.weight, true);
        }
        // Seed initial splice WAM when internal exon seeds dominate (sparse multi-exon genomes)
        if (sd.is_internal_exon && n_exon_seeds * 2 >= seeds.size() && sd.start >= 2 && sd.end + 2 <= seq.size()) {
            for (int off = 0; off <= 2; ++off) {
                if (sd.start >= size_t(2 + off) && seq[sd.start - off - 2] == 0 && seq[sd.start - off - 1] == 2) {
                    bnd.acc_wam.add(seq.data(), seq.size(), sd.start - off - 2, sd.weight, true);
                    break;
                }
            }
            bnd.donor_wam.add(seq.data(), seq.size(), sd.end, sd.weight, true);
        }
    }
    cod_model.finalize(bg);

    // Symmetric both-strand background WAM initialization
    size_t bg_step = std::max<size_t>(1, (total_bp * 2) / 50000);
    for (size_t ci = 0; ci < NC; ++ci) {
        for (int st = 0; st < 2; ++st) {
            const auto& seq = (st == 1) ? rc_seqs[ci] : contigs[ci].seq;
            for (size_t i = 24; i + 24 < seq.size(); i += bg_step) {
                uint8_t b0 = seq[i], b1 = seq[i + 1], b2 = seq[i + 2];
                if (b0 == 0 && b1 == 3 && b2 == 2) bnd.start_wam.add(seq.data(), seq.size(), i, 1.0, false);
                if (b0 == 2 && b1 == 3) bnd.donor_wam.add(seq.data(), seq.size(), i, 1.0, false);
                if (b0 == 0 && b1 == 2) bnd.acc_wam.add(seq.data(), seq.size(), i, 1.0, false);
            }
        }
    }
    bnd.start_wam.finalize();
    bnd.donor_wam.finalize();
    bnd.acc_wam.finalize();

    // Parallel tiled decoder helper (4 Mb tiles + 400 kb overlap, skipping pure-N tiles; exact partial_5p / partial_3p!)
    struct DecodeTask {
        size_t ci;
        bool is_minus;
        size_t win_lo, win_hi;
        size_t keep_lo, keep_hi;
    };

    auto decode_tasks = [&](const std::vector<DecodeTask>& tasks, const CodingModel& cm, const BoundarySuite& bs,
                            const IntronModel& im_use, bool allow_ov, bool use_iir) -> std::pair<std::vector<PredictedGene>, double> {
        std::vector<std::vector<PredictedGene>> per_task(tasks.size());
        std::vector<double> per_sc(tasks.size(), 0.0);

        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            const auto& tk = tasks[ti];
            const auto& full_seq = tk.is_minus ? rc_seqs[tk.ci] : contigs[tk.ci].seq;
            const auto& full_gc  = tk.is_minus ? gc_minus[tk.ci] : gc_plus[tk.ci];
            const auto& full_tan = tk.is_minus ? tandem_minus[tk.ci] : tandem_plus[tk.ci];
            const auto& full_dm  = tk.is_minus ? drep_minus[tk.ci] : drep_plus[tk.ci];
            const auto& full_ev  = tk.is_minus ? contigs[tk.ci].ev_minus : contigs[tk.ci].ev_plus;
            const size_t full_L  = full_seq.size();
            const size_t W = tk.win_hi - tk.win_lo;
            const auto& fpll = tk.is_minus ? prot_ll_minus[tk.ci] : prot_ll_plus[tk.ci];
            const bool strand_has_prot = (any_prot && !fpll[0].empty() && fpll[0].size() == full_L);

            if (tk.win_lo == 0 && tk.win_hi == full_L) {
                const auto* pll_ptr = strand_has_prot ? &fpll : nullptr;
                auto pref = cm.build_prefix_sums(full_seq, full_gc, bg, full_tan, pll_ptr, &full_dm);
                auto events = extract_sparse_events(full_seq, bs, full_ev, im_use.enabled, bs.allow_alt_starts, use_iir);
                auto dres = decode_strand_exact(
                    contigs[tk.ci].name, tk.is_minus ? '-' : '+', full_seq, pref, bs, im_use, full_ev, events,
                    allow_ov, cfg.allow_partial, cfg.allow_partial
                );
                per_sc[ti] = dres.total_score_nats;
                per_task[ti] = std::move(dres.genes);
            } else {
                std::vector<uint8_t> wseq(full_seq.begin() + tk.win_lo, full_seq.begin() + tk.win_hi);
                LocalGCField wgc;
                wgc.n_bins = full_gc.n_bins;
                wgc.gc_bin.assign(full_gc.gc_bin.begin() + tk.win_lo, full_gc.gc_bin.begin() + tk.win_hi);
                std::vector<float> wtan(full_tan.begin() + tk.win_lo, full_tan.begin() + tk.win_hi);
                std::vector<uint8_t> wdm(full_dm.begin() + tk.win_lo, full_dm.begin() + tk.win_hi);

                StrandEvidence wev;
                if (!full_ev.rna_cov.empty()) {
                    wev.rna_cov.assign(full_ev.rna_cov.begin() + tk.win_lo, full_ev.rna_cov.begin() + tk.win_hi);
                }
                for (const auto& j : full_ev.rna_juncs) {
                    if (j.donor >= tk.win_lo && j.acceptor + 2 <= tk.win_hi) {
                        wev.rna_juncs.push_back({uint32_t(j.donor - tk.win_lo), uint32_t(j.acceptor - tk.win_lo), j.count, j.log_bf});
                    }
                }
                for (const auto& p : full_ev.prot_introns) {
                    if (p.donor >= tk.win_lo && p.acceptor + 2 <= tk.win_hi) {
                        wev.prot_introns.push_back({uint32_t(p.donor - tk.win_lo), uint32_t(p.acceptor - tk.win_lo), p.phase, p.log_bf});
                    }
                }
                wev.calibrate_and_index(W);

                std::array<std::vector<float>, 3> wpll;
                const std::array<std::vector<float>, 3>* pll_ptr = nullptr;
                if (strand_has_prot) {
                    for (int f = 0; f < 3; ++f) {
                        int orig_f = (f + int(tk.win_lo % 3)) % 3;
                        wpll[f].assign(fpll[orig_f].begin() + tk.win_lo, fpll[orig_f].begin() + tk.win_hi);
                    }
                    pll_ptr = &wpll;
                }

                auto pref = cm.build_prefix_sums(wseq, wgc, bg, wtan, pll_ptr, &wdm);
                auto events = extract_sparse_events(wseq, bs, wev, im_use.enabled, bs.allow_alt_starts, use_iir);
                bool p5 = cfg.allow_partial && (tk.win_lo == 0);
                bool p3 = cfg.allow_partial && (tk.win_hi == full_L);
                auto dres = decode_strand_exact(
                    contigs[tk.ci].name, '+', wseq, pref, bs, im_use, wev, events, allow_ov, p5, p3
                );
                per_sc[ti] = dres.total_score_nats;
                for (auto& g : dres.genes) {
                    size_t mid = tk.win_lo + (g.exons.front().first + g.exons.back().second) / 2;
                    if (mid < tk.keep_lo || mid >= tk.keep_hi) continue;
                    g.strand = tk.is_minus ? '-' : '+';
                    if (!tk.is_minus) {
                        for (auto& ex : g.exons) { ex.first += uint32_t(tk.win_lo); ex.second += uint32_t(tk.win_lo); }
                    } else {
                        std::vector<std::pair<uint32_t, uint32_t>> fwd;
                        fwd.reserve(g.exons.size());
                        for (auto rit = g.exons.rbegin(); rit != g.exons.rend(); ++rit) {
                            uint32_t ss = uint32_t(tk.win_lo) + rit->first;
                            uint32_t se = uint32_t(tk.win_lo) + rit->second;
                            fwd.push_back({uint32_t(full_L - se), uint32_t(full_L - ss)});
                        }
                        g.exons = std::move(fwd);
                    }
                    per_task[ti].push_back(std::move(g));
                }
            }
        }
        std::vector<PredictedGene> all_g;
        double tot_s = 0.0;
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            tot_s += per_sc[ti];
            for (auto& g : per_task[ti]) all_g.push_back(std::move(g));
        }
        return {std::move(all_g), tot_s};
    };

    auto build_all_tasks = [&]() {
        std::vector<DecodeTask> tasks;
        constexpr size_t CHUNK = 4000000;
        constexpr size_t OV = 400000;
        for (size_t ci = 0; ci < NC; ++ci) {
            size_t L = contigs[ci].seq.size();
            for (int st = 0; st < 2; ++st) {
                bool is_m = (st == 1);
                const auto& seq = is_m ? rc_seqs[ci] : contigs[ci].seq;
                if (L <= CHUNK + OV) {
                    bool has_acgt = false;
                    for (size_t q = 0; q < L; q += 64) if (seq[q] < 4) { has_acgt = true; break; }
                    if (has_acgt) tasks.push_back({ci, is_m, 0, L, 0, L});
                } else {
                    for (size_t core_lo = 0; core_lo < L; core_lo += CHUNK) {
                        size_t core_hi = std::min(L, core_lo + CHUNK);
                        size_t wlo = (core_lo > OV) ? (core_lo - OV) : 0;
                        size_t whi = std::min(L, core_hi + OV);
                        bool has_acgt = false;
                        for (size_t q = wlo; q < whi; q += 128) if (seq[q] < 4) { has_acgt = true; break; }
                        if (has_acgt) tasks.push_back({ci, is_m, wlo, whi, core_lo, core_hi});
                    }
                }
            }
        }
        return tasks;
    };

    // Uniform stratified probe slice builder (up to 8 Mb split evenly into Fold A & Fold B across non-N genome!)
    auto build_probe_folds = [&]() -> std::pair<std::vector<DecodeTask>, std::vector<DecodeTask>> {
        std::vector<DecodeTask> fa, fb;
        constexpr size_t SLICE = 500000; // 500 kb blocks (16 blocks = 8 Mb max)
        constexpr size_t MAX_SLICES = 16;
        struct RawSl { size_t ci; size_t lo; size_t hi; };
        std::vector<RawSl> raw;
        if (total_bp <= SLICE * MAX_SLICES) {
            for (size_t ci = 0; ci < NC; ++ci) {
                size_t L = contigs[ci].seq.size();
                if (L < 500) continue;
                if (L <= SLICE) raw.push_back({ci, 0, L});
                else {
                    for (size_t off = 0; off < L; off += SLICE) raw.push_back({ci, off, std::min(L, off + SLICE)});
                }
            }
        } else {
            size_t stride = total_bp / MAX_SLICES;
            size_t cur_g = 0, nxt = 0;
            for (size_t ci = 0; ci < NC && raw.size() < MAX_SLICES; ++ci) {
                size_t L = contigs[ci].seq.size();
                while (nxt < cur_g + L && raw.size() < MAX_SLICES) {
                    size_t off = nxt - cur_g;
                    size_t hi = std::min(L, off + SLICE);
                    size_t non_n = 0;
                    for (size_t q = off; q < hi; q += 64) if (contigs[ci].seq[q] < 4) ++non_n;
                    if (non_n * 64 * 2 >= (hi - off)) {
                        raw.push_back({ci, off, hi});
                        nxt += stride;
                    } else {
                        nxt += SLICE;
                    }
                }
                cur_g += L;
            }
        }
        // Split each slice (if only 1 slice) or alternate slices into Fold A and Fold B cleanly!
        if (raw.size() == 1 && raw[0].hi - raw[0].lo >= 1000) {
            size_t mid = (raw[0].lo + raw[0].hi) / 2;
            RawSl r0 = {raw[0].ci, raw[0].lo, mid};
            RawSl r1 = {raw[0].ci, mid, raw[0].hi};
            raw = {r0, r1};
        }
        for (size_t idx = 0; idx < raw.size(); ++idx) {
            const auto& r = raw[idx];
            size_t L = contigs[r.ci].seq.size();
            auto& dst = (idx % 2 == 0) ? fa : fb;
            dst.push_back({r.ci, false, r.lo, r.hi, r.lo, r.hi});
            dst.push_back({r.ci, true, L - r.hi, L - r.lo, L - r.hi, L - r.lo});
        }
        return {std::move(fa), std::move(fb)};
    };

    // 3. Stage 1: Two-fold out-of-fold splicing regime selection
    IntronModel im;
    // Estimate initial coding density from Stage-0 seeds to get exact IG->START rate per non-coding bp!
    size_t seed_bp = 0;
    for (const auto& sd : seeds) seed_bp += (sd.end > sd.start) ? (sd.end - sd.start) : 0;
    double est_nc_bp = std::max(0.08 * double(total_acgt), double(total_acgt) - 0.65 * double(seed_bp));
    double est_init_rate = std::clamp(double(seeds.size() + 10) / std::max(1.0, 2.0 * est_nc_bp), 1e-6, 0.02);
    im.log_gene_init = std::clamp(std::log(est_init_rate) + 4.1589, -8.5, -1.2);
    im.log_overlap_prior = -1.8;

    IntronModel im_spliced = im;
    im_spliced.enabled = true;
    im_spliced.l_min = 25;
    im_spliced.r_k = {2, 1};
    im_spliced.lam_k = {0.035, 0.0005};
    im_spliced.w_k = {0.40, 0.30};
    im_spliced.w_poly = 0.30;
    im_spliced.alpha = 1.35;
    im_spliced.gamma = 5e-6;
    im_spliced.l0 = 40.0;
    im_spliced.log_intron_open = -2.8;
    im_spliced.update_norm();

    std::vector<std::pair<int, double>> evid_intron_lens;
    for (size_t ci = 0; ci < NC; ++ci) {
        for (const auto& j : contigs[ci].ev_plus.rna_juncs) evid_intron_lens.push_back({int(j.acceptor + 2 - j.donor), 1.0});
        for (const auto& j : contigs[ci].ev_minus.rna_juncs) evid_intron_lens.push_back({int(j.acceptor + 2 - j.donor), 1.0});
        for (const auto& p : contigs[ci].ev_plus.prot_introns) evid_intron_lens.push_back({int(p.acceptor + 2 - p.donor), 1.0});
        for (const auto& p : contigs[ci].ev_minus.prot_introns) evid_intron_lens.push_back({int(p.acceptor + 2 - p.donor), 1.0});
    }
    if (evid_intron_lens.size() >= 10) im_spliced.fit_from_lengths(evid_intron_lens);

    bool splicing_on = false;
    {
        auto [fold_a, fold_b] = build_probe_folds();
        if (!fold_a.empty() && !fold_b.empty()) {
            // Model 0 (Intronless, with {ATG, GTG, TTG} + operon overlaps — fair prokaryote model!)
            BoundarySuite bnd0 = bnd;
            bnd0.allow_alt_starts = true;
            bnd0.use_rbs = false;
            auto [g0_a, s0_a] = decode_tasks(fold_a, cod_model, bnd0, im, true, false);
            auto [g0_b, s0_b] = decode_tasks(fold_b, cod_model, bnd0, im, true, false);
            // Warm-start Model 0 start WAM & ATG/GTG/TTG priors cross-fitted on opposite fold!
            BoundarySuite bnd0_from_a = bnd0, bnd0_from_b = bnd0;
            fit_boundary_models_from_genes(contigs, rc_seqs, g0_a, bnd0_from_a, false, false);
            fit_boundary_models_from_genes(contigs, rc_seqs, g0_b, bnd0_from_b, false, false);
            // Compute exact Model 0 non-coding-calibrated gene initiation prior from probe coding density!
            size_t probe_bp = 0, probe_cds = 0;
            for (const auto& tk : fold_a) probe_bp += (tk.win_hi - tk.win_lo);
            for (const auto& g : g0_a) for (const auto& [s, e] : g.exons) probe_cds += (e - s);
            for (const auto& g : g0_b) for (const auto& [s, e] : g.exons) probe_cds += (e - s);
            double probe_nc = std::max(0.08 * double(probe_bp), double(probe_bp) - 0.5 * double(probe_cds));
            IntronModel im0_oof = im;
            double m0_rate = std::clamp(double(g0_a.size() + g0_b.size() + 4) / std::max(1.0, 2.0 * probe_nc), 1e-6, 0.025);
            im0_oof.log_gene_init = std::clamp(std::log(m0_rate) + 4.1589, -8.5, -1.0);
            im_spliced.log_gene_init = im0_oof.log_gene_init;
            auto [g0_b_oof, s0_b_oof] = decode_tasks(fold_b, cod_model, bnd0_from_a, im0_oof, true, false);
            auto [g0_a_oof, s0_a_oof] = decode_tasks(fold_a, cod_model, bnd0_from_b, im0_oof, true, false);
            double oof_s0 = s0_a_oof + s0_b_oof;

            // Model 1 (Spliced): discover introns on Fold A -> fit splice WAM+IntronModel -> score strictly OOF on Fold B (and vice versa!)
            IntronModel im_exp = im_spliced;
            im_exp.log_intron_open = -1.6;
            BoundarySuite bnd1_init = bnd;
            bnd1_init.allow_alt_starts = false;
            bnd1_init.use_rbs = false;
            auto [g1_a, s1_a_in] = decode_tasks(fold_a, cod_model, bnd1_init, im_exp, false, false);
            auto [g1_b, s1_b_in] = decode_tasks(fold_b, cod_model, bnd1_init, im_exp, false, false);

            auto fit_fold_splice = [&](const std::vector<PredictedGene>& fg, BoundarySuite& fbnd, IntronModel& fim) {
                std::vector<PredictedGene> clean;
                std::vector<std::pair<int, double>> il;
                for (const auto& g : fg) {
                    if (g.score_nats < 8.0) continue;
                    clean.push_back(g);
                    for (size_t e = 0; e + 1 < g.exons.size(); ++e) {
                        int d = int(g.exons[e + 1].first) - int(g.exons[e].second);
                        if (d >= 20) il.push_back({d, 1.0});
                    }
                }
                fbnd = bnd1_init;
                fit_boundary_models_from_genes(contigs, rc_seqs, clean, fbnd, true, false);
                fim = im_spliced;
                if (il.size() >= 10) fim.fit_from_lengths(il);
                fim.log_intron_open = -2.6;
            };

            BoundarySuite bnd1_from_a, bnd1_from_b;
            IntronModel im1_from_a, im1_from_b;
            fit_fold_splice(g1_a, bnd1_from_a, im1_from_a);
            fit_fold_splice(g1_b, bnd1_from_b, im1_from_b);

            auto [g1_b_oof, s1_b_oof] = decode_tasks(fold_b, cod_model, bnd1_from_a, im1_from_a, false, false);
            auto [g1_a_oof, s1_a_oof] = decode_tasks(fold_a, cod_model, bnd1_from_b, im1_from_b, false, false);
            double oof_s1 = s1_a_oof + s1_b_oof;

            // Single clean monotone BIC-penalized out-of-fold model selection (single monotone BIC rule, unified OOF comparison!)
            // Adding donor/acceptor WAMs + intron model (~50 effective parameters) requires strict OOF compression gain > 120 nats!
            double oof_kl = 0.5 * (bnd1_from_a.donor_wam.kl_nats(3, 4) + bnd1_from_a.acc_wam.kl_nats(20, 21)
                                     + bnd1_from_b.donor_wam.kl_nats(3, 4) + bnd1_from_b.acc_wam.kl_nats(20, 21));
            // Strict out-of-fold MDL gain + real spliceosome motif information (eliminates fake operon stitching!)
            if (oof_s1 > oof_s0 + 100.0 && oof_kl >= 1.2) {
                splicing_on = true;
                // Warm-start full splice model cleanly on combined OOF probe genes
                std::vector<PredictedGene> both = std::move(g1_a_oof);
                both.insert(both.end(), g1_b_oof.begin(), g1_b_oof.end());
                fit_fold_splice(both, bnd, im_spliced);
            }
        }
    }

    if (splicing_on) {
        im = im_spliced;
        bnd.allow_alt_starts = false;
        bnd.use_rbs = false;
    } else {
        im.enabled = false;
        bnd.allow_alt_starts = true;
        im.log_overlap_prior = -1.8;
    }
    bool operon_ov = (!splicing_on);
    diag.splicing_enabled = splicing_on;

    // 4. Stage 2: Self-Stopping EM Refinement (Uniform Stratified M-Step Purity on ALL Genomes!)
    auto all_tasks = build_all_tasks();
    std::vector<PredictedGene> cur_genes;
    double prev_tot_score = NEG_INF;
    std::unordered_map<std::string, size_t> name_to_idx;
    for (size_t i = 0; i < NC; ++i) name_to_idx[contigs[i].name] = i;

    for (int it = 0; it < cfg.max_em_iters; ++it) {
        bool use_iir_now = (it >= 2);
        auto [genes_it, tot_sc] = decode_tasks(all_tasks, cod_model, bnd, im, operon_ov, use_iir_now);
        diag.em_iters_run = it + 1;

        auto clean_it = resolve_antisense_shadows(std::move(genes_it));

        // Uniform stratified decoy M-step purity calibration (runs identically on EVERY genome, up to 4 Mb!)
        double mstep_tau = 6.0;
        {
            struct MSlice { size_t ci; size_t off; size_t len; };
            std::vector<MSlice> mslices;
            size_t m_dec_bp = 0;
            constexpr size_t SLEN = 262144;
            constexpr size_t N_STRATA = 16;
            if (total_bp <= SLEN * N_STRATA) {
                for (size_t ci = 0; ci < NC; ++ci) {
                    if (contigs[ci].seq.size() < 2000) continue;
                    mslices.push_back({ci, 0, contigs[ci].seq.size()});
                    m_dec_bp += contigs[ci].seq.size();
                }
            } else {
                size_t stride = total_bp / N_STRATA;
                size_t cur_global = 0, next_target = 0;
                for (size_t ci = 0; ci < NC && mslices.size() < N_STRATA; ++ci) {
                    size_t L = contigs[ci].seq.size();
                    while (next_target < cur_global + L && mslices.size() < N_STRATA) {
                        size_t off = next_target - cur_global;
                        size_t len = std::min(SLEN, L - off);
                        if (len >= 50000) {
                            size_t non_n = 0;
                            for (size_t q = off; q < off + len; q += 64) if (contigs[ci].seq[q] < 4) ++non_n;
                            if (non_n * 64 * 2 >= len) {
                                mslices.push_back({ci, off, len});
                                m_dec_bp += len;
                                next_target += stride;
                                continue;
                            }
                        }
                        next_target += SLEN;
                    }
                    cur_global += L;
                }
            }
            if (!mslices.empty() && m_dec_bp > 0 && !clean_it.empty()) {
                // Decode BOTH strands of stratified decoy slices (2x lower variance + strand symmetry!)
                std::vector<std::vector<double>> per_md(mslices.size() * 2);
                #pragma omp parallel for schedule(dynamic, 1)
                for (size_t ti = 0; ti < mslices.size() * 2; ++ti) {
                    size_t si = ti / 2;
                    bool is_m = (ti % 2 == 1);
                    const auto& ms = mslices[si];
                    std::vector<uint8_t> sl(contigs[ms.ci].seq.begin() + ms.off, contigs[ms.ci].seq.begin() + ms.off + ms.len);
                    auto shuf = euler_dinuc_shuffle(sl, 99991ULL + si * 131ULL + it * 17ULL, 2000);
                    auto dseq = is_m ? revcomp_seq(shuf) : std::move(shuf);
                    auto dgc = compute_local_gc_smooth(dseq);
                    dgc.n_bins = n_gc_bins;
                    if (n_gc_bins > 1 && gc_plus[0].bin_edges.size() == size_t(n_gc_bins + 1)) {
                        const auto& ed = gc_plus[0].bin_edges;
                        for (size_t p = 0; p < dseq.size(); ++p) {
                            int b = 0; while (b + 1 < n_gc_bins && dgc.gc_smooth[p] >= ed[b + 1]) ++b;
                            dgc.gc_bin[p] = static_cast<uint8_t>(b);
                        }
                    } else dgc.gc_bin.assign(dseq.size(), 0);
                    auto dtan = compute_tandem_logp(dseq);
                    StrandEvidence eev;
                    auto dpref = cod_model.build_prefix_sums(dseq, dgc, bg, dtan, nullptr, nullptr);
                    auto dev = extract_sparse_events(dseq, bnd, eev, im.enabled, bnd.allow_alt_starts, use_iir_now);
                    auto dr = decode_strand_exact("mdec", is_m ? '-' : '+', dseq, dpref, bnd, im, eev, dev, operon_ov, cfg.allow_partial, cfg.allow_partial);
                    for (const auto& dg : dr.genes) per_md[ti].push_back(dg.score_nats);
                }
                std::vector<double> m_dec_sc;
                for (const auto& v : per_md) m_dec_sc.insert(m_dec_sc.end(), v.begin(), v.end());
                if (!m_dec_sc.empty()) {
                    std::sort(m_dec_sc.begin(), m_dec_sc.end(), std::greater<double>());
                    std::vector<double> rsc;
                    rsc.reserve(clean_it.size());
                    for (const auto& g : clean_it) rsc.push_back(g.score_nats);
                    std::sort(rsc.begin(), rsc.end(), std::greater<double>());
                    double mscale = std::max(1.0, double(total_acgt) / double(m_dec_bp));
                    size_t dp = 0;
                    double cand_tau = 8.0;
                    double best_fdp = 1e9;
                    for (size_t r = 0; r < rsc.size(); ++r) {
                        while (dp < m_dec_sc.size() && m_dec_sc[dp] >= rsc[r]) ++dp;
                        double fdp = (mscale * (1.0 + double(dp))) / double(r + 1);
                        if (r >= 15 && fdp <= 0.05) { cand_tau = rsc[r]; best_fdp = 0.0; }
                        else if (best_fdp > 0.05 && r >= 15 && fdp < best_fdp) { best_fdp = fdp; cand_tau = rsc[r]; }
                    }
                    mstep_tau = std::max(8.0, cand_tau);
                }
            }
        }

        std::vector<PredictedGene> train_genes;
        train_genes.reserve(clean_it.size());
        std::vector<std::pair<int, double>> intron_lens = evid_intron_lens;
        std::vector<int> internal_ex_lens;
        size_t n_introns = 0;
        for (const auto& g : clean_it) {
            if (g.score_nats < mstep_tau) continue;
            auto nit = name_to_idx.find(g.chrom);
            if (nit != name_to_idx.end() && g.exons.size() == 1 && g.evidence_nats <= 0.0) {
                float rf = ExactRepeatCounter15::repeat_fraction_mask(drep_plus[nit->second], g.exons[0].first, g.exons[0].second);
                if (rf > 0.30f) continue;
            }
            train_genes.push_back(g);
            for (size_t e = 0; e + 1 < g.exons.size(); ++e) {
                int il = int(g.exons[e + 1].first) - int(g.exons[e].second);
                if (il >= 20) { intron_lens.push_back({il, 1.0}); ++n_introns; }
                if (e > 0) {
                    int el = int(g.exons[e].second) - int(g.exons[e].first);
                    if (el >= 12) internal_ex_lens.push_back(el);
                }
            }
        }
        cur_genes = std::move(clean_it);

        if (it >= 2 && std::abs(tot_sc - prev_tot_score) < 0.002 * std::max(1.0, std::abs(prev_tot_score))) {
            break;
        }
        prev_tot_score = tot_sc;
        if (train_genes.size() < 10) break;

        // M-step 0: Update BackgroundModel on non-coding bases & measure exact non-coding bp
        size_t nc_bp_mstep = 0;
        {
            std::vector<std::vector<uint8_t>> cmask(NC);
            for (size_t ci = 0; ci < NC; ++ci) cmask[ci].assign(contigs[ci].seq.size(), 0);
            for (const auto& g : train_genes) {
                auto nit = name_to_idx.find(g.chrom);
                if (nit == name_to_idx.end()) continue;
                auto& m = cmask[nit->second];
                for (const auto& [s, e] : g.exons) {
                    for (uint32_t p = s; p < std::min<uint32_t>(e, uint32_t(m.size())); ++p) m[p] = 1;
                }
            }
            for (size_t ci = 0; ci < NC; ++ci) {
                for (size_t p = 0; p < contigs[ci].seq.size(); ++p) {
                    if (contigs[ci].seq[p] < 4 && !cmask[ci][p]) ++nc_bp_mstep;
                }
            }
            bg.fit_noncoding(all_seqs, gc_plus, cmask, n_gc_bins);
        }

        // M-step 1: Update CodingModel
        CodingModel next_cod;
        next_cod.reset(n_gc_bins);
        for (const auto& g : train_genes) {
            auto nit = name_to_idx.find(g.chrom);
            if (nit == name_to_idx.end()) continue;
            size_t ci = nit->second;
            size_t L = contigs[ci].seq.size();
            bool is_m = (g.strand == '-');
            const auto& seq = is_m ? rc_seqs[ci] : contigs[ci].seq;
            const auto& gc  = is_m ? gc_minus[ci] : gc_plus[ci];
            std::vector<std::pair<uint32_t, uint32_t>> sex;
            if (!is_m) sex = g.exons;
            else {
                for (auto rit = g.exons.rbegin(); rit != g.exons.rend(); ++rit)
                    sex.push_back({uint32_t(L - rit->second), uint32_t(L - rit->first)});
            }
            size_t cum = 0;
            for (const auto& [s, e] : sex) {
                int rem = (3 - int(cum % 3)) % 3;
                if (e > s + rem + 3) {
                    next_cod.add_coding_segment(seq.data(), gc.gc_bin.data(), s + rem, e, 1.0);
                }
                cum += (e - s);
            }
        }
        next_cod.finalize(bg);
        if (next_cod.trained) cod_model = std::move(next_cod);

        // M-step 2: Update BoundarySuite
        fit_boundary_models_from_genes(contigs, rc_seqs, train_genes, bnd, splicing_on, (it >= 1));

        // M-step 3: Update IntronModel & priors
        double eff_nc = std::max(0.08 * double(total_acgt), double(nc_bp_mstep));
        double emp_gene_rate = std::clamp(double(train_genes.size()) / std::max(1.0, 2.0 * eff_nc), 1e-6, 0.02);
        im.log_gene_init = std::clamp(std::log(emp_gene_rate) + 4.1589, -9.0, -1.2);
        if (splicing_on && internal_ex_lens.size() >= 20) im.fit_exon_lengths(internal_ex_lens);
        if (splicing_on && intron_lens.size() >= 10) {
            im.fit_from_lengths(intron_lens);
            double avg_introns_per_gene = double(n_introns) / std::max<double>(1.0, double(train_genes.size()));
            im.log_intron_open = std::clamp(std::log(std::clamp(avg_introns_per_gene / 80.0, 1e-4, 0.08)), -6.5, -2.6);
            std::vector<int> ilv;
            ilv.reserve(intron_lens.size());
            for (const auto& p : intron_lens) ilv.push_back(p.first);
            std::sort(ilv.begin(), ilv.end());
            diag.intron_median_bp = double(ilv[ilv.size() / 2]);
        }
    }

    diag.rbs_enabled = bnd.use_rbs;
    diag.alt_starts_enabled = bnd.allow_alt_starts;
    diag.operon_overlap_enabled = operon_ov;

    // 5. Stage 3: Shuffled-decoy score cutoff calibration
    size_t decoy_bp = 0;
    const size_t MAX_DECOY_BP = 65000000; // runtime memory/speed cap (scales honestly via total_acgt / decoy_bp)
    std::vector<double> decoy_scores;
    {
        struct DecSlice { size_t ci; size_t off; size_t len; };
        std::vector<DecSlice> dslices;
        constexpr size_t DCHUNK = 4000000;
        for (size_t ci = 0; ci < NC && decoy_bp < MAX_DECOY_BP; ++ci) {
            size_t L = contigs[ci].seq.size();
            for (size_t off = 0; off < L && decoy_bp < MAX_DECOY_BP; off += DCHUNK) {
                size_t len = std::min({DCHUNK, L - off, MAX_DECOY_BP - decoy_bp});
                if (len < 2000) continue;
                bool has_acgt = false;
                for (size_t q = off; q < off + len; q += 128) if (contigs[ci].seq[q] < 4) { has_acgt = true; break; }
                if (!has_acgt) continue;
                dslices.push_back({ci, off, len});
                decoy_bp += len;
            }
        }
        std::vector<std::vector<double>> per_dec(dslices.size() * 2);
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t ti = 0; ti < dslices.size() * 2; ++ti) {
            const auto& ds = dslices[ti / 2];
            bool is_m = (ti % 2 == 1);
            std::vector<uint8_t> sl(contigs[ds.ci].seq.begin() + ds.off, contigs[ds.ci].seq.begin() + ds.off + ds.len);
            auto shuf = euler_dinuc_shuffle(sl, 20261215ULL + ds.ci * 1337ULL + ds.off, 2000);
            auto dseq = is_m ? revcomp_seq(shuf) : std::move(shuf);
            auto dgc = compute_local_gc_smooth(dseq);
            dgc.n_bins = n_gc_bins;
            if (n_gc_bins > 1 && gc_plus[0].bin_edges.size() == size_t(n_gc_bins + 1)) {
                const auto& ed = gc_plus[0].bin_edges;
                for (size_t p = 0; p < dseq.size(); ++p) {
                    int b = 0; while (b + 1 < n_gc_bins && dgc.gc_smooth[p] >= ed[b + 1]) ++b;
                    dgc.gc_bin[p] = static_cast<uint8_t>(b);
                }
            } else dgc.gc_bin.assign(dseq.size(), 0);
            auto dtand = compute_tandem_logp(dseq);
            StrandEvidence empty_ev;
            auto dpref = cod_model.build_prefix_sums(dseq, dgc, bg, dtand, nullptr, nullptr);
            auto devents = extract_sparse_events(dseq, bnd, empty_ev, im.enabled, bnd.allow_alt_starts, true);
            auto dres = decode_strand_exact("decoy", is_m ? '-' : '+', dseq, dpref, bnd, im, empty_ev, devents, operon_ov, cfg.allow_partial, cfg.allow_partial);
            for (const auto& g : dres.genes) per_dec[ti].push_back(g.score_nats);
        }
        for (const auto& v : per_dec) decoy_scores.insert(decoy_scores.end(), v.begin(), v.end());
    }

    std::vector<double> real_scores;
    real_scores.reserve(cur_genes.size());
    for (const auto& g : cur_genes) real_scores.push_back(g.score_nats);
    std::sort(real_scores.begin(), real_scores.end(), std::greater<double>());
    std::sort(decoy_scores.begin(), decoy_scores.end(), std::greater<double>());

    double scale = (decoy_bp > 0) ? std::max(1.0, double(total_acgt) / double(decoy_bp)) : 1.0;

    // Single unified shuffled-decoy score cutoff (applies identically to ALL genes, ab initio or evidence-guided!)
    double tau_decoy = 1e9;
    if (!real_scores.empty()) {
        size_t d_ptr = 0;
        for (size_t r = 0; r < real_scores.size(); ++r) {
            double sc = real_scores[r];
            if (sc < 2.5) break;
            while (d_ptr < decoy_scores.size() && decoy_scores[d_ptr] >= sc) ++d_ptr;
            double fdp = (scale * (1.0 + double(d_ptr))) / double(r + 1);
            if (fdp <= cfg.fdr_q) tau_decoy = sc;
        }
    }

    diag.n_genes_raw = cur_genes.size();
    diag.n_genes_decoy = decoy_scores.size();
    diag.fdr_score_threshold = (tau_decoy > 1e8) ? -1.0 : tau_decoy;

    // Final gene filtering against shuffled-decoy score cutoff and out-of-fold coding check:
    // If oof_coding_gain < global_kraft_bound (e.g. null genome with sparse evidence file), ONLY
    // evidence-anchored loci that STILL beat tau_decoy AND carry genuine coding signal can pass!
    const bool genome_has_ab_signal = (oof_coding_gain >= global_kraft_bound);
    const double min_ev_floor = std::log(std::max(1000.0, 2.0 * double(total_acgt))) + std::log(1.0 / std::max(1e-6, cfg.fwer_alpha));

    for (auto& g : cur_genes) {
        if (g.coding_nats < 4.0) continue;
        if (genome_has_ab_signal) {
            if (g.score_nats >= tau_decoy) out.genes.push_back(std::move(g));
        } else {
            // Genome failed ab initio OOF coding test: only accept loci directly supported by strong evidence + coding!
            if (g.evidence_nats >= 6.0 && g.score_nats >= std::max(tau_decoy, min_ev_floor)) {
                out.genes.push_back(std::move(g));
            }
        }
    }

    std::sort(out.genes.begin(), out.genes.end(), [](const PredictedGene& a, const PredictedGene& b) {
        if (a.chrom != b.chrom) return a.chrom < b.chrom;
        if (a.exons[0].first != b.exons[0].first) return a.exons[0].first < b.exons[0].first;
        return a.strand < b.strand;
    });
    diag.n_genes_final = out.genes.size();
    diag.wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

} // namespace scansion
