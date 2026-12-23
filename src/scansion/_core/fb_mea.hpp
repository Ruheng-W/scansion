#include <cstddef>
#pragma once
#include "intron_dp.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace scansion {

// ============================================================================
// Sparse-Event Forward-Backward & Joint-Feature MEA Decoder (Spliced Mode)
//   - Exact O(K * |V|) sum-product inference in log-sum-exp semiring over the
//     stop-bounded semi-Markov gene graph:
//       * Erlang-2 component: exact 2-state strictly positive accumulator
//         with smooth (d + 0.5) factor (zero subtraction).
//       * Geometric (r=1) component: exact 1-state log-shifted accumulator.
//       * Polymer tail (d + l0)^(-alpha) * exp(-gamma * d): K-node trapezoidal
//         quadrature of the Gamma-Laplace transform in u = log(t).
//   - Extracts exact marginal posteriors for exons (single/initial/internal/
//     terminal), introns, and boundary sites (start/stop/donor/acceptor) in a
//     single backward sweep.
//   - Solves exact non-overlapping DAG Maximum Expected Accuracy (MEA) under
//     the canonical gamma = 1 F1-balanced payoff sum_f (P(f) - 0.5) over all
//     visited exons, introns, and boundary sites, then attaches each selected
//     gene's exact generative log-likelihood ratio score_nats for apples-to-
//     apples decoy FDR calibration.
// ============================================================================

inline double fb_logaddexp(double a, double b) noexcept {
    if (a <= NEG_INF * 0.5) return b;
    if (b <= NEG_INF * 0.5) return a;
    if (a < b) std::swap(a, b);
    double d = b - a;
    if (d < -22.0) return a;
    return a + std::log1p(std::exp(d));
}

struct SOEIntronKernel {
    static constexpr int K_POLY = 10;
    int l_min = 25;
    bool has_e2 = false;
    double log_w_e2 = NEG_INF;
    double lam_e2 = 0.035;
    int n_exp = 0;
    double log_w[1 + K_POLY]{};
    double lam[1 + K_POLY]{};

    void init(const IntronModel& im) {
        l_min = im.l_min;
        has_e2 = (im.w_k[0] > 1e-9 && im.r_k[0] == 2);
        log_w_e2 = NEG_INF;
        lam_e2 = im.lam_k[0];
        if (has_e2) {
            log_w_e2 = std::log(im.w_k[0]) + 2.0 * std::log(lam_e2);
        }
        n_exp = 0;
        for (int k = 0; k < 2; ++k) {
            if (im.w_k[k] > 1e-9 && im.r_k[k] == 1 && n_exp < 1 + K_POLY) {
                log_w[n_exp] = std::log(im.w_k[k]) + std::log(im.lam_k[k]);
                lam[n_exp] = im.lam_k[k];
                ++n_exp;
            }
        }
        if (im.w_poly > 1e-9) {
            const double u_lo = std::log(1e-7);
            const double u_hi = std::log(15.0 / std::max(1.0, im.l0));
            const double du = (u_hi - u_lo) / double(K_POLY - 1);
            const double base = std::log(im.w_poly) - im.log_Z_poly + std::log(du) - std::lgamma(im.alpha);
            for (int j = 0; j < K_POLY; ++j) {
                const double u = u_lo + j * du;
                const double t = std::exp(u);
                const double lw = base + im.alpha * u - t * im.l0;
                if (lw > -60.0 && n_exp < 1 + K_POLY) {
                    log_w[n_exp] = lw;
                    lam[n_exp] = im.gamma + t;
                    ++n_exp;
                }
            }
        }
        // Normalize discrete kernel mass over d in [0, 2e6)
        double z = 0.0;
        for (int d = 0; d < 2000; ++d) z += std::exp(log_prob_d(double(d)));
        double x = 2000.0;
        while (x < 2e6) {
            double st = std::max(1.0, x * 0.02);
            z += st * std::exp(log_prob_d(x + 0.5 * st));
            x += st;
        }
        const double lz = std::log(std::max(1e-12, z));
        if (has_e2) log_w_e2 -= lz;
        for (int j = 0; j < n_exp; ++j) log_w[j] -= lz;
    }

    inline double log_prob_d(double d) const noexcept {
        double acc = has_e2 ? (log_w_e2 + std::log(d + 0.5) - lam_e2 * d) : NEG_INF;
        for (int j = 0; j < n_exp; ++j) {
            acc = fb_logaddexp(acc, log_w[j] - lam[j] * d);
        }
        return acc;
    }

    inline double log_prob(int ell) const noexcept {
        if (ell < l_min) return NEG_INF;
        return log_prob_d(double(ell - l_min));
    }
};

struct SOEIntronBank {
    const SOEIntronKernel* kn = nullptr;
    struct Delayed { uint32_t r_ready; double v; };
    std::vector<Delayed> dq;
    size_t dq_head = 0;
    double e2_a = NEG_INF;
    double e2_b = NEG_INF;
    uint32_t e2_r = 0;
    double exp_s[1 + SOEIntronKernel::K_POLY]{};

    void init(const SOEIntronKernel* k) {
        kn = k;
        dq.clear();
        dq_head = 0;
        e2_a = e2_b = NEG_INF;
        e2_r = 0;
        for (int j = 0; j < 1 + SOEIntronKernel::K_POLY; ++j) exp_s[j] = NEG_INF;
    }

    void release() {
        std::vector<Delayed>{}.swap(dq);
        dq_head = 0;
    }

    inline void enqueue(uint32_t r_pos, double v) {
        if (v <= NEG_INF * 0.5) return;
        dq.push_back({r_pos + uint32_t(kn->l_min), v});
    }

    inline void advance_e2(uint32_t r) noexcept {
        if (!kn->has_e2 || r <= e2_r) return;
        if (e2_a <= NEG_INF * 0.5) { e2_r = r; return; }
        const double dl = double(r - e2_r);
        const double dec = kn->lam_e2 * dl;
        if (dec > 200.0) { e2_a = e2_b = NEG_INF; e2_r = r; return; }
        e2_b = fb_logaddexp(e2_b, e2_a + std::log(dl)) - dec;
        e2_a -= dec;
        e2_r = r;
    }

    inline void flush_up_to(uint32_t r) {
        const int ne = kn->n_exp;
        while (dq_head < dq.size() && dq[dq_head].r_ready <= r) {
            const uint32_t rr = dq[dq_head].r_ready;
            const double v = dq[dq_head].v;
            ++dq_head;
            if (kn->has_e2) {
                advance_e2(rr);
                e2_a = fb_logaddexp(e2_a, v);
                e2_b = fb_logaddexp(e2_b, v - 0.6931471805599453);
            }
            const double dr = double(rr);
            for (int j = 0; j < ne; ++j) {
                exp_s[j] = fb_logaddexp(exp_s[j], v + kn->lam[j] * dr);
            }
        }
        if (dq_head >= 4096) {
            dq.erase(dq.begin(), dq.begin() + std::ptrdiff_t(dq_head));
            dq_head = 0;
        }
    }

    inline double query(uint32_t r) {
        flush_up_to(r);
        double acc = NEG_INF;
        if (kn->has_e2 && e2_b > NEG_INF * 0.5) {
            advance_e2(r);
            if (e2_b > NEG_INF * 0.5) acc = e2_b + kn->log_w_e2;
        }
        const int ne = kn->n_exp;
        const double dr = double(r);
        double mx = acc;
        double vals[1 + SOEIntronKernel::K_POLY];
        for (int j = 0; j < ne; ++j) {
            const double v = (exp_s[j] > NEG_INF * 0.5) ? (exp_s[j] - kn->lam[j] * dr + kn->log_w[j]) : NEG_INF;
            vals[j] = v;
            if (v > mx) mx = v;
        }
        if (mx <= NEG_INF * 0.5) return NEG_INF;
        double sum = (acc > mx - 22.0) ? std::exp(acc - mx) : 0.0;
        for (int j = 0; j < ne; ++j) {
            if (vals[j] > mx - 22.0) sum += std::exp(vals[j] - mx);
        }
        return mx + std::log(sum);
    }
};

inline DecodeResult decode_strand_fb_mea(
    const std::string& chrom_name,
    char strand_char,
    const std::vector<uint8_t>& seq,
    const CodingModel::FramePrefixSums& pref,
    const IntronModel& im,
    const StrandEvidence& ev,
    const std::vector<SparseEvent>& events,
    bool allow_partial_5p,
    bool allow_partial_3p,
    const GeneticCode& gcode = GeneticCode::from_table(1),
    const uint8_t* gc_bin = nullptr,
    const std::vector<double>* neg_log_p0_ag = nullptr,
    const SOEIntronKernel* pre_kn = nullptr,
    double* out_logz_fwd = nullptr,
    double* out_logz_bwd = nullptr,
    bool floor_off = false,
    const double* intron_pref = nullptr
) {
    // Computational sparsification thresholds (zero effect on evidence-supported sites):
    //   SITE_BND_FLOOR = -3.0 nats (~5% Kraft-calibrated LLR vs background)
    //   POST_KEEP      = 0.015 minimum marginal posterior to enter the sparse MEA DAG
    //   MEA_THRESH     = 0.50 exact canonical gamma = 1 F1-balanced payoff (P(f) - 0.5)
    //   long_ex_cut    = exact length where exon_def_log_prior hits its flat -3.2 floor
    const float SITE_BND_FLOOR = floor_off ? -1e9f : -3.0f;
    constexpr double POST_KEEP = 0.015;
    constexpr double MEA_THRESH = 0.50;
    const uint32_t long_ex_cut = im.exon_def_flat_len();
    const double log_pkeep = std::log(POST_KEEP);

    const size_t L = seq.size();
    DecodeResult out;
    if (!im.enabled || L < 9 || events.size() < 2) return out;

    // Retain all starts, stops, tile edges, evidence-touched splice sites, and sites above SITE_BND_FLOOR
    std::vector<uint32_t> keep_idx;
    keep_idx.reserve(events.size() / 2 + 16);
    for (size_t k = 0; k < events.size(); ++k) {
        const auto& e = events[k];
        if (e.kind == EV_DONOR || e.kind == EV_ACCEPTOR) {
            if ((e.flags & 1) || e.bnd_score > SITE_BND_FLOOR) keep_idx.push_back(uint32_t(k));
        } else {
            keep_idx.push_back(uint32_t(k));
        }
    }
    const size_t M = keep_idx.size();
    if (M < 2) return out;

    std::vector<int> ev_to_don(M, -1), ev_to_acc(M, -1), ev_to_sta(M, -1), ev_to_sto(M, -1);
    int n_don = 0, n_acc = 0, n_sta = 0, n_sto = 0;
    for (size_t i = 0; i < M; ++i) {
        switch (events[keep_idx[i]].kind) {
            case EV_DONOR:    ev_to_don[i] = n_don++; break;
            case EV_ACCEPTOR: ev_to_acc[i] = n_acc++; break;
            case EV_START:    ev_to_sta[i] = n_sta++; break;
            case EV_STOP:     ev_to_sto[i] = n_sto++; break;
            default: break;
        }
    }

    auto get_ag_norm = [&](uint32_t x) noexcept -> double {
        if (neg_log_p0_ag && !neg_log_p0_ag->empty()) {
            size_t gi = gc_bin ? std::min<size_t>(gc_bin[x], neg_log_p0_ag->size() - 1) : 0;
            return (*neg_log_p0_ag)[gi];
        }
        return 2.772588722239781;
    };
    auto first_codon_ge = [](int f, size_t pos) noexcept -> size_t {
        return (pos <= size_t(f)) ? 0 : ((pos - size_t(f) + 2) / 3);
    };
    auto end_codon_le = [&](int f, size_t pos) noexcept -> size_t {
        if (pos < size_t(f) + 3) return 0;
        size_t k = (pos - size_t(f)) / 3;
        return std::min(k, pref.pref[f].size() - 1);
    };
    auto int_body = [&](uint32_t d_pos, uint32_t a_end) noexcept -> double {
        return (intron_pref && a_end > d_pos) ? (intron_pref[a_end] - intron_pref[d_pos]) : 0.0;
    };

    SOEIntronKernel kn_local;
    if (!pre_kn) kn_local.init(im);
    const SOEIntronKernel& kn = pre_kn ? *pre_kn : kn_local;

    // Reverse index for evidence introns (sorted deterministically per donor)
    std::unordered_map<uint32_t, std::vector<std::tuple<uint32_t, int, float>>> ev_by_don;
    for (const auto& [apos, vec] : ev.evid_introns_by_acc) {
        for (const auto& [dpos, rph, lbf] : vec) ev_by_don[dpos].push_back({apos, rph, lbf});
    }
    for (auto& [dp, vec] : ev_by_don) {
        std::sort(vec.begin(), vec.end());
    }

    std::vector<double> alpha_sta_out(n_sta, NEG_INF);
    std::vector<double> alpha_stop_in(n_sto, NEG_INF);
    std::vector<double> alpha_don_out(size_t(n_don) * 6, NEG_INF);
    std::vector<double> alpha_acc_out(size_t(n_acc) * 3, NEG_INF);
    std::vector<double> alpha_acc_in(size_t(n_acc) * 6, NEG_INF);
    double alpha_p5_out[3] = {NEG_INF, NEG_INF, NEG_INF};

    // ==================== FORWARD PASS ====================
    struct FwdEntry {
        double sc = NEG_INF;
        size_t k = 0;
        uint32_t exon_start = 0;
        bool is_internal = false;
        bool is_long = false;
    };
    std::vector<FwdEntry> act[3];
    for (int f = 0; f < 3; ++f) act[f].reserve(16);

    auto adv_fwd = [&](int f, uint32_t target_pos) {
        auto& vec = act[f];
        if (vec.empty()) return;
        const size_t knw = end_codon_le(f, target_pos);
        size_t w = 0;
        for (size_t i = 0; i < vec.size(); ++i) {
            auto& a = vec[i];
            if (knw > a.k) {
                if (pref.stops[f][knw] != pref.stops[f][a.k]) continue;
                a.sc += pref.pref[f][knw] - pref.pref[f][a.k];
                a.k = knw;
            }
            if (w != i) vec[w] = a;
            ++w;
        }
        vec.resize(w);
    };

    double a_ig = 0.0;
    if (allow_partial_5p) {
        for (int f = 0; f < 3; ++f) {
            alpha_p5_out[f] = a_ig + im.log_gene_init + im.log_edge_partial;
            act[f].push_back({alpha_p5_out[f], first_codon_ge(f, f), uint32_t(f), false, false});
        }
    }

    SOEIntronBank bank_u2[6], bank_u12[6];
    for (int s = 0; s < 6; ++s) { bank_u2[s].init(&kn); bank_u12[s].init(&kn); }

    struct PendingTAF { uint32_t donor_pos = 0; int frame = -1; std::vector<FwdEntry> entries; } pta_f;

    std::unordered_map<uint32_t, std::array<double, 6>> ev_don_a;
    std::unordered_map<uint32_t, bool> ev_don_u12;

    const bool use_nc = ev.has_rna();
    double a_nc_ex = NEG_INF;
    std::unordered_map<uint32_t, double> ev_don_anc;

    for (size_t i = 0; i < M; ++i) {
        const auto& e = events[keep_idx[i]];
        const uint32_t x = e.pos;
        if (e.kind == EV_LEFT_EDGE) continue;

        if (e.kind == EV_START) {
            const int f = int(x % 3);
            adv_fwd(f, x);
            const double so = a_ig + im.log_gene_init + double(e.bnd_score);
            alpha_sta_out[ev_to_sta[i]] = so;
            act[f].push_back({so, first_codon_ge(f, x), x, false, false});
            int first_init = -1;
            size_t w = 0;
            for (size_t j = 0; j < act[f].size(); ++j) {
                auto& a = act[f][j];
                if (!a.is_internal && a.exon_start + 3 <= x) {
                    if (first_init < 0) { first_init = int(w); if (w != j) act[f][w] = a; ++w; }
                    else { act[f][first_init].sc = fb_logaddexp(act[f][first_init].sc, a.sc); }
                } else {
                    if (w != j) act[f][w] = a;
                    ++w;
                }
            }
            act[f].resize(w);
        } else if (e.kind == EV_STOP) {
            const int f = int(x % 3);
            adv_fwd(f, x);
            if (!act[f].empty()) {
                if (gcode.stop_tag && x + 3 < L && seq[x] == 3 && seq[x + 1] == 0 && seq[x + 2] == 2 &&
                    (seq[x + 3] == 3 || seq[x + 3] == 1)) {
                    pta_f.entries.clear();
                    for (const auto& a : act[f]) if (x + 2 >= a.exon_start + 3) pta_f.entries.push_back(a);
                    if (!pta_f.entries.empty()) { pta_f.donor_pos = x + 2; pta_f.frame = f; }
                }
                double sum_f = NEG_INF;
                for (const auto& a : act[f]) sum_f = fb_logaddexp(sum_f, a.sc);
                const double st_in = sum_f + double(e.bnd_score);
                a_ig = fb_logaddexp(a_ig, st_in);
                alpha_stop_in[ev_to_sto[i]] = st_in;
            }
            act[f].clear();
        } else if (e.kind == EV_DONOR) {
            for (int f = 0; f < 3; ++f) adv_fwd(f, x);
            const bool is_u12 = (e.subtype == 2);
            auto* bank = is_u12 ? bank_u12 : bank_u2;
            const int di = ev_to_don[i];
            double sig_sum[6] = {NEG_INF, NEG_INF, NEG_INF, NEG_INF, NEG_INF, NEG_INF};
            const double d_base = double(e.bnd_score) + im.log_intron_open;
            auto add_from = [&](int f, const FwdEntry& a) {
                if (a.sc <= NEG_INF * 0.5 || x < a.exon_start + 3) return;
                const int ph = intron_phase_at_donor(x, f);
                const int sig = donor_sigma(seq.data(), x, ph);
                const double ep = a.is_internal ? (a.is_long ? IntronModel::EXON_DEF_FLOOR : im.exon_def_log_prior(x - a.exon_start)) : 0.0;
                sig_sum[sig] = fb_logaddexp(sig_sum[sig], a.sc + d_base + ep);
            };
            for (int f = 0; f < 3; ++f) {
                int first_long = -1;
                size_t w = 0;
                for (size_t j = 0; j < act[f].size(); ++j) {
                    auto& a = act[f][j];
                    add_from(f, a);
                    if (a.is_internal && x >= a.exon_start + long_ex_cut) a.is_long = true;
                    if (a.is_long) {
                        if (first_long < 0) { first_long = int(w); if (w != j) act[f][w] = a; ++w; }
                        else { act[f][first_long].sc = fb_logaddexp(act[f][first_long].sc, a.sc); }
                    } else {
                        if (w != j) act[f][w] = a;
                        ++w;
                    }
                }
                act[f].resize(w);
            }
            if (!is_u12 && pta_f.frame >= 0 && pta_f.donor_pos == x) {
                for (const auto& a : pta_f.entries) add_from(pta_f.frame, a);
                pta_f.frame = -1;
                pta_f.entries.clear();
            }
            const double ip_d_fwd = intron_pref ? intron_pref[x] : 0.0;
            for (int s = 0; s < 6; ++s) {
                alpha_don_out[size_t(di) * 6 + s] = sig_sum[s];
                if (sig_sum[s] > NEG_INF * 0.5) bank[s].enqueue(x, sig_sum[s] - ip_d_fwd);
            }
            const bool need_c = (e.flags & 1) && (ev_by_don.count(x) > 0);
            if (need_c) {
                std::array<double, 6> arr;
                for (int s = 0; s < 6; ++s) arr[s] = sig_sum[s];
                ev_don_a[x] = arr;
                ev_don_u12[x] = is_u12;
            }
            if (use_nc && !is_u12 && need_c) {
                // Competing RNA-driven spliced non-coding track: initiate at this RNA-supported donor
                // without accumulating log_lnc_init into a_nc_ex or summing over unsupported background donors.
                const double nd = fb_logaddexp(a_nc_ex, a_ig + im.log_lnc_init) + d_base;
                if (nd > NEG_INF * 0.5) ev_don_anc[x] = nd;
            }
        } else if (e.kind == EV_ACCEPTOR) {
            const uint32_t as = x + 2;
            const bool is_u12 = (e.subtype == 1);
            auto* bank = is_u12 ? bank_u12 : bank_u2;
            const int ai = ev_to_acc[i];
            // Advance existing active spans only to x (not x + 2) to avoid overshooting AGT donors at x + 1
            for (int f = 0; f < 3; ++f) adv_fwd(f, x);
            const double agn = get_ag_norm(x);
            const double a_base = double(e.bnd_score) + agn;
            auto ev_it = (e.flags & 1) ? ev.evid_introns_by_acc.find(x) : ev.evid_introns_by_acc.end();
            double f_sum[3] = {NEG_INF, NEG_INF, NEG_INF};
            for (int s = 0; s < 6; ++s) {
                if (!sigma_allows_acceptor(s, seq.data(), as, L, gcode)) continue;
                const int ph = SIGMA_PHASE[s];
                const int fn = exon_frame_after_intron(as, ph);
                const double ip_as_fwd = intron_pref ? intron_pref[as] : 0.0;
                double ain = bank[s].query(as);
                if (ain > NEG_INF * 0.5) ain += ip_as_fwd;
                if (ev_it != ev.evid_introns_by_acc.end()) {
                    for (const auto& [d_pos, req_ph, log_bf] : ev_it->second) {
                        if (req_ph >= 0 && req_ph != ph) continue;
                        auto cit = ev_don_a.find(d_pos);
                        if (cit == ev_don_a.end() || ev_don_u12[d_pos] != is_u12) continue;
                        const double ad = cit->second[s];
                        if (ad <= NEG_INF * 0.5) continue;
                        const int ilen = int(as) - int(d_pos);
                        const double lp = kn.log_prob(ilen);
                        const double ib = int_body(d_pos, as);
                        if (lp > NEG_INF * 0.5) {
                            if (log_bf > 1e-6f) ain = fb_logaddexp(ain, ad + lp + ib + std::log(std::expm1(double(log_bf))));
                        } else {
                            ain = fb_logaddexp(ain, ad - 14.0 + ib + double(log_bf));
                        }
                    }
                }
                alpha_acc_in[size_t(ai) * 6 + s] = ain;
                if (ain > NEG_INF * 0.5) f_sum[fn] = fb_logaddexp(f_sum[fn], ain + a_base);
            }
            for (int fn = 0; fn < 3; ++fn) {
                alpha_acc_out[size_t(ai) * 3 + fn] = f_sum[fn];
                if (f_sum[fn] > NEG_INF * 0.5) act[fn].push_back({f_sum[fn], first_codon_ge(fn, as), as, true, false});
            }
            if (use_nc && !is_u12 && ev_it != ev.evid_introns_by_acc.end()) {
                double ncin = NEG_INF;
                for (const auto& [d_pos, req_ph, log_bf] : ev_it->second) {
                    if (req_ph >= 0) continue;
                    auto cit = ev_don_anc.find(d_pos);
                    if (cit == ev_don_anc.end() || cit->second <= NEG_INF * 0.5) continue;
                    const int ilen = int(as) - int(d_pos);
                    const double lp = kn.log_prob(ilen);
                    const double w_int = ((lp > NEG_INF * 0.5) ? (lp + double(log_bf)) : (-14.0 + double(log_bf))) + int_body(d_pos, as);
                    ncin = fb_logaddexp(ncin, cit->second + w_int);
                }
                if (ncin > NEG_INF * 0.5) {
                    const double ncout = ncin + a_base;
                    a_nc_ex = fb_logaddexp(a_nc_ex, ncout);
                    a_ig = fb_logaddexp(a_ig, ncout);
                }
            }
        } else if (e.kind == EV_RIGHT_EDGE && allow_partial_3p) {
            for (int f = 0; f < 3; ++f) {
                adv_fwd(f, uint32_t(L));
                double sum_f = NEG_INF;
                for (const auto& a : act[f]) sum_f = fb_logaddexp(sum_f, a.sc);
                a_ig = fb_logaddexp(a_ig, sum_f + im.log_edge_partial);
            }
        }
    }

    // Release forward-only scratch before backward allocation
    for (int s = 0; s < 6; ++s) { bank_u2[s].release(); bank_u12[s].release(); }
    for (int f = 0; f < 3; ++f) std::vector<FwdEntry>{}.swap(act[f]);
    ev_don_a.clear();
    ev_don_u12.clear();
    ev_don_anc.clear();

    const double logZ = a_ig;
    if (out_logz_fwd) *out_logz_fwd = logZ;

    // ==================== BACKWARD PASS + MARGINAL EXTRACTION ====================
    enum ExonType : uint8_t { EX_SINGLE = 0, EX_INIT = 1, EX_INTERNAL = 2, EX_TERM = 3 };
    struct MEAExon {
        uint8_t type;
        uint8_t frame;
        uint8_t is_p5 : 1;
        uint8_t is_p3 : 1;
        uint8_t don_sig : 3;
        uint8_t pad : 3;
        uint32_t s, e;
        int acc_id, don_id;
        double post;
        double llr;
    };
    std::vector<MEAExon> cand_exons;
    cand_exons.reserve(std::min<size_t>(4096, M));

    struct HotDon { uint32_t pos; int di; uint8_t sig; bool is_u12; double alpha_out; };
    struct HotAcc { uint32_t pos; int ai; uint8_t sig; uint8_t f_next; bool is_u12; double beta_in; };
    std::vector<HotDon> hot_dons_u2[6], hot_dons_u12[6];
    std::vector<HotAcc> hot_accs_u2[6], hot_accs_u12[6];
    std::vector<double> p_don_tot(n_don, 0.0), p_acc_tot(n_acc, 0.0);
    std::unordered_map<uint32_t, double> p_sta_map, p_stop_map;

    struct BwdDonEntry {
        double sc = NEG_INF;
        size_t k = 0;
        uint32_t d_pos = 0;
        int di = -1;
        uint8_t sig = 0;
        bool is_long = false;
        float d_bnd = 0.0f;
    };
    std::vector<BwdDonEntry> bdon[3];
    for (int f = 0; f < 3; ++f) bdon[f].reserve(16);

    double bterm_sc[3] = {NEG_INF, NEG_INF, NEG_INF};
    size_t bterm_k[3] = {0, 0, 0};
    uint32_t bterm_end[3] = {0, 0, 0};
    bool bterm_p3[3] = {false, false, false};
    float bterm_bnd[3] = {0.0f, 0.0f, 0.0f};

    auto adv_bwd = [&](int f, uint32_t exon_start) {
        const size_t k0 = first_codon_ge(f, exon_start);
        if (bterm_sc[f] > NEG_INF * 0.5 && bterm_k[f] > k0) {
            if (pref.stops[f][bterm_k[f]] != pref.stops[f][k0]) bterm_sc[f] = NEG_INF;
            else { bterm_sc[f] += pref.pref[f][bterm_k[f]] - pref.pref[f][k0]; bterm_k[f] = k0; }
        }
        auto& vec = bdon[f];
        size_t w = 0;
        for (size_t j = 0; j < vec.size(); ++j) {
            auto& d = vec[j];
            if (d.k > k0) {
                if (pref.stops[f][d.k] != pref.stops[f][k0]) continue;
                d.sc += pref.pref[f][d.k] - pref.pref[f][k0];
                d.k = k0;
            }
            if (w != j) vec[w] = d;
            ++w;
        }
        vec.resize(w);
    };

    for (int s = 0; s < 6; ++s) { bank_u2[s].init(&kn); bank_u12[s].init(&kn); }
    const uint32_t RMAX = uint32_t(L + 4);
    auto rev_r = [&](uint32_t pos) noexcept -> uint32_t { return RMAX - pos; };

    struct PendingTAB { bool active = false; uint32_t stop_pos = 0; int frame = -1; BwdDonEntry ent; } pta_b;
    double b_ig = 0.0;
    double b_nc_ex = NEG_INF;
    std::unordered_map<uint32_t, std::array<double, 6>> ev_acc_b;
    std::unordered_map<uint32_t, bool> ev_acc_u12;
    std::unordered_map<uint32_t, double> ev_acc_bnc;

    for (size_t i = M; i-- > 0; ) {
        const auto& e = events[keep_idx[i]];
        const uint32_t x = e.pos;

        if (e.kind == EV_RIGHT_EDGE) {
            if (allow_partial_3p) {
                for (int f = 0; f < 3; ++f) {
                    bterm_sc[f] = b_ig + im.log_edge_partial;
                    bterm_k[f] = end_codon_le(f, L);
                    bterm_end[f] = uint32_t(L);
                    bterm_p3[f] = true;
                    bterm_bnd[f] = float(im.log_edge_partial);
                }
            }
        } else if (e.kind == EV_STOP) {
            const int f = int(x % 3);
            bdon[f].clear();
            bterm_sc[f] = b_ig + double(e.bnd_score);
            bterm_k[f] = end_codon_le(f, x);
            bterm_end[f] = x + 3;
            bterm_p3[f] = false;
            bterm_bnd[f] = e.bnd_score;
            const double ast = alpha_stop_in[ev_to_sto[i]];
            if (ast > NEG_INF * 0.5 && (ast + b_ig - logZ) >= log_pkeep) {
                p_stop_map[x + 3] = std::min(1.0, std::exp(ast + b_ig - logZ));
            }
            if (pta_b.active && pta_b.stop_pos > x) pta_b.active = false;
            if (pta_b.active && pta_b.stop_pos == x && pta_b.frame == f) {
                bdon[f].push_back(pta_b.ent);
                pta_b.active = false;
            }
        } else if (e.kind == EV_DONOR) {
            const bool is_u12 = (e.subtype == 2);
            auto* bank = is_u12 ? bank_u12 : bank_u2;
            const int di = ev_to_don[i];
            const uint32_t rd = rev_r(x);
            auto ev_it = (e.flags & 1) ? ev_by_don.find(x) : ev_by_don.end();
            double bout[6] = {NEG_INF, NEG_INF, NEG_INF, NEG_INF, NEG_INF, NEG_INF};
            const double ip_d_bwd = intron_pref ? intron_pref[x] : 0.0;
            for (int s = 0; s < 6; ++s) {
                double v = bank[s].query(rd);
                if (v > NEG_INF * 0.5) v -= ip_d_bwd;
                if (ev_it != ev_by_don.end()) {
                    const int ph = SIGMA_PHASE[s];
                    for (const auto& [a_pos, req_ph, log_bf] : ev_it->second) {
                        if (req_ph >= 0 && req_ph != ph) continue;
                        auto cit = ev_acc_b.find(a_pos);
                        if (cit == ev_acc_b.end() || ev_acc_u12[a_pos] != is_u12) continue;
                        const double ba = cit->second[s];
                        if (ba <= NEG_INF * 0.5) continue;
                        const int ilen = int(a_pos + 2) - int(x);
                        const double lp = kn.log_prob(ilen);
                        const double ib = int_body(x, a_pos + 2);
                        if (lp > NEG_INF * 0.5) {
                            if (log_bf > 1e-6f) v = fb_logaddexp(v, ba + lp + ib + std::log(std::expm1(double(log_bf))));
                        } else {
                            v = fb_logaddexp(v, ba - 14.0 + ib + double(log_bf));
                        }
                    }
                }
                bout[s] = v;
                const double ao = alpha_don_out[size_t(di) * 6 + s];
                if (ao > NEG_INF * 0.5 && v > NEG_INF * 0.5 && (ao + v - logZ) >= log_pkeep) {
                    const double pp = std::min(1.0, std::exp(ao + v - logZ));
                    p_don_tot[di] = std::min(1.0, p_don_tot[di] + pp);
                    (is_u12 ? hot_dons_u12[s] : hot_dons_u2[s]).push_back({x, di, uint8_t(s), is_u12, ao});
                }
            }
            const double d_base = double(e.bnd_score) + im.log_intron_open;
            const bool is_tagt = (gcode.stop_tag && !is_u12 && x >= 2 && x + 1 < L &&
                                  seq[x - 2] == 3 && seq[x - 1] == 0 && seq[x] == 2 &&
                                  (seq[x + 1] == 3 || seq[x + 1] == 1));
            const int tagt_f = is_tagt ? int((x - 2) % 3) : -1;
            for (int f = 0; f < 3; ++f) {
                const int ph = intron_phase_at_donor(x, f);
                const int sig = donor_sigma(seq.data(), x, ph);
                if (bout[sig] <= NEG_INF * 0.5) continue;
                const BwdDonEntry ent{
                    bout[sig] + d_base,
                    end_codon_le(f, (is_tagt && f == tagt_f) ? (x - 2) : x),
                    x, di, uint8_t(sig), false, e.bnd_score
                };
                if (is_tagt && f == tagt_f) pta_b = {true, x - 2, f, ent};
                else bdon[f].push_back(ent);
            }
            if (use_nc && !is_u12 && (e.flags & 1)) {
                double ncb = NEG_INF;
                if (ev_it != ev_by_don.end()) {
                    for (const auto& [a_pos, req_ph, log_bf] : ev_it->second) {
                        if (req_ph >= 0) continue;
                        auto cit = ev_acc_bnc.find(a_pos);
                        if (cit == ev_acc_bnc.end() || cit->second <= NEG_INF * 0.5) continue;
                        const int ilen = int(a_pos + 2) - int(x);
                        const double lp = kn.log_prob(ilen);
                        const double w_int = ((lp > NEG_INF * 0.5) ? (lp + double(log_bf)) : (-14.0 + double(log_bf))) + int_body(x, a_pos + 2);
                        ncb = fb_logaddexp(ncb, cit->second + w_int);
                    }
                }
                if (ncb > NEG_INF * 0.5) {
                    const double nc_in = ncb + d_base;
                    b_nc_ex = fb_logaddexp(b_nc_ex, nc_in);
                    b_ig = fb_logaddexp(b_ig, nc_in + im.log_lnc_init);
                }
            }
        } else if (e.kind == EV_ACCEPTOR) {
            const uint32_t as = x + 2;
            const bool is_u12 = (e.subtype == 1);
            auto* bank = is_u12 ? bank_u12 : bank_u2;
            const int ai = ev_to_acc[i];
            for (int f = 0; f < 3; ++f) adv_bwd(f, as);
            const double agn = get_ag_norm(x);
            const double a_base = double(e.bnd_score) + agn;
            double bout_f[3] = {NEG_INF, NEG_INF, NEG_INF};
            for (int f = 0; f < 3; ++f) {
                const double ao_f = alpha_acc_out[size_t(ai) * 3 + f];
                if (bterm_sc[f] > NEG_INF * 0.5) {
                    bout_f[f] = fb_logaddexp(bout_f[f], bterm_sc[f]);
                    if (ao_f > NEG_INF * 0.5 && (ao_f + bterm_sc[f] - logZ) >= log_pkeep) {
                        const double pp = std::min(1.0, std::exp(ao_f + bterm_sc[f] - logZ));
                        const double cod = pref.query(f, as, bterm_end[f] - (bterm_p3[f] ? 0 : 3));
                        const double llr = a_base + cod + double(bterm_bnd[f]);
                        cand_exons.push_back({EX_TERM, uint8_t(f), 0, uint8_t(bterm_p3[f] ? 1 : 0), 0, 0,
                                              as, bterm_end[f], ai, -1, pp, llr});
                    }
                }
                double long_tot = NEG_INF;
                for (size_t j = 0; j < bdon[f].size(); ++j) {
                    const auto& d = bdon[f][j];
                    if (d.d_pos >= as + 3) {
                        const double ep = d.is_long ? IntronModel::EXON_DEF_FLOOR : im.exon_def_log_prior(d.d_pos - as);
                        const double dv = d.sc + ep;
                        bout_f[f] = fb_logaddexp(bout_f[f], dv);
                        if (!d.is_long && ao_f > NEG_INF * 0.5 && (ao_f + dv - logZ) >= log_pkeep) {
                            const double pp = std::min(1.0, std::exp(ao_f + dv - logZ));
                            const double cod = pref.query(f, as, d.d_pos);
                            const double llr = a_base + cod + ep + double(d.d_bnd) + im.log_intron_open;
                            cand_exons.push_back({EX_INTERNAL, uint8_t(f), 0, 0, d.sig, 0,
                                                  as, d.d_pos, ai, d.di, pp, llr});
                        }
                    }
                    if (d.is_long || d.d_pos >= as + long_ex_cut) {
                        long_tot = fb_logaddexp(long_tot, d.sc);
                    }
                }
                // Fold only long donors whose share exp(d.sc - long_tot) < POST_KEEP into the single
                // anonymous is_long residual bucket: by sum_k P(u -> d_k) <= 1, they can never reach
                // POST_KEEP at any upstream site, logZ stays exact, arbitrarily long exons keep identity,
                // and at most floor(1 / POST_KEEP) unmerged long donors can coexist per frame.
                if (long_tot > NEG_INF * 0.5) {
                    const double long_keep_cut = long_tot + log_pkeep - 1e-6;
                    int first_long = -1;
                    size_t w = 0;
                    for (size_t j = 0; j < bdon[f].size(); ++j) {
                        auto& d = bdon[f][j];
                        const bool past = (d.is_long || d.d_pos >= as + long_ex_cut);
                        if (past && (d.is_long || d.sc < long_keep_cut)) {
                            d.is_long = true;
                            if (first_long < 0) { first_long = int(w); if (w != j) bdon[f][w] = d; ++w; }
                            else { bdon[f][first_long].sc = fb_logaddexp(bdon[f][first_long].sc, d.sc); }
                        } else {
                            if (w != j) bdon[f][w] = d;
                            ++w;
                        }
                    }
                    bdon[f].resize(w);
                }
            }
            const uint32_t ra = rev_r(as);
            const bool need_c = (e.flags & 1) && (ev.evid_introns_by_acc.count(x) > 0);
            std::array<double, 6> bin_arr;
            bin_arr.fill(NEG_INF);
            for (int s = 0; s < 6; ++s) {
                if (!sigma_allows_acceptor(s, seq.data(), as, L, gcode)) continue;
                const int ph = SIGMA_PHASE[s];
                const int fn = exon_frame_after_intron(as, ph);
                if (bout_f[fn] <= NEG_INF * 0.5) continue;
                const double bin = bout_f[fn] + a_base;
                bin_arr[s] = bin;
                const double ip_as_bwd = intron_pref ? intron_pref[as] : 0.0;
                bank[s].enqueue(ra, bin + ip_as_bwd);
                const double ain = alpha_acc_in[size_t(ai) * 6 + s];
                if (ain > NEG_INF * 0.5 && (ain + bin - logZ) >= log_pkeep) {
                    const double pp = std::min(1.0, std::exp(ain + bin - logZ));
                    p_acc_tot[ai] = std::min(1.0, p_acc_tot[ai] + pp);
                    (is_u12 ? hot_accs_u12[s] : hot_accs_u2[s]).push_back({x, ai, uint8_t(s), uint8_t(fn), is_u12, bin});
                }
            }
            if (need_c) { ev_acc_b[x] = bin_arr; ev_acc_u12[x] = is_u12; }
            if (use_nc && !is_u12 && need_c) {
                const double ncout = fb_logaddexp(b_nc_ex, b_ig);
                if (ncout > NEG_INF * 0.5) ev_acc_bnc[x] = ncout + a_base;
            }
        } else if (e.kind == EV_START) {
            const int f = int(x % 3);
            adv_bwd(f, x);
            const double so_a = alpha_sta_out[ev_to_sta[i]];
            double bout = NEG_INF;
            if (bterm_sc[f] > NEG_INF * 0.5) {
                bout = fb_logaddexp(bout, bterm_sc[f]);
                if (so_a > NEG_INF * 0.5 && (so_a + bterm_sc[f] - logZ) >= log_pkeep) {
                    const double pp = std::min(1.0, std::exp(so_a + bterm_sc[f] - logZ));
                    const double cod = pref.query(f, x, bterm_end[f] - (bterm_p3[f] ? 0 : 3));
                    const double llr = im.log_gene_init + double(e.bnd_score) + cod + double(bterm_bnd[f]);
                    cand_exons.push_back({EX_SINGLE, uint8_t(f), 0, uint8_t(bterm_p3[f] ? 1 : 0), 0, 0,
                                          x, bterm_end[f], -1, -1, pp, llr});
                }
            }
            for (const auto& d : bdon[f]) {
                if (d.d_pos >= x + 3) {
                    bout = fb_logaddexp(bout, d.sc);
                    if (!d.is_long && so_a > NEG_INF * 0.5 && (so_a + d.sc - logZ) >= log_pkeep) {
                        const double pp = std::min(1.0, std::exp(so_a + d.sc - logZ));
                        const double cod = pref.query(f, x, d.d_pos);
                        const double llr = im.log_gene_init + double(e.bnd_score) + cod + double(d.d_bnd) + im.log_intron_open;
                        cand_exons.push_back({EX_INIT, uint8_t(f), 0, 0, d.sig, 0,
                                              x, d.d_pos, -1, d.di, pp, llr});
                    }
                }
            }
            if (bout > NEG_INF * 0.5) {
                if (so_a > NEG_INF * 0.5 && (so_a + bout - logZ) >= log_pkeep) {
                    p_sta_map[x] = std::min(1.0, std::exp(so_a + bout - logZ));
                }
                b_ig = fb_logaddexp(b_ig, im.log_gene_init + double(e.bnd_score) + bout);
            }
        } else if (e.kind == EV_LEFT_EDGE && allow_partial_5p) {
            for (int f = 0; f < 3; ++f) {
                adv_bwd(f, uint32_t(f));
                const double so_a = alpha_p5_out[f];
                double bout = NEG_INF;
                if (bterm_sc[f] > NEG_INF * 0.5) {
                    bout = fb_logaddexp(bout, bterm_sc[f]);
                    if (so_a > NEG_INF * 0.5 && (so_a + bterm_sc[f] - logZ) >= log_pkeep) {
                        const double pp = std::min(1.0, std::exp(so_a + bterm_sc[f] - logZ));
                        const double cod = pref.query(f, f, bterm_end[f] - (bterm_p3[f] ? 0 : 3));
                        const double llr = im.log_gene_init + im.log_edge_partial + cod + double(bterm_bnd[f]);
                        cand_exons.push_back({EX_SINGLE, uint8_t(f), 1, uint8_t(bterm_p3[f] ? 1 : 0), 0, 0,
                                              uint32_t(f), bterm_end[f], -1, -1, pp, llr});
                    }
                }
                for (const auto& d : bdon[f]) {
                    if (d.d_pos >= uint32_t(f) + 3) {
                        bout = fb_logaddexp(bout, d.sc);
                        if (!d.is_long && so_a > NEG_INF * 0.5 && (so_a + d.sc - logZ) >= log_pkeep) {
                            const double pp = std::min(1.0, std::exp(so_a + d.sc - logZ));
                            const double cod = pref.query(f, f, d.d_pos);
                            const double llr = im.log_gene_init + im.log_edge_partial + cod + double(d.d_bnd) + im.log_intron_open;
                            cand_exons.push_back({EX_INIT, uint8_t(f), 1, 0, d.sig, 0,
                                                  uint32_t(f), d.d_pos, -1, d.di, pp, llr});
                        }
                    }
                }
                if (bout > NEG_INF * 0.5) b_ig = fb_logaddexp(b_ig, im.log_gene_init + im.log_edge_partial + bout);
            }
        }
    }
    if (out_logz_bwd) *out_logz_bwd = b_ig;

    // Release large alpha/bank buffers before sparse DAG assembly
    for (int s = 0; s < 6; ++s) { bank_u2[s].release(); bank_u12[s].release(); }
    for (int f = 0; f < 3; ++f) std::vector<BwdDonEntry>{}.swap(bdon[f]);
    std::vector<double>{}.swap(alpha_sta_out);
    std::vector<double>{}.swap(alpha_stop_in);
    std::vector<double>{}.swap(alpha_don_out);
    std::vector<double>{}.swap(alpha_acc_out);
    std::vector<double>{}.swap(alpha_acc_in);
    std::vector<uint32_t>{}.swap(keep_idx);
    std::vector<int>{}.swap(ev_to_don);
    std::vector<int>{}.swap(ev_to_acc);
    std::vector<int>{}.swap(ev_to_sta);
    std::vector<int>{}.swap(ev_to_sto);
    ev_acc_b.clear();
    ev_acc_u12.clear();
    ev_acc_bnc.clear();

    if (cand_exons.empty()) return out;

    // ==================== SPARSE HOT-INTRON EDGES ====================
    struct DNode { uint32_t pos; int di; uint8_t sig; };
    struct ANode { uint32_t pos; int ai; uint8_t sig; uint8_t f_next; };
    std::vector<DNode> dnodes;
    std::vector<ANode> anodes;
    std::unordered_map<uint64_t, int> dkey_to_id;
    auto mk_key = [](int idx, int sig) noexcept -> uint64_t {
        return (uint64_t(uint32_t(idx)) << 3) | uint64_t(sig);
    };

    struct MEAIntron { int dnode; int anode; double post; double llr; double ib; float ev_bf; float rna_ev_bf; };
    std::vector<MEAIntron> cand_introns;
    cand_introns.reserve(std::min<size_t>(4096, cand_exons.size()));

    uint32_t max_il = 1000000;
    for (uint32_t il = 500; il < 1000000; il = (il * 5) / 4) {
        if (kn.log_prob(int(il)) < -22.0) { max_il = il; break; }
    }

    auto build_introns = [&](std::vector<HotDon>& hds, std::vector<HotAcc>& has, int sig) {
        if (hds.empty() || has.empty()) return;
        std::reverse(hds.begin(), hds.end());
        std::reverse(has.begin(), has.end());
        std::vector<int> dn_ids(hds.size()), an_ids(has.size());
        for (size_t u = 0; u < hds.size(); ++u) {
            dn_ids[u] = int(dnodes.size());
            dkey_to_id[mk_key(hds[u].di, sig)] = dn_ids[u];
            dnodes.push_back({hds[u].pos, hds[u].di, uint8_t(sig)});
        }
        for (size_t v = 0; v < has.size(); ++v) {
            an_ids[v] = int(anodes.size());
            anodes.push_back({has[v].pos, has[v].ai, uint8_t(sig), has[v].f_next});
        }
        const int ph = SIGMA_PHASE[sig];
        size_t v_lo = 0;
        for (size_t u = 0; u < hds.size(); ++u) {
            const auto& hd = hds[u];
            while (v_lo < has.size() && has[v_lo].pos + 2 < hd.pos + uint32_t(kn.l_min)) ++v_lo;
            auto eit = ev_by_don.find(hd.pos);
            const bool has_ev_d = (eit != ev_by_don.end());
            for (size_t v = v_lo; v < has.size(); ++v) {
                const auto& ha = has[v];
                const uint32_t ilen = ha.pos + 2 - hd.pos;
                if (ilen > max_il) break;
                float best_bf = 0.0f;
                if (has_ev_d) {
                    for (const auto& [apos, rph, lbf] : eit->second) {
                        if (apos == ha.pos && (rph < 0 || rph == ph) && lbf > best_bf) best_bf = lbf;
                    }
                }
                const double lp = kn.log_prob(int(ilen)) + int_body(hd.pos, ha.pos + 2);
                const double logp = hd.alpha_out + lp + double(best_bf) + ha.beta_in - logZ;
                if (logp >= log_pkeep) {
                    float rna_bf = 0.0f;
                    if (best_bf > 0.0f && !ev.rna_junc_map.empty()) {
                        auto rit = ev.rna_junc_map.find(StrandEvidence::pack_pair(hd.pos, ha.pos));
                        if (rit != ev.rna_junc_map.end()) rna_bf = std::min(best_bf, rit->second);
                    }
                    cand_introns.push_back({dn_ids[u], an_ids[v], std::min(1.0, std::exp(logp)), lp + double(best_bf), int_body(hd.pos, ha.pos + 2), best_bf, rna_bf});
                }
            }
            if (has_ev_d) {
                for (const auto& [apos, rph, lbf] : eit->second) {
                    if (rph >= 0 && rph != ph) continue;
                    const int ilen = int(apos + 2) - int(hd.pos);
                    if (ilen >= kn.l_min && uint32_t(ilen) <= max_il) continue;
                    for (size_t v = 0; v < has.size() && has[v].pos <= apos; ++v) {
                        if (has[v].pos == apos) {
                            double lp = kn.log_prob(ilen);
                            if (lp <= NEG_INF * 0.5) lp = -14.0;
                            lp += int_body(hd.pos, apos + 2);
                            const double logp = hd.alpha_out + lp + double(lbf) + has[v].beta_in - logZ;
                            if (logp >= log_pkeep) {
                                float rna_bf = 0.0f;
                                if (lbf > 0.0f && !ev.rna_junc_map.empty()) {
                                    auto rit = ev.rna_junc_map.find(StrandEvidence::pack_pair(hd.pos, apos));
                                    if (rit != ev.rna_junc_map.end()) rna_bf = std::min(lbf, rit->second);
                                }
                                cand_introns.push_back({dn_ids[u], an_ids[v], std::min(1.0, std::exp(logp)), lp + double(lbf), int_body(hd.pos, apos + 2), lbf, rna_bf});
                            }
                            break;
                        }
                    }
                }
            }
        }
    };
    for (int s = 0; s < 6; ++s) {
        build_introns(hot_dons_u2[s], hot_accs_u2[s], s);
        build_introns(hot_dons_u12[s], hot_accs_u12[s], s);
    }

    // ==================== EXACT NON-OVERLAPPING DAG MEA DP ====================
    struct Step { uint32_t pos; uint8_t kind; uint32_t idx; }; // 0=IG_END, 1=DON_END, 2=INTRON, 3=EX_START
    std::vector<Step> steps;
    steps.reserve(cand_exons.size() * 2 + cand_introns.size());
    for (uint32_t ei = 0; ei < cand_exons.size(); ++ei) {
        const auto& ex = cand_exons[ei];
        steps.push_back({ex.s, 3, ei});
        steps.push_back({ex.e, uint8_t((ex.type == EX_SINGLE || ex.type == EX_TERM) ? 0 : 1), ei});
    }
    for (uint32_t ii = 0; ii < cand_introns.size(); ++ii) {
        steps.push_back({anodes[cand_introns[ii].anode].pos + 2, 2, ii});
    }
    std::sort(steps.begin(), steps.end(), [](const Step& a, const Step& b) {
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.kind != b.kind) return a.kind < b.kind;
        return a.idx < b.idx;
    });

    struct Trace { int prev; uint8_t is_intron; uint32_t idx; };
    std::vector<Trace> tr;
    tr.reserve(cand_exons.size() + cand_introns.size() + 8);
    auto add_tr = [&](int prev, uint8_t is_i, uint32_t idx) -> int {
        const int id = int(tr.size());
        tr.push_back({prev, is_i, idx});
        return id;
    };

    double dp_ig = 0.0;
    int dp_ig_id = -1;
    std::vector<double> dp_don(dnodes.size(), NEG_INF), dp_acc(anodes.size(), NEG_INF);
    std::vector<int> dp_don_id(dnodes.size(), -1), dp_acc_id(anodes.size(), -1);
    std::vector<double> ex_in_sc(cand_exons.size(), NEG_INF);
    std::vector<int> ex_in_id(cand_exons.size(), -1);

    std::unordered_map<uint64_t, std::vector<int>> af_to_anodes;
    for (size_t u = 0; u < anodes.size(); ++u) {
        const uint64_t ky = (uint64_t(uint32_t(anodes[u].ai)) << 2) | uint64_t(anodes[u].f_next);
        af_to_anodes[ky].push_back(int(u));
    }
    std::vector<int> ex_dnode(cand_exons.size(), -1);
    for (size_t ei = 0; ei < cand_exons.size(); ++ei) {
        const auto& ex = cand_exons[ei];
        if (ex.type == EX_INIT || ex.type == EX_INTERNAL) {
            auto it = dkey_to_id.find(mk_key(ex.don_id, ex.don_sig));
            if (it != dkey_to_id.end()) ex_dnode[ei] = it->second;
        }
    }

    auto ex_gain = [&](const MEAExon& ex) -> double {
        double g = ex.post - MEA_THRESH;
        if ((ex.type == EX_SINGLE || ex.type == EX_INIT) && !ex.is_p5) {
            auto it = p_sta_map.find(ex.s);
            g += ((it != p_sta_map.end()) ? it->second : ex.post) - MEA_THRESH;
        } else if (ex.type == EX_INTERNAL || ex.type == EX_TERM) {
            g += p_acc_tot[ex.acc_id] - MEA_THRESH;
        }
        if ((ex.type == EX_SINGLE || ex.type == EX_TERM) && !ex.is_p3) {
            auto it = p_stop_map.find(ex.e);
            g += ((it != p_stop_map.end()) ? it->second : ex.post) - MEA_THRESH;
        } else if (ex.type == EX_INIT || ex.type == EX_INTERNAL) {
            g += p_don_tot[ex.don_id] - MEA_THRESH;
        }
        return g;
    };

    for (const auto& st : steps) {
        if (st.kind == 0) {
            const uint32_t ei = st.idx;
            if (ex_in_sc[ei] <= NEG_INF * 0.5) continue;
            const double v = ex_in_sc[ei] + ex_gain(cand_exons[ei]);
            if (v > dp_ig) { dp_ig = v; dp_ig_id = add_tr(ex_in_id[ei], 0, ei); }
        } else if (st.kind == 1) {
            const uint32_t ei = st.idx;
            const int dn = ex_dnode[ei];
            if (dn < 0 || ex_in_sc[ei] <= NEG_INF * 0.5) continue;
            const double v = ex_in_sc[ei] + ex_gain(cand_exons[ei]);
            if (v > dp_don[dn]) { dp_don[dn] = v; dp_don_id[dn] = add_tr(ex_in_id[ei], 0, ei); }
        } else if (st.kind == 2) {
            const auto& in = cand_introns[st.idx];
            if (dp_don[in.dnode] <= NEG_INF * 0.5) continue;
            const double v = dp_don[in.dnode] + (in.post - MEA_THRESH);
            if (v > dp_acc[in.anode]) { dp_acc[in.anode] = v; dp_acc_id[in.anode] = add_tr(dp_don_id[in.dnode], 1, st.idx); }
        } else {
            const uint32_t ei = st.idx;
            const auto& ex = cand_exons[ei];
            if (ex.type == EX_SINGLE || ex.type == EX_INIT) {
                ex_in_sc[ei] = dp_ig;
                ex_in_id[ei] = dp_ig_id;
            } else {
                const uint64_t ky = (uint64_t(uint32_t(ex.acc_id)) << 2) | uint64_t(ex.frame);
                auto it = af_to_anodes.find(ky);
                if (it != af_to_anodes.end()) {
                    double best = NEG_INF;
                    int bid = -1;
                    for (int an : it->second) {
                        if (dp_acc[an] > best) { best = dp_acc[an]; bid = dp_acc_id[an]; }
                    }
                    ex_in_sc[ei] = best;
                    ex_in_id[ei] = bid;
                }
            }
        }
    }

    out.total_score_nats = dp_ig;
    std::vector<int> path;
    for (int cur = dp_ig_id; cur >= 0; cur = tr[cur].prev) path.push_back(cur);
    std::reverse(path.begin(), path.end());

    PredictedGene cur_g;
    bool in_g = false;
    auto finish = [&]() {
        if (!cur_g.exons.empty()) {
            size_t tot = 0, cum = 0;
            double cod = 0.0, uex_tot = 0.0;
            for (const auto& [s, e] : cur_g.exons) {
                tot += (e > s) ? (e - s) : 0;
                const int rem = (3 - int(cum % 3)) % 3;
                const int ef = int((s + rem) % 3);
                const double raw_q = pref.query(ef, s, e);
                const double pure_q = pref.query_pure_coding(ef, s, e);
                cod += pure_q;
                uex_tot += (raw_q - pure_q);
                cum += (e - s);
            }
            cur_g.coding_nats = cod;
            cur_g.score_nats -= uex_tot;
            if (strand_char == '-') {
                std::vector<std::pair<uint32_t, uint32_t>> fwd;
                fwd.reserve(cur_g.exons.size());
                for (auto rit = cur_g.exons.rbegin(); rit != cur_g.exons.rend(); ++rit) {
                    fwd.push_back({uint32_t(L - rit->second), uint32_t(L - rit->first)});
                }
                cur_g.exons = std::move(fwd);
            }
            if (tot >= 60) out.genes.push_back(std::move(cur_g));
        }
        cur_g = PredictedGene{};
        in_g = false;
    };

    for (int tid : path) {
        const auto& t = tr[tid];
        if (t.is_intron) {
            if (in_g) {
                cur_g.score_nats += cand_introns[t.idx].llr - cand_introns[t.idx].ib;
                cur_g.evidence_nats += double(cand_introns[t.idx].ev_bf); cur_g.rna_evidence_nats += double(cand_introns[t.idx].rna_ev_bf);
            }
        } else {
            const auto& ex = cand_exons[t.idx];
            if (ex.type == EX_SINGLE || ex.type == EX_INIT) {
                if (in_g) finish();
                in_g = true;
                cur_g = PredictedGene{};
                cur_g.chrom = chrom_name;
                cur_g.strand = strand_char;
                cur_g.partial_5p = (ex.is_p5 != 0);
            }
            if (in_g) {
                cur_g.exons.push_back({ex.s, ex.e});
                cur_g.score_nats += ex.llr;
                if (ex.type == EX_SINGLE || ex.type == EX_TERM) {
                    cur_g.partial_3p = (ex.is_p3 != 0);
                    finish();
                }
            }
        }
    }
    if (in_g) finish();
    return out;
}

} // namespace scansion
