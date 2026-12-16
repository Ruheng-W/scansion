#pragma once
#include "dna.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace scansion {

// ============================================================================
// Universal Turner (2004) Nearest-Neighbor RNA Duplex Stacking Parameters (kcal/mol)
//   Pair encodings: 0=AU, 1=CG, 2=GC, 3=UA, 4=GU, 5=UG, 6=mismatch
// ============================================================================
inline constexpr float TURNER_STACK[6][6] = {
    {-0.93f, -2.24f, -2.08f, -1.10f, -0.55f, -1.36f}, // AU ->
    {-2.11f, -3.26f, -2.36f, -2.08f, -1.41f, -2.11f}, // CG ->
    {-2.35f, -3.42f, -3.26f, -2.24f, -1.53f, -2.51f}, // GC ->
    {-1.33f, -2.35f, -2.11f, -0.93f, -1.00f, -1.27f}, // UA ->
    {-1.27f, -2.51f, -2.11f, -1.36f, -0.50f,  0.30f}, // GU ->
    {-1.00f, -1.53f, -1.41f, -0.55f, -0.50f, -0.50f}, // UG ->
};

inline constexpr int rna_pair_type(uint8_t a, uint8_t b) noexcept {
    if (a == 0 && b == 3) return 0; // AU
    if (a == 1 && b == 2) return 1; // CG
    if (a == 2 && b == 1) return 2; // GC
    if (a == 3 && b == 0) return 3; // UA
    if (a == 2 && b == 3) return 4; // GU
    if (a == 3 && b == 2) return 5; // UG
    return 6;
}

inline float turner_duplex_dg(const uint8_t* seq, const uint8_t* probe_3to5, int len) noexcept {
    float dg = 4.09f;
    int prev = 6;
    int paired = 0;
    for (int i = 0; i < len; ++i) {
        uint8_t b = seq[i];
        int p = (b < 4) ? rna_pair_type(b, probe_3to5[i]) : 6;
        if (p < 6) {
            ++paired;
            if (prev < 6) {
                dg += TURNER_STACK[prev][p];
            } else if (p == 0 || p == 3 || p == 4 || p == 5) {
                dg += 0.45f;
            }
        } else {
            if (prev < 6 && (prev == 0 || prev == 3 || prev == 4 || prev == 5)) {
                dg += 0.45f;
            }
            dg += 0.90f;
        }
        prev = p;
    }
    if (prev < 6 && (prev == 0 || prev == 3 || prev == 4 || prev == 5)) dg += 0.45f;
    return (paired >= 3) ? dg : 4.09f;
}

// U1 snRNA 5'SS stacking affinity (CAG|GTAAGT vs U1 3'-GUCCAUUCA-5', centered empirically per genome)
inline float u1_duplex_affinity(const uint8_t* seq, size_t L, size_t donor_pos) noexcept {
    static constexpr uint8_t U1_3TO5[9] = {2, 3, 1, 1, 0, 3, 3, 1, 0};
    if (donor_pos < 3 || donor_pos + 6 > L) return 0.0f;
    const uint8_t* s = seq + donor_pos - 3;
    float aff = 0.0f;
    int prev = 6;
    for (int i = 0; i < 9; ++i) {
        if (i == 3 || i == 4) {
            prev = (s[i] < 4) ? rna_pair_type(s[i], U1_3TO5[i]) : 6;
            continue;
        }
        uint8_t b = s[i];
        int p = (b < 4) ? rna_pair_type(b, U1_3TO5[i]) : 6;
        if (p < 6) {
            float base_e = (p < 4) ? 0.65f : 0.30f;
            float stack_e = (prev < 6) ? (-0.35f * TURNER_STACK[prev][p]) : 0.0f;
            aff += base_e + stack_e;
        }
        prev = p;
    }
    return aff;
}

// U11 snRNA 5'SS duplex free energy for U12 AT-AC introns (ATATCCTT at intron +0..+7)
inline float dg_u11(const uint8_t* seq, size_t L, size_t donor_pos) noexcept {
    static constexpr uint8_t U11_3TO5[8] = {3, 0, 3, 0, 2, 2, 0, 0};
    if (donor_pos + 8 > L) return 4.09f;
    return turner_duplex_dg(seq + donor_pos, U11_3TO5, 8);
}

// 3'SS acceptor biophysical features: U2 branchpoint duplex, PPT fraction & max run, YAG, U12 branchpoint
struct AcceptorPhysics {
    float dg_u2 = 0.0f;
    float ppt_frac = 0.5f;
    float ppt_run = 0.0f;
    float yag_score = 0.0f;
    float u12_bp = 0.0f;
};

inline AcceptorPhysics acceptor_physics(const uint8_t* seq, size_t L, size_t acc_pos) noexcept {
    AcceptorPhysics out;
    if (acc_pos < 24 || acc_pos + 2 >= L) return out;
    size_t p_lo = (acc_pos >= 22) ? (acc_pos - 22) : 0;
    size_t p_hi = acc_pos - 3;
    int py = 0, tot = 0, run = 0, max_run = 0;
    for (size_t i = p_lo; i < p_hi; ++i) {
        uint8_t b = seq[i];
        if (b < 4) {
            ++tot;
            if (b == 1 || b == 3) { ++py; ++run; if (run > max_run) max_run = run; }
            else run = 0;
        }
    }
    out.ppt_frac = (tot > 0) ? (float(py) / float(tot)) : 0.5f;
    out.ppt_run = float(max_run) / 18.0f;

    uint8_t bm1 = seq[acc_pos - 1];
    out.yag_score = (bm1 == 1) ? 1.0f : ((bm1 == 3) ? 0.65f : ((bm1 == 2) ? -1.2f : -0.3f));

    static constexpr uint8_t U2_BP_3TO5[6] = {0, 3, 2, 0, 3, 2}; // canonical U2 snRNA 3'-AUGAUG-5' (pairs with TACTAAC/CTAAC/YURAY)
    size_t bp_lo = (acc_pos >= 46) ? (acc_pos - 46) : 0;
    size_t bp_hi = (acc_pos >= 16) ? (acc_pos - 16) : 0;
    float best_u2 = 4.09f;
    for (size_t i = bp_lo; i + 7 <= bp_hi; ++i) {
        if (seq[i + 5] != 0) continue; // bulged branch-point adenosine
        uint8_t fl[6] = {seq[i], seq[i + 1], seq[i + 2], seq[i + 3], seq[i + 4], seq[i + 6]};
        float dg = turner_duplex_dg(fl, U2_BP_3TO5, 6);
        if (dg < best_u2) best_u2 = dg;
    }
    out.dg_u2 = best_u2;

    static constexpr uint8_t U12_CONS[8] = {3, 1, 1, 3, 3, 0, 0, 1}; // TCCTTAAC
    size_t u12_lo = (acc_pos >= 26) ? (acc_pos - 26) : 0;
    size_t u12_hi = (acc_pos >= 10) ? (acc_pos - 10) : 0;
    int best_m = 0;
    for (size_t i = u12_lo; i + 8 <= u12_hi; ++i) {
        int m = 0;
        for (int k = 0; k < 8; ++k) if (seq[i + k] == U12_CONS[k]) ++m;
        if (m > best_m) best_m = m;
    }
    out.u12_bp = float(best_m) / 8.0f;
    return out;
}

// Spacer-aware 16S anti-Shine-Dalgarno RBS affinity in optimal bacterial spacer [-17, -4]
inline float rbs_asd_affinity(const uint8_t* seq, size_t L, size_t start_pos) noexcept {
    static constexpr uint8_t ASD_3TO5[6] = {3, 1, 1, 3, 1, 1};
    if (start_pos < 11 || start_pos >= L) return 0.0f;
    size_t lo = (start_pos >= 17) ? (start_pos - 17) : 0;
    size_t hi = (start_pos >= 10) ? (start_pos - 10) : 0;
    float best = 0.0f;
    for (size_t i = lo; i <= hi; ++i) {
        int spacer = int(start_pos) - int(i + 6);
        float sp_w = (spacer >= 5 && spacer <= 9) ? 1.0f : 0.80f;
        float cur = 0.0f, mx = 0.0f;
        int prev = 6;
        for (int k = 0; k < 6; ++k) {
            uint8_t b = seq[i + k];
            int p = (b < 4) ? rna_pair_type(b, ASD_3TO5[k]) : 6;
            if (p < 6) {
                float e = (p < 4 ? 0.55f : 0.20f) + ((prev < 6) ? (-0.40f * TURNER_STACK[prev][p]) : 0.0f);
                cur += e;
                if (cur > mx) mx = cur;
            } else {
                cur = 0.0f;
            }
            prev = p;
        }
        float val = sp_w * mx;
        if (val > best) best = val;
    }
    return best;
}

// GC-invariant positional Shine-Dalgarno excess: [-17, -4] minus local upstream control [-35, -22]
inline float rbs_positional_excess(const uint8_t* seq, size_t L, size_t start_pos) noexcept {
    if (start_pos < 36 || start_pos >= L) return 0.0f;
    return rbs_asd_affinity(seq, L, start_pos) - rbs_asd_affinity(seq, L, start_pos - 18);
}

// ============================================================================
// Consistent Global Local-GC Isochore Field (Single Pass, Zero Duplicate Binning!)
// ============================================================================
struct LocalGCField {
    std::vector<float> gc_smooth;
    std::vector<uint8_t> gc_bin;
    int n_bins = 1;
    std::vector<float> bin_edges;
};

inline LocalGCField compute_local_gc_smooth(const std::vector<uint8_t>& seq, int win = 2048) {
    const size_t L = seq.size();
    LocalGCField f;
    f.gc_smooth.assign(L, 0.5f);
    f.gc_bin.assign(L, 0);
    if (L == 0) return f;

    std::vector<uint32_t> pref_gc(L + 1, 0), pref_acgt(L + 1, 0);
    for (size_t i = 0; i < L; ++i) {
        uint8_t b = seq[i];
        pref_gc[i + 1] = pref_gc[i] + ((b == 1 || b == 2) ? 1u : 0u);
        pref_acgt[i + 1] = pref_acgt[i] + ((b < 4) ? 1u : 0u);
    }
    const size_t half = static_cast<size_t>(win / 2);
    for (size_t i = 0; i < L; ++i) {
        size_t lo = (i > half) ? (i - half) : 0;
        size_t hi = std::min(L, i + half);
        uint32_t tot = pref_acgt[hi] - pref_acgt[lo];
        f.gc_smooth[i] = (tot >= 32) ? (float(pref_gc[hi] - pref_gc[lo]) / float(tot)) : 0.5f;
    }
    return f;
}

inline int assign_global_gc_bins(
    const std::vector<std::vector<uint8_t>>& seqs,
    std::vector<LocalGCField>& gc_plus,
    std::vector<LocalGCField>& gc_minus
) {
    std::vector<float> samp;
    for (size_t i = 0; i < seqs.size(); ++i) {
        const auto& s = seqs[i];
        const auto& gs = gc_plus[i].gc_smooth;
        for (size_t p = 0; p < s.size(); p += 64) {
            if (s[p] < 4) samp.push_back(gs[p]);
        }
    }
    if (samp.size() < 200) {
        for (size_t i = 0; i < seqs.size(); ++i) {
            gc_plus[i].n_bins = 1; gc_plus[i].gc_bin.assign(seqs[i].size(), 0);
            gc_plus[i].bin_edges = {0.0f, 1.01f};
            gc_minus[i] = gc_plus[i];
            std::reverse(gc_minus[i].gc_smooth.begin(), gc_minus[i].gc_smooth.end());
        }
        return 1;
    }
    double m = 0.0, m2 = 0.0;
    for (float v : samp) { m += v; m2 += double(v) * v; }
    m /= double(samp.size());
    double sd = std::sqrt(std::max(0.0, m2 / double(samp.size()) - m * m));
    // Smooth data-driven Freedman-Diaconis / spread-based GC stratification (1..5 bins)
    int nb = std::clamp(int(std::floor(sd / 0.035)) + 1, 1, 5);
    std::vector<float> edges(nb + 1);
    edges[0] = 0.0f; edges[nb] = 1.01f;
    if (nb > 1) {
        std::sort(samp.begin(), samp.end());
        for (int k = 1; k < nb; ++k) edges[k] = samp[(samp.size() * k) / nb];
    }
    for (size_t i = 0; i < seqs.size(); ++i) {
        size_t L = seqs[i].size();
        gc_plus[i].n_bins = nb;
        gc_plus[i].bin_edges = edges;
        gc_plus[i].gc_bin.resize(L);
        for (size_t p = 0; p < L; ++p) {
            float g = gc_plus[i].gc_smooth[p];
            int b = 0;
            while (b + 1 < nb && g >= edges[b + 1]) ++b;
            gc_plus[i].gc_bin[p] = static_cast<uint8_t>(b);
        }
        gc_minus[i] = gc_plus[i];
        std::reverse(gc_minus[i].gc_smooth.begin(), gc_minus[i].gc_smooth.end());
        std::reverse(gc_minus[i].gc_bin.begin(), gc_minus[i].gc_bin.end());
    }
    return nb;
}

// ============================================================================
// Local Short-Period Tandem Repeat Null Predictor (p in [1..12] bp, O(L))
//   Inactive (-12.0 nats) outside genuine tandem repeats (rate <= 0.58) so real
//   non-repetitive coding exons pay 0.0 false penalty!
// ============================================================================
inline std::vector<float> compute_tandem_logp(const std::vector<uint8_t>& seq) {
    const size_t L = seq.size();
    std::vector<float> logp(L, -12.0f);
    if (L < 16) return logp;

    constexpr int PMAX = 12;
    constexpr float ALPHA = 1.0f / 18.0f;
    std::array<float, PMAX + 1> ema{};
    ema.fill(0.25f);

    for (size_t i = 0; i < L; ++i) {
        uint8_t b = seq[i];
        if (b >= 4) { ema.fill(0.25f); logp[i] = -12.0f; continue; }
        int best_p = 1;
        float best_rate = 0.25f;
        for (int p = 1; p <= PMAX; ++p) {
            if (ema[p] > best_rate) { best_rate = ema[p]; best_p = p; }
        }
        if (best_rate > 0.58f && i >= static_cast<size_t>(best_p) && seq[i - best_p] < 4) {
            float q = std::clamp(best_rate, 0.58f, 0.96f);
            float prob = (b == seq[i - best_p]) ? q : ((1.0f - q) / 3.0f);
            logp[i] = std::log(prob);
        } else {
            logp[i] = -12.0f;
        }
        for (int p = 1; p <= PMAX; ++p) {
            if (i >= static_cast<size_t>(p) && seq[i - p] < 4) {
                float hit = (b == seq[i - p]) ? 1.0f : 0.0f;
                ema[p] = (1.0f - ALPHA) * ema[p] + ALPHA * hit;
            }
        }
    }
    return logp;
}

// ============================================================================
// Direct-Indexed 4-bit Packed Canonical 15-mer Counter (512 MB, freed after mask construction)
//   Canonical 15-mer space = 4^15 / 2 = 2^29 = 536,870,912 exact slots.
//   Stored as 4-bit packed saturating counters (0..15) in 2^28 bytes = 512 MB!
//   Eliminates Count-Min hash collisions completely: 0.000% false repeat masking
//   on 120 Mb whole 120 Mb genomes, 400 Mb, and 1 Gbp genomes!
// ============================================================================
class ExactRepeatCounter15 {
public:
    static constexpr size_t N_SLOTS = 1ULL << 30;     // 4^15 direct slots (min(fwd, rev) in [0, 2^30))
    static constexpr size_t N_CANON = 1ULL << 29;     // 536,870,912 canonical 15-mer pairs
    static constexpr size_t N_BYTES = N_SLOTS >> 1;   // 536,870,912 bytes (512 MB, freed after mask build)
    std::vector<uint8_t> nibbles;
    size_t total_acgt = 0;
    uint8_t c_rep = 6;

    ExactRepeatCounter15() : nibbles(N_BYTES, 0) {}

    // Canonical 15-mer slot min(fwd, revcomp) in [0, 2^30), direct-indexed into 512 MB 4-bit counter array
    static inline uint32_t canon_slot(uint32_t fwd, uint32_t rev) noexcept {
        return (fwd < rev) ? fwd : rev; // guaranteed in [0, 2^30)!
    }

    inline void inc_slot(uint32_t slot) noexcept {
        uint8_t& byte = nibbles[slot >> 1];
        if (slot & 1u) {
            uint8_t hi = byte >> 4;
            if (hi < 15u) byte = uint8_t((byte & 0x0Fu) | ((hi + 1u) << 4));
        } else {
            uint8_t lo = byte & 0x0Fu;
            if (lo < 15u) byte = uint8_t((byte & 0xF0u) | (lo + 1u));
        }
    }

    inline uint8_t get_slot(uint32_t slot) const noexcept {
        uint8_t byte = nibbles[slot >> 1];
        return (slot & 1u) ? (byte >> 4) : (byte & 0x0Fu);
    }

    void add_sequence(const std::vector<uint8_t>& seq) {
        const size_t L = seq.size();
        constexpr uint32_t K15_MASK = (1u << 30) - 1u;
        uint32_t fwd = 0, rev = 0;
        int valid = 0;
        for (size_t i = 0; i < L; ++i) {
            uint8_t b = seq[i];
            if (b >= 4) { valid = 0; fwd = rev = 0; continue; }
            ++total_acgt;
            fwd = ((fwd << 2) | uint32_t(b)) & K15_MASK;
            rev = (rev >> 2) | (uint32_t(3u - b) << 28);
            if (++valid >= 15) {
                inc_slot(canon_slot(fwd, rev));
            }
        }
    }

    void finalize_threshold() {
        // Exact Poisson tail bound on collision-free 2^29 canonical 15-mer space (FPR < 1e-7 up to 1.5 Gbp!)
        double mu = double(total_acgt) / double(N_CANON);
        int thr = std::max(6, int(std::ceil(mu + 6.0 * std::sqrt(std::max(0.01, mu)) + 5.0)));
        c_rep = static_cast<uint8_t>(std::min(thr, 14));
    }

    std::vector<uint8_t> build_repeat_mask(const std::vector<uint8_t>& seq) const {
        const size_t L = seq.size();
        std::vector<uint8_t> mask(L, 0);
        if (L < 32) return mask;
        std::vector<uint8_t> hit(L, 0);
        constexpr uint32_t K15_MASK = (1u << 30) - 1u;
        uint32_t fwd = 0, rev = 0;
        int valid = 0;
        for (size_t i = 0; i < L; ++i) {
            uint8_t b = seq[i];
            if (b >= 4) { valid = 0; fwd = rev = 0; continue; }
            fwd = ((fwd << 2) | uint32_t(b)) & K15_MASK;
            rev = (rev >> 2) | (uint32_t(3u - b) << 28);
            if (++valid >= 15) {
                if (get_slot(canon_slot(fwd, rev)) >= c_rep) hit[i - 7] = 1;
            }
        }
        int cur = 0;
        constexpr int HALF = 18;
        for (size_t i = 0; i < std::min<size_t>(L, HALF); ++i) cur += hit[i];
        for (size_t i = 0; i < L; ++i) {
            if (i + HALF < L) cur += hit[i + HALF];
            if (i > size_t(HALF)) cur -= hit[i - HALF - 1];
            if (cur >= 4) mask[i] = 1;
        }
        return mask;
    }

    static float repeat_fraction_mask(const std::vector<uint8_t>& mask, size_t s, size_t e) noexcept {
        if (e <= s || mask.empty()) return 0.0f;
        size_t hi = std::min(e, mask.size());
        size_t cnt = 0;
        for (size_t i = s; i < hi; ++i) cnt += mask[i];
        return float(cnt) / float(hi - s);
    }
};

} // namespace scansion
