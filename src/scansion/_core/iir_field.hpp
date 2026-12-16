#pragma once
#include "dna.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace scansion {

// ============================================================================
// Tiled Streaming Dyadic Bidirectional IIR Scattering Field (10 kb Receptive Field)
//   - 8 codon-aligned dyadic scales: tau_s = 3^s in {3, 9, 27, 81, 243, 729, 2187, 6561} bp
//   - 6 strictly frame-blind universal raw-physics channels:
//       0: GC (G or C)
//       1: AT-skew (A - T)
//       2: R-Y purine-pyrimidine (A+G - C-T)
//       3: Pyrimidine (C or T) — PPT & UA-rich intron islands
//       4: CpG dinucleotide indicator
//       5: log1p(RNA coverage) [0 when RNA absent — strictly frame-blind!]
//   - Streamed in 256 kb tiles with +-32 kb warm-up aprons (> 5 * tau_max)
//   - NEVER materialized globally (< 12 MB/thread RAM!), evaluated ONLY at sparse events!
// ============================================================================

inline constexpr int IIR_SCALES = 8;
inline constexpr int IIR_CH = 6;
inline constexpr int IIR_FEAT_DIM = IIR_SCALES * IIR_CH; // 48 step-gradients Delta_h_s[v]
inline constexpr float IIR_TAUS[IIR_SCALES] = {3.f, 9.f, 27.f, 81.f, 243.f, 729.f, 2187.f, 6561.f};

// Extract 48-dim boundary step-gradient features Delta_h_s[v] = h_s^-[v] - h_s^+[v]
// for sorted sparse positions `positions` on sequence `seq` (and optional `rna_cov` of length L).
// Output: flat float array of size positions.size() * IIR_FEAT_DIM.
inline std::vector<float> compute_tiled_iir_at_events(
    const std::vector<uint8_t>& seq,
    const std::vector<uint32_t>& positions,
    const std::vector<float>* rna_cov = nullptr
) {
    const size_t L = seq.size();
    const size_t M = positions.size();
    std::vector<float> feats(M * IIR_FEAT_DIM, 0.0f);
    if (L == 0 || M == 0) return feats;

    float alphas[IIR_SCALES], one_m[IIR_SCALES];
    for (int s = 0; s < IIR_SCALES; ++s) {
        alphas[s] = 1.0f - std::exp(-1.0f / IIR_TAUS[s]);
        one_m[s] = 1.0f - alphas[s];
    }

    constexpr size_t TILE = 262144;  // 256 kb core tile
    constexpr size_t APRON = 32768;  // 32 kb > 5 * 6561 bp (< 0.7% truncation)

    const size_t n_tiles = (L + TILE - 1) / TILE;

    // Map each tile to its slice of `positions` (which are sorted ascending!)
    std::vector<size_t> tile_ev_start(n_tiles + 1, 0);
    {
        size_t p_idx = 0;
        for (size_t t = 0; t < n_tiles; ++t) {
            tile_ev_start[t] = p_idx;
            size_t t_end = std::min(L, (t + 1) * TILE);
            while (p_idx < M && positions[p_idx] < t_end) ++p_idx;
        }
        tile_ev_start[n_tiles] = M;
    }

    const bool has_rna = (rna_cov != nullptr && rna_cov->size() == L);

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t t = 0; t < n_tiles; ++t) {
        const size_t ev0 = tile_ev_start[t];
        const size_t ev1 = tile_ev_start[t + 1];
        if (ev0 == ev1) continue;

        const size_t core_lo = t * TILE;
        const size_t core_hi = std::min(L, core_lo + TILE);
        const size_t win_lo = (core_lo > APRON) ? (core_lo - APRON) : 0;
        const size_t win_hi = std::min(L, core_hi + APRON);
        const size_t W = win_hi - win_lo;

        // Per-thread tile-local raw channels u[W * IIR_CH] (~7.5 MB max!)
        std::vector<float> u(W * IIR_CH, 0.0f);
        for (size_t i = 0; i < W; ++i) {
            const size_t gi = win_lo + i;
            const uint8_t b = seq[gi];
            float* up = &u[i * IIR_CH];
            if (b < 4) {
                up[0] = (b == 1 || b == 2) ? 1.0f : 0.0f;                       // GC
                up[1] = (b == 0) ? 1.0f : (b == 3 ? -1.0f : 0.0f);              // A-T skew
                up[2] = (b == 0 || b == 2) ? 1.0f : -1.0f;                      // R-Y
                up[3] = (b == 1 || b == 3) ? 1.0f : 0.0f;                       // Pyrimidine (C/T)
                up[4] = (gi + 1 < L && b == 1 && seq[gi + 1] == 2) ? 1.0f : 0.0f; // CpG
            }
            up[5] = has_rna ? std::log1p((*rna_cov)[gi]) : 0.0f;                // frame-blind RNA cov
        }

        // Stream each scale forward and backward, accumulating h^- - h^+ ONLY at events in [ev0, ev1)
        std::array<float, IIR_CH> state{};
        for (int s = 0; s < IIR_SCALES; ++s) {
            const float a = alphas[s];
            const float om = one_m[s];
            const int f_off = s * IIR_CH;

            // Forward pass: subtract h_s^+[pos] into feats (since Delta = h^- - h^+)
            for (int c = 0; c < IIR_CH; ++c) state[c] = u[c];
            size_t e_ptr = ev0;
            for (size_t i = 0; i < W; ++i) {
                const float* up = &u[i * IIR_CH];
                for (int c = 0; c < IIR_CH; ++c) state[c] = om * state[c] + a * up[c];
                const size_t gi = win_lo + i;
                while (e_ptr < ev1 && positions[e_ptr] == gi) {
                    float* dst = &feats[e_ptr * IIR_FEAT_DIM + f_off];
                    for (int c = 0; c < IIR_CH; ++c) dst[c] = -state[c];
                    ++e_ptr;
                }
            }

            // Backward pass: add h_s^-[pos] into feats
            const float* ulast = &u[(W - 1) * IIR_CH];
            for (int c = 0; c < IIR_CH; ++c) state[c] = ulast[c];
            size_t r_ptr = ev1;
            for (size_t i = W; i-- > 0;) {
                const float* up = &u[i * IIR_CH];
                for (int c = 0; c < IIR_CH; ++c) state[c] = om * state[c] + a * up[c];
                const size_t gi = win_lo + i;
                while (r_ptr > ev0 && positions[r_ptr - 1] == gi) {
                    --r_ptr;
                    float* dst = &feats[r_ptr * IIR_FEAT_DIM + f_off];
                    for (int c = 0; c < IIR_CH; ++c) dst[c] += state[c];
                }
            }
        }
    }
    return feats;
}

} // namespace scansion
