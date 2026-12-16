#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

namespace scansion {

// 2-bit DNA encoding: A=0, C=1, G=2, T=3, N/other=4
inline uint8_t encode_base(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': case 'U': case 'u': return 3;
        default: return 4;
    }
}

inline uint8_t comp_base(uint8_t b) noexcept {
    return (b < 4) ? static_cast<uint8_t>(3 - b) : 4;
}

inline std::vector<uint8_t> encode_seq(const std::string& s) {
    std::vector<uint8_t> out(s.size());
    for (size_t i = 0; i < s.size(); ++i) out[i] = encode_base(s[i]);
    return out;
}

inline std::vector<uint8_t> revcomp_seq(const std::vector<uint8_t>& seq) {
    const size_t n = seq.size();
    std::vector<uint8_t> rc(n);
    for (size_t i = 0; i < n; ++i) rc[i] = comp_base(seq[n - 1 - i]);
    return rc;
}

// Standard genetic code: codon index = (b0<<4)|(b1<<2)|b2 -> AA in 0..19, STOP=20
// Order of AAs: A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y (20=*)
inline constexpr std::array<uint8_t, 64> CODON_TO_AA = {
    // AAA=K, AAC=N, AAG=K, AAT=N, ACA=T, ACC=T, ACG=T, ACT=T
    8, 11, 8, 11, 16, 16, 16, 16,
    // AGA=R, AGC=S, AGG=R, AGT=S, ATA=I, ATC=I, ATG=M, ATT=I
    14, 15, 14, 15, 7, 7, 10, 7,
    // CAA=Q, CAC=H, CAG=Q, CAT=H, CCA=P, CCC=P, CCG=P, CCT=P
    13, 6, 13, 6, 12, 12, 12, 12,
    // CGA=R, CGC=R, CGG=R, CGT=R, CTA=L, CTC=L, CTG=L, CTT=L
    14, 14, 14, 14, 9, 9, 9, 9,
    // GAA=E, GAC=D, GAG=E, GAT=D, GCA=A, GCC=A, GCG=A, GCT=A
    3, 2, 3, 2, 0, 0, 0, 0,
    // GGA=G, GGC=G, GGG=G, GGT=G, GTA=V, GTC=V, GTG=V, GTT=V
    5, 5, 5, 5, 17, 17, 17, 17,
    // TAA=*, TAC=Y, TAG=*, TAT=Y, TCA=S, TCC=S, TCG=S, TCT=S
    20, 19, 20, 19, 15, 15, 15, 15,
    // TGA=*, TGC=C, TGG=W, TGT=C, TTA=L, TTC=F, TTG=L, TTT=F
    20, 1, 18, 1, 9, 4, 9, 4
};

inline bool is_stop_codon(uint8_t b0, uint8_t b1, uint8_t b2) noexcept {
    if (b0 != 3) return false; // must start with T
    // TAA (3,0,0), TAG (3,0,2), TGA (3,2,0)
    return (b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0);
}

inline bool is_stop_idx(int c) noexcept {
    return c == 48 || c == 50 || c == 56; // TAA=48, TAG=50, TGA=56
}

inline int codon_idx(const uint8_t* seq, size_t pos) noexcept {
    uint8_t b0 = seq[pos], b1 = seq[pos + 1], b2 = seq[pos + 2];
    if ((b0 | b1 | b2) >= 4) return -1;
    return (int(b0) << 4) | (int(b1) << 2) | int(b2);
}

// 6 Exact Split-Codon Phase-Border States Sigma_6:
//   0: phase 0 (complete codon ends at donor-1)
//   1: phase 1, last base before donor is T  (forbids acceptor starting with AA, AG, GA)
//   2: phase 1, last base before donor != T
//   3: phase 2, last 2 bases before donor are TA (forbids acceptor starting with A, G)
//   4: phase 2, last 2 bases before donor are TG (forbids acceptor starting with A)
//   5: phase 2, last 2 bases before donor are other
inline constexpr int SIGMA_PHASE[6] = {0, 1, 1, 2, 2, 2};

inline int donor_sigma(const uint8_t* seq, size_t donor_pos, int phase) noexcept {
    if (phase == 0) return 0;
    if (phase == 1) {
        if (donor_pos < 1) return 2;
        return (seq[donor_pos - 1] == 3) ? 1 : 2;
    }
    // phase == 2
    if (donor_pos < 2) return 5;
    uint8_t b0 = seq[donor_pos - 2], b1 = seq[donor_pos - 1];
    if (b0 == 3 && b1 == 0) return 3; // TA
    if (b0 == 3 && b1 == 2) return 4; // TG
    return 5;
}

// Check if intron state `sigma` can join cleanly to exon starting at `acc_exon_start` (first base AFTER AG/AC)
inline bool sigma_allows_acceptor(int sigma, const uint8_t* seq, size_t acc_exon_start, size_t L) noexcept {
    if (sigma == 0 || sigma == 2 || sigma == 5) return true;
    if (sigma == 1) { // T | b1 b2
        if (acc_exon_start + 1 >= L) return true;
        uint8_t b1 = seq[acc_exon_start], b2 = seq[acc_exon_start + 1];
        if ((b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0)) return false;
        return true;
    }
    if (sigma == 3) { // TA | b2
        if (acc_exon_start >= L) return true;
        uint8_t b2 = seq[acc_exon_start];
        return !(b2 == 0 || b2 == 2);
    }
    // sigma == 4: TG | b2
    if (acc_exon_start >= L) return true;
    return seq[acc_exon_start] != 0;
}

// Compute the reading frame `f = (exon_start - phase_offset) mod 3` of the exon starting at `acc_exon_start`
// after an intron in phase `p` (where `p` bases were before donor, so `(3 - p) % 3` bases complete the split codon).
inline int exon_frame_after_intron(size_t acc_exon_start, int intron_phase) noexcept {
    int rem = (3 - intron_phase) % 3; // bases at start of exon completing the split codon
    return static_cast<int>((acc_exon_start + rem) % 3);
}

// Phase leaving an exon in reading frame `f` at donor position `donor_pos` (first base of intron, i.e., exclusive end of exon)
inline int intron_phase_at_donor(size_t donor_pos, int exon_frame) noexcept {
    return static_cast<int>((donor_pos + 3 - exon_frame) % 3);
}

// Exact Altschul-Erickson (1985) local-window Eulerian dinucleotide-preserving shuffle
inline std::vector<uint8_t> euler_dinuc_shuffle(const std::vector<uint8_t>& seq, uint64_t seed = 20261215ULL, size_t win = 2000) {
    const size_t n = seq.size();
    std::vector<uint8_t> out = seq;
    std::mt19937_64 rng(seed);

    auto shuffle_seg = [&](size_t s, size_t e) {
        const size_t m = e - s;
        if (m <= 3) return;
        std::array<std::vector<uint8_t>, 4> edges;
        for (int b = 0; b < 4; ++b) edges[b].reserve(m / 3 + 4);
        for (size_t i = s; i + 1 < e; ++i) edges[seq[i]].push_back(seq[i + 1]);
        uint8_t last = seq[e - 1];
        bool present[4] = {false, false, false, false};
        for (int b = 0; b < 4; ++b) present[b] = (!edges[b].empty() || b == last);

        int last_edge[4] = {-1, -1, -1, -1};
        bool found = false;
        for (int attempt = 0; attempt < 64; ++attempt) {
            bool ok = true;
            for (int b = 0; b < 4; ++b) {
                last_edge[b] = -1;
                if (!present[b] || b == last) continue;
                if (edges[b].empty()) { ok = false; break; }
                std::uniform_int_distribution<size_t> dist(0, edges[b].size() - 1);
                last_edge[b] = edges[b][dist(rng)];
            }
            if (!ok) continue;
            // Verify arborescence rooted at `last`
            bool acyclic = true;
            for (int b = 0; b < 4; ++b) {
                if (last_edge[b] < 0) continue;
                int cur = b;
                int steps = 0;
                while (cur != last && last_edge[cur] >= 0 && steps < 5) {
                    cur = last_edge[cur];
                    ++steps;
                }
                if (cur != last) { acyclic = false; break; }
            }
            if (acyclic) { found = true; break; }
        }
        if (!found) {
            std::shuffle(out.begin() + s, out.begin() + e, rng);
            return;
        }
        std::array<std::vector<uint8_t>, 4> rem;
        for (int b = 0; b < 4; ++b) {
            rem[b] = edges[b];
            if (last_edge[b] >= 0) {
                auto it = std::find(rem[b].begin(), rem[b].end(), static_cast<uint8_t>(last_edge[b]));
                if (it != rem[b].end()) rem[b].erase(it);
                std::shuffle(rem[b].begin(), rem[b].end(), rng);
                rem[b].push_back(static_cast<uint8_t>(last_edge[b]));
            } else {
                std::shuffle(rem[b].begin(), rem[b].end(), rng);
            }
        }
        size_t idx[4] = {0, 0, 0, 0};
        uint8_t cur = seq[s];
        out[s] = cur;
        size_t pos = s + 1;
        while (idx[cur] < rem[cur].size() && pos < e) {
            uint8_t nxt = rem[cur][idx[cur]++];
            out[pos++] = nxt;
            cur = nxt;
        }
        if (pos != e) {
            // Fallback preserves exact base composition if degenerate
            std::copy(seq.begin() + s, seq.begin() + e, out.begin() + s);
            std::shuffle(out.begin() + s, out.begin() + e, rng);
        }
    };

    for (size_t start = 0; start < n; start += win) {
        size_t end = std::min(n, start + win);
        size_t i = start;
        while (i < end) {
            if (seq[i] >= 4) { ++i; continue; }
            size_t j = i;
            while (j < end && seq[j] < 4) ++j;
            shuffle_seg(i, j);
            i = j;
        }
    }
    return out;
}


// True iff any base of codon [pos, pos+3) lies inside a contiguous run of >= 4 non-ACGT bases (real scaffold gap).
// Isolated 1-3 bp IUPAC ambiguity codes (R/Y/S/W/K/M/N) are treated as missing information (0.0 LLR), not stop codons.
inline bool codon_hits_gap(const uint8_t* seq, size_t L, size_t pos) noexcept {
    if (pos + 3 > L) return true;
    for (size_t k = 0; k < 3; ++k) {
        size_t i = pos + k;
        if (seq[i] < 4) continue;
        size_t lo = i, hi = i + 1;
        while (lo > 0 && seq[lo - 1] >= 4 && (i - lo) < 4) --lo;
        while (hi < L && seq[hi] >= 4 && (hi - lo) < 4) ++hi;
        if (hi - lo >= 4) return true;
    }
    return false;
}

} // namespace scansion
