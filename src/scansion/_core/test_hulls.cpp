#include "intron_dp.hpp"
#include <iostream>
#include <random>
#include <cmath>
using namespace scansion;

int main() {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> uval(-20.0, 20.0);
    std::uniform_int_distribution<int> ugap(1, 400);

    // Generate 1200 random donors & acceptors up to ~240 kb!
    std::vector<std::pair<uint32_t, double>> donors;
    uint32_t pos = 100;
    for (int i = 0; i < 600; ++i) {
        pos += ugap(rng);
        donors.push_back({pos, uval(rng)});
    }
    std::vector<uint32_t> accs;
    pos = 150;
    for (int i = 0; i < 600; ++i) {
        pos += ugap(rng);
        accs.push_back(pos);
    }

    // 1. Test ExactErlangConcaveDeque (r=2, lam=0.004)
    ExactErlangConcaveDeque dq;
    double lam = 0.004;
    dq.reset(2, lam);
    size_t dp = 0;
    double max_err_e2 = 0.0;
    for (uint32_t a : accs) {
        while (dp < donors.size() && donors[dp].first + 25 <= a) {
            dq.push(donors[dp].first + 25, donors[dp].second, int(dp));
            ++dp;
        }
        auto [qsc, qid] = dq.query(a, 0.0);
        double brute = NEG_INF;
        for (size_t j = 0; j < dp; ++j) {
            double dist = std::max(0.5, double(a) - double(donors[j].first + 25));
            double v = donors[j].second + std::log(dist) - lam * dist;
            if (v > brute) brute = v;
        }
        if (brute > NEG_INF * 0.5) max_err_e2 = std::max(max_err_e2, std::abs(qsc - brute));
    }

    // 2. Test ExactPolymerConvexStack (alpha=1.5, gamma=2e-5, l0=25.0)
    ExactPolymerConvexStack st;
    double alpha = 1.5, gamma = 2e-5, l0 = 25.0;
    st.reset(alpha, gamma, l0);
    dp = 0;
    double max_err_poly = 0.0;
    for (uint32_t a : accs) {
        while (dp < donors.size() && donors[dp].first + 25 <= a) {
            st.push(donors[dp].first + 25, donors[dp].second, int(dp));
            ++dp;
        }
        auto [qsc, qid] = st.query(a, 0.0);
        double brute = NEG_INF;
        for (size_t j = 0; j < dp; ++j) {
            double dist = double(a) - double(donors[j].first + 25);
            double v = donors[j].second - alpha * std::log(dist + l0) - gamma * dist;
            if (v > brute) brute = v;
        }
        if (brute > NEG_INF * 0.5) max_err_poly = std::max(max_err_poly, std::abs(qsc - brute));
    }

    std::cout << "ExactErlangConcaveDeque max_err = " << max_err_e2 << "\n";
    // 3. Test ExactErlangConcaveDeque (r=1 geometric running max!)
    ExactErlangConcaveDeque dq1;
    double lam1 = 0.0005;
    dq1.reset(1, lam1);
    dp = 0;
    double max_err_e1 = 0.0;
    for (uint32_t a : accs) {
        while (dp < donors.size() && donors[dp].first + 25 <= a) {
            dq1.push(donors[dp].first + 25, donors[dp].second, int(dp));
            ++dp;
        }
        auto [qsc, qid] = dq1.query(a, 0.0);
        double brute = NEG_INF;
        for (size_t j = 0; j < dp; ++j) {
            double dist = double(a) - double(donors[j].first + 25);
            double v = donors[j].second - lam1 * dist;
            if (v > brute) brute = v;
        }
        if (brute > NEG_INF * 0.5) max_err_e1 = std::max(max_err_e1, std::abs(qsc - brute));
    }
    std::cout << "ExactGeometricDeque(r=1) max_err = " << max_err_e1 << "\n";
    std::cout << "ExactPolymerConvexStack max_err = " << max_err_poly << "\n";
    return (max_err_e2 < 1e-10 && max_err_e1 < 1e-10 && max_err_poly < 1e-10) ? 0 : 1;
}
