#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

static std::complex<double> oracle_dd(const std::vector<double>& nodes,
                                      std::complex<double> tau) {
    const int order = int(nodes.size()) - 1;
    if (order < 0) return {0.0, 0.0};
    if (std::abs(tau) == 0.0)
        return order == 0 ? std::complex<double>(1.0, 0.0)
                          : std::complex<double>(0.0, 0.0);
    long double center = 0.0L;
    for (double x : nodes) center += x;
    center /= static_cast<long double>(nodes.size());
    std::vector<long double> h(180, 0.0L);
    h[0] = 1.0L;
    for (double x : nodes) {
        const long double y = static_cast<long double>(x) - center;
        for (int k = 1; k < int(h.size()); ++k) h[k] += y * h[k - 1];
    }
    std::complex<long double> power(1.0L, 0.0L), sum(0.0L, 0.0L);
    long double factorial = 1.0L;
    for (int k = 0; k < order; ++k) { power *= tau; factorial *= static_cast<long double>(k + 1); }
    for (int k = 0; k < 160; ++k) {
        if (k > 0) { power *= tau; factorial *= static_cast<long double>(order + k); }
        sum += power * h[k] / factorial;
    }
    const auto answer = std::exp(std::complex<long double>(tau.real(), tau.imag()) * center) * sum;
    return {double(answer.real()), double(answer.imag())};
}

static std::complex<double> oracle_segment(const PMRTermTrace& tr, int begin,
                                           int end, std::complex<double> tau) {
    if (begin < 0 || end < begin || end >= int(tr.energies.size())) return {0.0, 0.0};
    std::vector<double> nodes(tr.energies.begin() + begin, tr.energies.begin() + end + 1);
    return oracle_dd(nodes, tau);
}

static std::complex<double> brute_independent(const PMRTermTrace& tr, int a, int b,
                                              double beta, double t) {
    if (!tr.closed || tr.word.size() < 4 || tr.word[0] != b) return {0.0, 0.0};
    const int qn = int(tr.word.size());
    std::vector<double> all(tr.energies.begin(), tr.energies.end());
    const auto G = oracle_dd(all, {-beta, 0.0});
    if (std::abs(G) == 0.0) return {0.0, 0.0};
    const std::complex<double> u(0.0, -t), v(0.0, t), w(0.0, -t), x(-beta, t);
    std::complex<double> total(0.0, 0.0);
    for (int k1 = 1; k1 <= qn - 3; ++k1) if (tr.word[k1] == a)
      for (int k2 = k1 + 1; k2 <= qn - 2; ++k2) if (tr.word[k2] == b)
        for (int k3 = k2 + 1; k3 <= qn - 1; ++k3) if (tr.word[k3] == a)
          total += oracle_segment(tr, 1, k1, u)
                 * oracle_segment(tr, k1 + 1, k2, v)
                 * oracle_segment(tr, k2 + 1, k3, w)
                 * oracle_segment(tr, k3 + 1, qn, x);
    return total / G;
}

static std::complex<double> static_ordered_prefix(const PMRTermTrace& tr, int a, int b,
                                                  double beta) {
    if (!tr.closed || tr.word.size() < 4 || tr.word[0] != b || tr.word[1] != a ||
        tr.word[2] != b || tr.word[3] != a) return {0.0, 0.0};
    const int qn = int(tr.word.size());
    std::vector<double> all(tr.energies.begin(), tr.energies.end());
    std::vector<double> tail(tr.energies.begin() + 4, tr.energies.end());
    const auto G = oracle_dd(all, {-beta, 0.0});
    return std::abs(G) == 0.0 ? std::complex<double>(0.0, 0.0)
                              : oracle_dd(tail, {-beta, 0.0}) / G;
}

struct Saved { PMRTermTrace tr; };

int main() {
    beta = 1.0; rng_seed_override = 9191; mpi_rank = 0; mpi_size = 1;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2; init_rng(); init();
    for (step = 0; step < Tsteps; ++step) update();
    std::map<int, Saved> saved;
    double max_t0 = 0.0, max_nonzero = 0.0;
    int t0a = -1, t0b = -1, nzq = -1, nza = -1, nzb = -1; double nzt = 0.0;
    const std::vector<double> times{0.15, 0.30, 0.60, 1.50, 2.10};
    for (int sample = 0; sample < 30000; ++sample) {
        for (step = 0; step < stepsPerMeasurement; ++step) update();
        currWeight = GetWeight();
        PMRTermTrace tr = build_pmr_term_trace(z.to_ullong(), Sq, q);
        if (q >= 4 && q <= 8 && !saved.count(q)) saved.emplace(q, Saved{tr});
        for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b) {
            const auto prod0 = pmr_term_eq44_linear_rooted(tr, a, b, 1.0, 0.0);
            const auto stat0 = static_ordered_prefix(tr, a, b, 1.0);
            const double e0 = std::abs(prod0 - stat0);
            if (e0 > max_t0) { max_t0=e0; t0a=a; t0b=b; }
            for (double t : times) {
                const auto p = pmr_term_eq44_linear_rooted(tr, a, b, 1.0, t);
                const auto o = brute_independent(tr, a, b, 1.0, t);
                const double e = std::abs(p-o);
                if (e > max_nonzero) { max_nonzero=e; nzq=q; nza=a; nzb=b; nzt=t; }
            }
        }
    }
    // The n=4 graph has the exact relation P0 xor P1 xor P2 = 0, so use
    // closed diagnostic words of odd length as well as the sampled even-q
    // configurations.  These are test fixtures only, not production paths.
    if (N == 4) {
        const std::vector<std::vector<int>> fixtures{
            {0,1,2,0,0},
            {0,1,2,0,0,1,1},
            {0,1,0,1,0,1,0,1}
        };
        for (const auto& w : fixtures) {
            const int qn = int(w.size());
            saved[qn] = Saved{build_pmr_term_trace(0, w.data(), qn)};
        }
    }
    std::cout << std::setprecision(17)
              << "N=" << N << " saved_q=";
    for (const auto& [qn, _] : saved) std::cout << qn << ",";
    std::cout << "\nT0_MAX_DIFF=" << max_t0 << " pair=" << t0a << "," << t0b
              << "\nNONZERO_MAX_DIFF=" << max_nonzero << " q=" << nzq
              << " pair=" << nza << "," << nzb << " t=" << nzt << "\n";
    for (const auto& [qn, s] : saved) {
        std::cout << "q=" << qn << " word=";
        for (int g : s.tr.word) std::cout << g << ' ';
        std::cout << "\n";
        for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b) for (double t : times) {
            const auto p=pmr_term_eq44_linear_rooted(s.tr,a,b,1.0,t);
            const auto o=brute_independent(s.tr,a,b,1.0,t);
            if (std::abs(p-o)>1e-10)
                std::cout << "MISMATCH q="<<qn<<" a="<<a<<" b="<<b<<" t="<<t<<" prod="<<p<<" oracle="<<o<<" diff="<<std::abs(p-o)<<"\n";
        }
    }
    divdiff_clear_up();
}
