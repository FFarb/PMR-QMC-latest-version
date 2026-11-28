#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

static constexpr int MAXQ = 12;
static const double TIMES[] = {0.0, 0.30, 0.60, 1.50, 2.10};
static const int NT = 5;

struct Stat {
    double z = 0.0;
    std::vector<std::complex<double>> n;
    std::vector<double> max_single;
    std::vector<double> abs_sum;
    unsigned long long closed = 0;
};

static std::ofstream* fout = nullptr;
static std::vector<int> current;
static std::vector<Stat> stats;
static int target_q = 0;

static void consume_word(std::uint64_t root) {
    const int qn = int(current.size());
    int dummy = 0;
    const PMRTermTrace tr = build_pmr_term_trace(root, qn ? current.data() : &dummy, qn);
    if (!tr.closed) return;
    ++stats[std::size_t(qn)].closed;
    double dprod = 1.0;
    std::uint64_t state = root;
    for (int g : current) {
        state ^= P_matrix[g].to_ullong();
        dprod *= pmr_term_d(g, state);
    }
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), qn + 1, {-1.0, 0.0});
    const double W = dprod * G.real();
    stats[std::size_t(qn)].z += W;
    for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b) {
        const int p = a * Nop + b;
        for (int it = 0; it < NT; ++it) {
            const auto value = pmr_term_eq44_linear_rooted(tr, a, b, 1.0, TIMES[it]);
            const auto contribution = W * value;
            stats[std::size_t(qn)].n[p * NT + it] += contribution;
            stats[std::size_t(qn)].max_single[p * NT + it] = std::max(
                stats[std::size_t(qn)].max_single[p * NT + it], std::abs(contribution));
            stats[std::size_t(qn)].abs_sum[p * NT + it] += std::abs(contribution);
        }
    }
}

static void enumerate_words(int depth, std::uint64_t root) {
    if (depth == target_q) { consume_word(root); return; }
    for (int g = 0; g < Nop; ++g) {
        current.push_back(g);
        enumerate_words(depth + 1, root);
        current.pop_back();
    }
}

int main(int argc, char** argv) {
    if (argc != 3) { std::cerr << "usage: exact_pmr_sum qmax output.csv\n"; return 2; }
    const int max_order = std::stoi(argv[1]);
    if (max_order < 0 || max_order > MAXQ || (max_order & 1)) { std::cerr << "qmax must be even and <=12\n"; return 2; }
    const std::string output = argv[2];
    beta = 1.0;
    stats.resize(std::size_t(max_order + 1));
    for (auto& s : stats) {
        s.n.assign(std::size_t(Nop * Nop * NT), {});
        s.max_single.assign(std::size_t(Nop * Nop * NT), 0.0);
        s.abs_sum.assign(std::size_t(Nop * Nop * NT), 0.0);
    }
    for (int q = 0; q <= max_order; q += 2) {
        target_q = q;
        for (std::uint64_t root = 0; root < (1ULL << N); ++root) enumerate_words(0, root);
        std::cerr << "completed q=" << q << " closed=" << stats[std::size_t(q)].closed << "\n";
    }
    std::ofstream out(output);
    out << "N,q,a,b,t,Z_q,N_Re,N_Im,max_single_abs,cancellation_ratio\n" << std::setprecision(17);
    for (int q = 0; q <= max_order; q += 2) {
        const auto& s = stats[std::size_t(q)];
        for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b)
            for (int it = 0; it < NT; ++it) {
                const int p = a * Nop + b;
                const auto n = s.n[p * NT + it];
                const double denom = std::abs(n);
                const double ratio = denom == 0.0 ? 0.0 : s.abs_sum[p * NT + it] / denom;
                out << N << ',' << q << ',' << a << ',' << b << ',' << TIMES[it] << ','
                    << s.z << ',' << n.real() << ',' << n.imag() << ','
                    << s.max_single[p * NT + it] << ',' << ratio << '\n';
            }
    }
    std::cout << "N=" << N << " qmax=" << max_order << " output=" << output << "\n";
}
