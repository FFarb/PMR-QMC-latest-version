#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

static void enumerate_word(int depth, int q, std::vector<int>& word,
                           std::uint64_t root, double& max_diff,
                           std::uint64_t& checked, int& worst_a, int& worst_b,
                           int& worst_q, std::uint64_t& worst_root) {
    if (depth != q) {
        for (int g = 0; g < Nop; ++g) {
            word[std::size_t(depth)] = g;
            enumerate_word(depth + 1, q, word, root, max_diff, checked,
                           worst_a, worst_b, worst_q, worst_root);
        }
        return;
    }
    const auto tr = build_pmr_term_trace(root, word.data(), q);
    if (!tr.closed) return;
    for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b) {
        const auto got = pmr_term_eq44_linear_rooted(tr, a, b, 1.0, 0.0);
        std::complex<double> expected(0.0, 0.0);
        if (word[0] == b && word[1] == a && word[2] == b && word[3] == a) {
            const auto full = pmr_term_exp_divdiff(tr.energies.data(), q + 1, {-1.0, 0.0});
            const auto tail = pmr_term_exp_divdiff(tr.energies.data() + 4, q - 3, {-1.0, 0.0});
            if (std::abs(full) > 0.0) expected = tail / full;
        }
        const double diff = std::abs(got - expected);
        ++checked;
        if (diff > max_diff) { max_diff = diff; worst_a=a; worst_b=b; worst_q=q; worst_root=root; }
    }
}

int main() {
    double max_diff = 0.0; std::uint64_t checked = 0; int wa=-1,wb=-1,wq=-1; std::uint64_t wr=0;
    for (int q : {4, 6, 8}) {
        std::vector<int> word(static_cast<std::size_t>(q), 0);
        for (std::uint64_t root = 0; root < (1ULL << N); ++root)
            enumerate_word(0, q, word, root, max_diff, checked, wa, wb, wq, wr);
    }
    std::cout << std::setprecision(17) << "N=" << N << " checked=" << checked
              << " T0_MAX_DIFF=" << max_diff << " worst=(a=" << wa
              << ",b=" << wb << ",q=" << wq << ",root=" << wr << ")\n";
    return max_diff <= 1e-12 ? 0 : 1;
}
