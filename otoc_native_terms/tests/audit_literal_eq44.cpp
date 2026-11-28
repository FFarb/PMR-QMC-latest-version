#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <complex>
#include <iomanip>
#include <iostream>
#include <vector>

static void print_nodes(const char* name, const std::vector<double>& x) {
    std::cout << name << " [";
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (i) std::cout << ", ";
        std::cout << std::setprecision(17) << x[i];
    }
    std::cout << "]\n";
}

static std::complex<double> literal_segment(const PMRTermTrace& tr, int first,
                                            int last, std::complex<double> tau,
                                            const char* label) {
    std::vector<double> nodes;
    for (int i = first; i <= last; ++i) nodes.push_back(tr.energies[std::size_t(i)]);
    print_nodes(label, nodes);
    const auto value = pmr_term_exp_divdiff(nodes.data(), int(nodes.size()), tau);
    std::cout << "  DDE=" << value << "\n";
    return value;
}

static std::complex<double> literal_eq44(const PMRTermTrace& tr, int a, int b,
                                         double beta, double t) {
    const int q = int(tr.word.size());
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), q + 1, {-beta, 0.0});
    std::cout << "G_C=" << G << " (nodes E0..Eq, Eq=E0)\n";
    std::complex<double> total(0.0, 0.0);
    for (int k1 = 1; k1 <= q - 3; ++k1) {
        if (tr.word[k1] != a) continue;
        for (int k2 = k1 + 1; k2 <= q - 2; ++k2) {
            if (tr.word[k2] != b) continue;
            for (int k3 = k2 + 1; k3 <= q - 1; ++k3) {
                if (tr.word[k3] != a) continue;
                std::cout << "cut (k1,k2,k3)=(" << k1 << "," << k2 << "," << k3 << ")\n";
                const auto x1 = literal_segment(tr, 1, k1, {0.0, -t}, "  seg1");
                const auto x2 = literal_segment(tr, k1 + 1, k2, {0.0, t}, "  seg2");
                const auto x3 = literal_segment(tr, k2 + 1, k3, {0.0, -t}, "  seg3");
                const auto x4 = literal_segment(tr, k3 + 1, q, {-beta, t}, "  seg4");
                const auto contribution = x1 * x2 * x3 * x4 / G;
                std::cout << "  cut contribution=" << contribution << "\n";
                total += contribution;
            }
        }
    }
    std::cout << "literal final estimator=" << total << "\n";
    return total;
}

int main() {
    // Rooted closed configuration: j1=b=1, then a=0,b=1,a=0.
    const int word[] = {1, 0, 1, 0};
    const auto tr = build_pmr_term_trace(0, word, 4);
    std::cout << std::setprecision(17)
              << "z0=" << tr.root << " word=1,0,1,0 q=" << tr.word.size()
              << " closed=" << tr.closed << "\n";
    const auto literal = literal_eq44(tr, 0, 1, 1.0, 0.30);
    const auto production = pmr_term_eq44_linear_rooted(tr, 0, 1, 1.0, 0.30);
    std::cout << "production estimator=" << production << "\n"
              << "absolute difference=" << std::abs(literal - production) << "\n";
    return std::abs(literal - production) <= 1e-12 ? 0 : 1;
}
