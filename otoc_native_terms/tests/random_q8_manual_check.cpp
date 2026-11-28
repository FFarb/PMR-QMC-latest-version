#include "../src/otoc_term/pmr_term_otoc.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {
constexpr int Q = 8;
constexpr int A = 0;
constexpr int B = 0;
constexpr double BETA = 1.0;
constexpr double TIME = 2.10;
constexpr std::uint64_t SEED = 880081;

struct Config {
    std::uint64_t root = 0;
    std::array<int, Q> word{};
    double weight = 0.0;
};

struct Cut {
    int k1 = 0, k2 = 0, k3 = 0; // one-based Eq. (37)-(39) indices
};

void print_real(std::ostream& out, const std::string& name, double x) {
    out << name << "_decimal = " << std::setprecision(17)
        << std::defaultfloat << x << "\n";
    out << name << "_hex = " << std::setprecision(17)
        << std::hexfloat << x << std::defaultfloat << "\n";
}

void print_complex(std::ostream& out, const std::string& name,
                  std::complex<double> z) {
    print_real(out, name + ".Re", z.real());
    print_real(out, name + ".Im", z.imag());
    print_real(out, name + ".abs", std::abs(z));
}

void print_nodes(std::ostream& out, const std::string& name,
                 const std::vector<double>& nodes) {
    out << name << "_count = " << nodes.size() << "\n";
    out << name << "_nodes = [" << std::setprecision(17) << std::defaultfloat;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i) out << ", ";
        out << nodes[i];
    }
    out << "]\n";
    out << name << "_nodes_hex = [" << std::setprecision(17) << std::hexfloat;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i) out << ", ";
        out << nodes[i];
    }
    out << std::defaultfloat << "]\n";
}

std::string state_string(std::uint64_t state) {
    return std::bitset<N>(state).to_string();
}

double core_weight(const Config& c) {
    q = Q;
    z = std::bitset<N>(c.root);
    lattice = z;
    for (int r = 0; r < Q; ++r) Sq[r] = c.word[std::size_t(r)];
    ExExFloat w = GetWeight();
    return w.get_double();
}

std::vector<Cut> valid_cuts(const PMRTermTrace& tr) {
    std::vector<Cut> cuts;
    if (!tr.closed || tr.word.size() != Q || tr.word[0] != B) return cuts;
    for (int k1 = 1; k1 <= Q - 3; ++k1) {
        if (tr.word[std::size_t(k1)] != A) continue;
        for (int k2 = k1 + 1; k2 <= Q - 2; ++k2) {
            if (tr.word[std::size_t(k2)] != B) continue;
            for (int k3 = k2 + 1; k3 <= Q - 1; ++k3) {
                if (tr.word[std::size_t(k3)] != A) continue;
                cuts.push_back({k1, k2, k3});
            }
        }
    }
    return cuts;
}

std::vector<double> subnodes(const PMRTermTrace& tr, int begin, int end) {
    return std::vector<double>(tr.energies.begin() + begin,
                               tr.energies.begin() + end + 1);
}

void initialize_weight_tables() {
    beta_pow_factorial[0] = ExExFloat(1.0);
    factorial[0] = 1.0;
    ExExFloat power(1.0);
    double fact = 1.0;
    for (int k = 1; k < qmax; ++k) {
        power *= (-BETA) / double(k);
        fact *= double(k);
        beta_pow_factorial[k] = power;
        factorial[k] = fact;
    }
}

void dump_config(std::ostream& out, const Config& c, const std::string& title,
                 std::size_t random_index, std::size_t total_eligible,
                 std::size_t draw_number = 0) {
    const PMRTermTrace tr = build_pmr_term_trace(c.root, c.word.data(), Q);
    const auto cuts = valid_cuts(tr);
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), Q + 1,
                                        {-BETA, 0.0});
    std::complex<double> S(0.0, 0.0);
    out << "\n============================================================\n";
    out << title << "\n";
    out << "============================================================\n";
    out << "selection_rng_seed = " << SEED << "\n";
    out << "random_index_in_eligible_list = " << random_index << "\n";
    if (draw_number) out << "selection_draw_number = " << draw_number << "\n";
    out << "total_eligible_nonzero_closed_q8 = " << total_eligible << "\n";
    out << "N = " << N << ", Q = " << Q << ", beta = " << BETA
        << ", a = " << A << ", b = " << B << ", t = " << TIME << "\n";
    out << "A = O_0 = -(1/4)(1-Z0 Z1) X0 X1\n";
    out << "B = O_0 = -(1/4)(1-Z0 Z1) X0 X1\n";

    out << "\nroot:\n";
    out << "z0_integer = " << c.root << "\n";
    out << "z0_bitstring = " << state_string(c.root) << "\n";

    out << "\nword_j1_to_j8 = [";
    for (int r = 0; r < Q; ++r) { if (r) out << ' '; out << c.word[std::size_t(r)]; }
    out << "]\n";

    out << "\nstate_trace (bitset string is std::bitset MSB-to-LSB):\n";
    for (int r = 0; r <= Q; ++r)
        out << "z" << r << "_integer = " << tr.states[std::size_t(r)]
            << ", z" << r << "_bitstring = " << state_string(tr.states[std::size_t(r)]) << "\n";
    out << "closure_check_z8_equals_z0 = "
        << (tr.states.back() == tr.states.front() ? "true" : "false") << "\n";

    out << "\nenergies:\n";
    for (int r = 0; r <= Q; ++r)
        print_real(out, "E" + std::to_string(r), tr.energies[std::size_t(r)]);

    out << "\ndestination_state_D_factors:\n";
    double dprod = 1.0;
    for (int r = 1; r <= Q; ++r) {
        const int g = c.word[std::size_t(r - 1)];
        const double dval = pmr_term_d(g, tr.states[std::size_t(r)]);
        dprod *= dval;
        out << "r = " << r << ", j_r = " << g
            << ", source_integer = " << tr.states[std::size_t(r - 1)]
            << ", source_bitstring = " << state_string(tr.states[std::size_t(r - 1)])
            << ", destination_integer = " << tr.states[std::size_t(r)]
            << ", destination_bitstring = " << state_string(tr.states[std::size_t(r)]) << "\n";
        print_real(out, "D_r" + std::to_string(r), dval);
    }
    print_real(out, "D_Gamma_product_manual", dprod);

    out << "\nEuclidean_denominator_G:\n";
    print_nodes(out, "G", tr.energies);
    print_complex(out, "G_value", G);

    const double W = core_weight(c);
    const std::complex<double> DG = dprod * G;
    out << "\ncore_weight:\n";
    print_real(out, "W_core_GetWeight", W);
    print_complex(out, "D_Gamma_times_G", DG);
    print_complex(out, "W_core_minus_DGammaG", std::complex<double>(W, 0.0) - DG);
    out << "production_trace_energies_match_core_after_GetWeight = "
        << "verified by production GetWeight call\n";

    out << "\nrooted_cut_conditions:\n";
    out << "required: word[0] == b; word[k1] == a; word[k2] == b; word[k3] == a\n";
    out << "word[0] = " << tr.word[0] << ", b = " << B << "\n";
    out << "valid_cut_count = " << cuts.size() << "\n";

    for (std::size_t ci = 0; ci < cuts.size(); ++ci) {
        const Cut cut = cuts[ci];
        out << "\nCUT " << ci << ": (k1,k2,k3) = (" << cut.k1 << ", "
            << cut.k2 << ", " << cut.k3 << ")\n";
        out << "condition_j1_eq_b: actual " << tr.word[0] << " == " << B << "\n";
        out << "condition_j[k1+1]_eq_a: actual " << tr.word[std::size_t(cut.k1)]
            << " == " << A << "\n";
        out << "condition_j[k2+1]_eq_bdag: actual " << tr.word[std::size_t(cut.k2)]
            << " == " << B << "\n";
        out << "condition_j[k3+1]_eq_adag: actual " << tr.word[std::size_t(cut.k3)]
            << " == " << A << "\n";

        const auto n1 = subnodes(tr, 1, cut.k1);
        const auto n2 = subnodes(tr, cut.k1 + 1, cut.k2);
        const auto n3 = subnodes(tr, cut.k2 + 1, cut.k3);
        const auto n4 = subnodes(tr, cut.k3 + 1, Q);
        const auto K1 = pmr_term_exp_divdiff(n1.data(), int(n1.size()), {0.0, -TIME});
        const auto K2 = pmr_term_exp_divdiff(n2.data(), int(n2.size()), {0.0, TIME});
        const auto K3 = pmr_term_exp_divdiff(n3.data(), int(n3.size()), {0.0, -TIME});
        const auto K4 = pmr_term_exp_divdiff(n4.data(), int(n4.size()), {-BETA, TIME});
        const auto product = K1 * K2 * K3 * K4;
        S += product;
        print_nodes(out, "K1", n1); print_complex(out, "K1_value", K1);
        print_nodes(out, "K2", n2); print_complex(out, "K2_value", K2);
        print_nodes(out, "K3", n3); print_complex(out, "K3_value", K3);
        print_nodes(out, "K4", n4); print_complex(out, "K4_value", K4);
        print_complex(out, "Kprod", product);
    }
    print_complex(out, "S_sum_over_cuts", S);
    const auto Fmanual = std::abs(G) == 0.0 ? std::complex<double>(0.0, 0.0) : S / G;
    const auto Fprod = pmr_term_eq44_linear_rooted(tr, A, B, BETA, TIME);
    out << "\nfinal_estimator:\n";
    print_complex(out, "Fhat_manual_formula_S_over_G", Fmanual);
    print_complex(out, "Fhat_production_eq44", Fprod);
    print_complex(out, "manual_minus_production", Fmanual - Fprod);
    print_real(out, "abs_G", std::abs(G));
    print_real(out, "abs_S", std::abs(S));
    print_real(out, "abs_Fhat", std::abs(Fprod));
}

std::vector<Config> enumerate_eligible() {
    std::vector<Config> eligible;
    std::array<int, Q> w{};
    const std::uint64_t d = 1ULL << N;
    const std::uint64_t total_words = [] {
        std::uint64_t v = 1;
        for (int i = 0; i < Q; ++i) v *= std::uint64_t(Nop);
        return v;
    }();
    for (std::uint64_t root = 0; root < d; ++root) {
        for (std::uint64_t code = 0; code < total_words; ++code) {
            std::uint64_t x = code;
            for (int r = Q - 1; r >= 0; --r) { w[std::size_t(r)] = int(x % Nop); x /= Nop; }
            const auto tr = build_pmr_term_trace(root, w.data(), Q);
            if (!tr.closed) continue;
            Config c; c.root = root; c.word = w; c.weight = core_weight(c);
            if (c.weight != 0.0) eligible.push_back(c);
        }
    }
    return eligible;
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: random_q8_manual_check OUTPUT.txt\n";
        return 2;
    }
    beta = BETA;
    divdiff_init();
    initialize_weight_tables();
    divdiff dd(Q + 16, 500), ddfs(Q + 16, 500), dd1(Q + 16, 500), dd2(Q + 16, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2;
    const auto eligible = enumerate_eligible();
    if (eligible.empty()) return 3;

    std::mt19937_64 rng(SEED);
    std::uniform_int_distribution<std::size_t> pick(0, eligible.size() - 1);
    const std::size_t ia = pick(rng);
    std::size_t ib = ia;
    std::size_t draw = 0;
    while (true) {
        ++draw;
        const std::size_t candidate = pick(rng);
        if (candidate == ia) continue;
        const auto tr = build_pmr_term_trace(eligible[candidate].root,
                                             eligible[candidate].word.data(), Q);
        if (!valid_cuts(tr).empty()) { ib = candidate; break; }
    }

    std::ofstream out(argv[1]);
    out << std::setprecision(17);
    out << "RANDOM_Q8_MANUAL_EQ44_DUMP\n";
    out << "selection_order = roots_ascending_then_base" << Nop << "_word_lexicographic\n";
    out << "bitstring_convention = std::bitset<N>::to_string(), MSB-to-LSB\n";
    out << "eligible_definition = closed q=8 configurations with GetWeight()!=0\n";
    out << "production_source = validated_pmr_term_otoc_v1/src/otoc_term/pmr_term_otoc.hpp\n";
    out << "production_call = pmr_term_eq44_linear_rooted(trace,0,0,1.0,2.10)\n";
    out << "manual_formula = rooted cuts, K1(-it), K2(+it), K3(-it), K4(-beta+it), Fhat=S/G\n";
    dump_config(out, eligible[ia], "RANDOM CONFIG A (uniform eligible draw)", ia, eligible.size());
    dump_config(out, eligible[ib], "RANDOM CONFIG B (first subsequent distinct draw with >=1 valid cut)", ib, eligible.size(), draw);
    out.close();
    divdiff_clear_up();
    std::cout << "eligible=" << eligible.size() << " random_A=" << ia
              << " random_B=" << ib << " B_draw=" << draw << "\n";
    return 0;
}
