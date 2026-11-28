#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

static constexpr int Q = 8;
static std::vector<int> word;
static std::ofstream out;

static std::string join_ints(const std::vector<int>& x) {
    std::ostringstream s;
    for (std::size_t i = 0; i < x.size(); ++i) { if (i) s << ';'; s << x[i]; }
    return s.str();
}
static std::string join_u64(const std::vector<std::uint64_t>& x) {
    std::ostringstream s;
    for (std::size_t i = 0; i < x.size(); ++i) { if (i) s << ';'; s << x[i]; }
    return s.str();
}
static std::string join_double(const std::vector<double>& x) {
    std::ostringstream s; s << std::setprecision(17);
    for (std::size_t i = 0; i < x.size(); ++i) { if (i) s << ';'; s << x[i]; }
    return s.str();
}

static void consume(std::uint64_t root) {
    const PMRTermTrace tr = build_pmr_term_trace(root, word.data(), Q);
    if (!tr.closed) return;
    std::uint64_t state = root;
    double dprod = 1.0;
    std::vector<double> ds;
    ds.reserve(Q);
    for (int g : word) {
        state ^= P_matrix[g].to_ullong();
        const double d = pmr_term_d(g, state);
        ds.push_back(d); dprod *= d;
    }
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), Q + 1, {-1.0, 0.0});
    const auto f = pmr_term_eq44_linear_rooted(tr, 0, 0, 1.0, 2.10);
    const auto S = G * f;
    const double W = dprod * beta_pow_factorial[Q].get_double() * G.real();
    out << root << ',' << Q << ',' << join_ints(word) << ','
        << join_u64(tr.states) << ',' << join_double(tr.energies) << ','
        << join_double(ds) << ',' << std::setprecision(17)
        << G.real() << ',' << G.imag() << ','
        << S.real() << ',' << S.imag() << ','
        << f.real() << ',' << f.imag() << ','
        << std::abs(G) << ',' << std::abs(S) << ',' << std::abs(f) << ','
        << W << ',' << (W * f).real() << ',' << (W * f).imag() << '\n';
}
static void rec(int depth, std::uint64_t root) {
    if (depth == Q) { consume(root); return; }
    for (int g = 0; g < Nop; ++g) { word.push_back(g); rec(depth + 1, root); word.pop_back(); }
}
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    beta = 1.0; divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2;
    out.open(argv[1]);
    out << "root,q,word,states,energies,destination_D, G_Re,G_Im,S_Re,S_Im,Fhat_Re,Fhat_Im,abs_G,abs_S,abs_Fhat,W,W_Fhat_Re,W_Fhat_Im\n";
    for (std::uint64_t r = 0; r < (1ULL << N); ++r) rec(0, r);
    out.close(); divdiff_clear_up();
}
