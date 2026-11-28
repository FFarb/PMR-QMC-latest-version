#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

static const double TIMES[] = {0.0, 0.30, 1.50, 2.10};
static const int NT = 4;
static bool first_mismatch = true;
static bool literal_dumped = false;
static double max_diff = 0.0;
static double max_rel_diff = 0.0;
static std::uint64_t checked = 0;
static std::uint64_t mismatches = 0;
static double max_rep_diff = 0.0;
static std::uint64_t rep_mismatches = 0;
static std::ofstream sums;
static std::ofstream qsum;

static std::complex<double> dd_nodes(const PMRTermTrace& tr, int first, int last,
                                     std::complex<double> tau,
                                     std::vector<double>* saved = nullptr) {
    std::vector<double> nodes;
    for (int i = first; i <= last; ++i) nodes.push_back(tr.energies[std::size_t(i)]);
    if (saved) *saved = nodes;
    return pmr_term_exp_divdiff(nodes.data(), int(nodes.size()), tau);
}

static std::complex<double> literal_eq40(const PMRTermTrace& tr, int a, int b,
                                         double beta, double t, double dprod,
                                         bool dump) {
    const int qn = int(tr.word.size());
    if (!tr.closed || qn < 4 || tr.word[0] != b) return {0.0, 0.0};
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), qn + 1, {-beta, 0.0});
    if (std::abs(G) == 0.0) return {0.0, 0.0};
    const std::complex<double> tau1(0.0, -t), tau2(0.0, t),
                               tau3(0.0, -t), tau4(-beta, t);
    std::complex<double> total_rep1(0.0, 0.0), total_rep2(0.0, 0.0);
    for (int k1 = 1; k1 <= qn - 3; ++k1) if (tr.word[k1] == a)
      for (int k2 = k1 + 1; k2 <= qn - 2; ++k2) if (tr.word[k2] == b)
        for (int k3 = k2 + 1; k3 <= qn - 1; ++k3) if (tr.word[k3] == a) {
            const double db = pmr_term_d(b, tr.states[1]);
            const double da = pmr_term_d(a, tr.states[std::size_t(k1 + 1)]);
            const double dbd = pmr_term_d(b, tr.states[std::size_t(k2 + 1)]);
            const double dad = pmr_term_d(a, tr.states[std::size_t(k3 + 1)]);
            const auto x1 = dd_nodes(tr, 1, k1, tau1);
            const auto x2 = dd_nodes(tr, k1 + 1, k2, tau2);
            const auto x3 = dd_nodes(tr, k2 + 1, k3, tau3);
            const auto x4 = dd_nodes(tr, k3 + 1, qn, tau4);
            double dthermal = 1.0;
            for (int r = 0; r < qn; ++r)
                if (r != 0 && r != k1 && r != k2 && r != k3)
                    dthermal *= pmr_term_d(tr.word[std::size_t(r)], tr.states[std::size_t(r + 1)]);
            const auto kernels = x1 * x2 * x3 * x4;
            // Representation 1: the four marked D factors are explicit;
            // Representation 2: they remain in the full Hamiltonian D(Gamma).
            const auto cut_rep1 = dthermal * db * da * dbd * dad * kernels;
            const auto cut_rep2 = dprod * kernels;
            total_rep1 += cut_rep1;
            total_rep2 += cut_rep2;
            const double rep_diff = std::abs(cut_rep1 - cut_rep2);
            max_rep_diff = std::max(max_rep_diff, rep_diff);
            if (rep_diff > 1e-11) ++rep_mismatches;
            if (dump) {
                std::cout << "cuts=(" << k1 << "," << k2 << "," << k3 << ")\n";
                std::cout << "operator_prefactors D_B,D_A,D_Bdag,D_Adag = "
                          << db << ", " << da << ", " << dbd << ", " << dad << "\n";
                for (auto [name, first, last, tau] : {
                    std::tuple<const char*,int,int,std::complex<double>>("K1",1,k1,tau1),
                    std::tuple<const char*,int,int,std::complex<double>>("K2",k1+1,k2,tau2),
                    std::tuple<const char*,int,int,std::complex<double>>("K3",k2+1,k3,tau3),
                    std::tuple<const char*,int,int,std::complex<double>>("K4",k3+1,qn,tau4)}) {
                    std::vector<double> nodes;
                    const auto value = dd_nodes(tr, first, last, tau, &nodes);
                    std::cout << name << " nodes=";
                    for (double e : nodes) std::cout << std::setprecision(17) << e << ' ';
                    std::cout << " DDE=" << value << "\n";
                }
                std::cout << "D_thermal(excluding marked positions)=" << dthermal << "\n";
                std::cout << "literal cut Representation1=" << cut_rep1 << "\n";
                std::cout << "literal cut Representation2=" << cut_rep2 << "\n";
            }
        }
    return total_rep2;
}

static void recurse(int depth, int target_q, std::uint64_t root, std::vector<int>& word,
                    std::vector<double>& zsum, std::vector<std::complex<double>>& nsum,
                    std::vector<double>& zq, std::vector<std::complex<double>>& nq,
                    std::vector<std::complex<double>>& nq_by_q,
                    std::vector<double>& max_x_by_q,
                    std::vector<double>& sum_abs_by_q) {
    if (depth < target_q) {
        for (int g = 0; g < Nop; ++g) {
            word[std::size_t(depth)] = g;
            recurse(depth + 1, target_q, root, word, zsum, nsum, zq, nq,
                    nq_by_q, max_x_by_q, sum_abs_by_q);
        }
        return;
    }
    const auto tr = build_pmr_term_trace(root, target_q ? word.data() : nullptr, target_q);
    if (!tr.closed) return;
    lattice = std::bitset<N>(root); z = lattice; q = target_q;
    for (int i = 0; i < target_q; ++i) Sq[i] = word[std::size_t(i)];
    const double wcore = GetWeight().get_double();
    double dprod = 1.0;
    for (int r = 0; r < target_q; ++r) dprod *= pmr_term_d(word[std::size_t(r)], tr.states[std::size_t(r + 1)]);
    const double gcore = target_q == 0 ? 0.0 : 0.0; // retained only to emphasize no weight formula is used for W_core
    (void)gcore;
    ++checked;
    for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b)
      for (int it = 0; it < NT; ++it) {
        const double t = TIMES[it];
        const auto fhat = pmr_term_eq44_linear_rooted(tr, a, b, 1.0, t);
        const auto xprod = wcore * fhat;
        const bool dump = !literal_dumped;
        const auto xlit = literal_eq40(tr, a, b, 1.0, t, dprod, dump);
        if (dump) literal_dumped = true;
        const double diff = std::abs(xprod - xlit);
        max_diff = std::max(max_diff, diff);
        max_rel_diff = std::max(max_rel_diff, diff / std::max({std::abs(xprod), std::abs(xlit), 1e-300}));
        if (diff > 1e-11) {
            ++mismatches;
            if (first_mismatch) {
                first_mismatch = false;
                std::cout << std::setprecision(17)
                          << "FIRST_MISMATCH z0=" << root << " q=" << target_q
                          << " a=" << a << " b=" << b << " t=" << t << "\nword=";
                for (int i = 0; i < target_q; ++i) std::cout << word[std::size_t(i)] << ' ';
                std::cout << "\nstates=";
                for (auto s : tr.states) std::cout << s << ' ';
                std::cout << "\nenergies=";
                for (double e : tr.energies) std::cout << e << ' ';
                std::cout << "\nD_destination=";
                for (int r = 0; r < target_q; ++r) std::cout << pmr_term_d(word[std::size_t(r)], tr.states[std::size_t(r+1)]) << ' ';
                std::cout << "\nD_Gamma=" << dprod << "\nW_core=" << wcore
                          << "\nFhat_prod=" << fhat << "\nX_prod=" << xprod
                          << "\nX_literal=" << xlit << "\ndiff=" << diff << "\n";
                // Reprint literal details after the header, without changing the calculation.
                (void)literal_eq40(tr, a, b, 1.0, t, dprod, true);
            }
        }
        const std::size_t p = std::size_t(a * Nop + b) * NT + std::size_t(it);
        nq[p] += xprod;
        const std::size_t qp = std::size_t(target_q) * nq.size() + p;
        nq_by_q[qp] += xprod;
        max_x_by_q[qp] = std::max(max_x_by_q[qp], std::abs(xprod));
        sum_abs_by_q[qp] += std::abs(xprod);
    }
    zq[std::size_t(target_q)] += wcore;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const std::string output = argv[1];
    beta = 1.0; mpi_rank = 0; mpi_size = 1; rng_seed_override = 777;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2; init_rng(); init();
    std::vector<double> zq(11, 0.0); std::vector<std::complex<double>> nq(std::size_t(Nop*Nop*NT));
    std::vector<int> word(10, 0);
    sums.open(output); sums << "N,qmax,a,b,t,Z_core,N_core_Re,N_core_Im,F_core_Re,F_core_Im\n" << std::setprecision(17);
    qsum.open(output + ".q.csv");
    qsum << "N,qcut,q,a,b,t,Z_q,N_q_Re,N_q_Im,max_abs_X,sum_abs_X,cancellation_ratio\n" << std::setprecision(17);
    for (int qcut = 0; qcut <= 10; qcut += 2) {
        std::fill(zq.begin(), zq.end(), 0.0); std::fill(nq.begin(), nq.end(), std::complex<double>(0.0,0.0));
        const std::size_t P = std::size_t(Nop*Nop*NT);
        std::vector<std::complex<double>> nq_by_q(std::size_t(11)*P, {0.0,0.0});
        std::vector<double> max_x_by_q(std::size_t(11)*P, 0.0), sum_abs_by_q(std::size_t(11)*P, 0.0);
        for (int qlen = 0; qlen <= qcut; qlen += 2)
            for (std::uint64_t root = 0; root < (1ULL << N); ++root) {
                std::vector<double> dummyz(9,0.0); std::vector<std::complex<double>> dummyn(std::size_t(Nop*Nop*NT));
                recurse(0, qlen, root, word, dummyz, dummyn, zq, nq,
                        nq_by_q, max_x_by_q, sum_abs_by_q);
            }
        double ztot = 0.0; for (int qx=0; qx<=qcut; qx+=2) ztot += zq[std::size_t(qx)];
        for (int a=0;a<Nop;++a) for(int b=0;b<Nop;++b) for(int it=0;it<NT;++it){
            const auto n=nq[std::size_t(a*Nop+b)*NT+std::size_t(it)];
            sums << N << ',' << qcut << ',' << a << ',' << b << ',' << TIMES[it] << ',' << ztot << ',' << n.real() << ',' << n.imag() << ',' << (ztot? n.real()/ztot:0.0) << ',' << (ztot? n.imag()/ztot:0.0) << '\n';
            for (int qx=0; qx<=qcut; qx+=2) {
                const std::size_t qp=std::size_t(qx)*P+std::size_t(a*Nop+b)*NT+std::size_t(it);
                const double den=std::abs(nq_by_q[qp]);
                qsum << N << ',' << qcut << ',' << qx << ',' << a << ',' << b << ',' << TIMES[it] << ','
                     << zq[std::size_t(qx)] << ',' << nq_by_q[qp].real() << ',' << nq_by_q[qp].imag() << ','
                     << max_x_by_q[qp] << ',' << sum_abs_by_q[qp] << ','
                     << (den>0.0 ? sum_abs_by_q[qp]/den : 0.0) << '\n';
            }
        }
        qsum.flush(); sums.flush();
    }
    std::cout << "N=" << N << " checked=" << checked << " mismatches=" << mismatches
              << " max_diff=" << max_diff << " max_rel_diff=" << max_rel_diff
              << " rep_mismatches=" << rep_mismatches
              << " max_rep_diff=" << max_rep_diff << "\n";
    divdiff_clear_up();
    return mismatches ? 1 : 0;
}
