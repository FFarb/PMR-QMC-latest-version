#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <vector>

static constexpr int Q = 12;
static constexpr int NT = 15;
static const double TIMES[NT] = {0.00,0.15,0.30,0.45,0.60,0.75,0.90,1.05,1.20,1.35,1.50,1.65,1.80,1.95,2.10};

static std::vector<std::complex<double>> sector_segment(const PMRTermTrace& tr, int first, int last) {
    std::vector<std::complex<double>> out(NT);
    std::vector<double> nodes;
    for (int i=first; i<=last; ++i) nodes.push_back(tr.energies[std::size_t(i)]);
    for (int it=0; it<NT; ++it) {
        const double t=TIMES[it];
        // This helper is used by the caller for each of the four contour legs.
        out[std::size_t(it)] = pmr_term_exp_divdiff(nodes.data(), int(nodes.size()), {0.0,-t});
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc != 4) { std::cerr << "usage: exact_q12_sector output.csv root_first root_last_exclusive\n"; return 2; }
    const std::uint64_t root_first=std::stoull(argv[2]), root_last=std::stoull(argv[3]);
    beta=1.0; mpi_rank=0; mpi_size=1; rng_seed_override=777;
    divdiff_init();
    divdiff dd(qmax+4,500), ddfs(qmax+4,500), dd1(qmax+4,500), dd2(qmax+4,500);
    d=&dd; dfs=&ddfs; ds1=&dd1; ds2=&dd2; init_rng(); init();
    const std::size_t P=std::size_t(Nop*Nop*NT);
    std::vector<std::complex<double>> nsum(P, {0.0,0.0});
    std::vector<std::uint64_t> contributing(std::size_t(Nop*Nop),0);
    std::uint64_t words_examined=0, closed_words=0, nonzero_weight=0;
    double zq12=0.0;
    const auto started=std::chrono::steady_clock::now();
    std::vector<int> word(Q,0);
    std::function<void(int,std::uint64_t,std::uint64_t)> recurse;
    recurse = [&](int depth, std::uint64_t root, std::uint64_t perm) {
        if (depth<Q) {
            for (int g=0; g<Nop; ++g) {
                word[std::size_t(depth)]=g;
                recurse(depth+1, root, perm ^ P_matrix[g].to_ullong());
            }
            return;
        }
        ++words_examined;
        if (perm!=0) return;
        ++closed_words;
        const auto tr=build_pmr_term_trace(root, word.data(), Q);
        if (!tr.closed) return;
        lattice=std::bitset<N>(root); z=lattice; q=Q;
        for (int i=0;i<Q;++i) Sq[i]=word[std::size_t(i)];
        const double w=GetWeight().get_double();
        zq12 += w;
        if (w!=0.0) ++nonzero_weight;
        double dprod=1.0;
        for (int r=0;r<Q;++r) dprod*=pmr_term_d(word[std::size_t(r)], tr.states[std::size_t(r+1)]);
        const double qpref=beta_pow_factorial[Q].get_double();
        bool has_pair[Nop*Nop] = {};
        for (int a=0;a<Nop;++a) for (int b=0;b<Nop;++b) {
            if (word[0]!=b) continue;
            const int pair=a*Nop+b;
            bool has=false;
            for (int k1=1;k1<=Q-3;++k1) if (word[std::size_t(k1)]==a)
                for (int k2=k1+1;k2<=Q-2;++k2) if (word[std::size_t(k2)]==b)
                    for (int k3=k2+1;k3<=Q-1;++k3) if (word[std::size_t(k3)]==a) {
                        has=true;
                        std::vector<double> n1,n2,n3,n4;
                        for (int i=1;i<=k1;++i) n1.push_back(tr.energies[std::size_t(i)]);
                        for (int i=k1+1;i<=k2;++i) n2.push_back(tr.energies[std::size_t(i)]);
                        for (int i=k2+1;i<=k3;++i) n3.push_back(tr.energies[std::size_t(i)]);
                        for (int i=k3+1;i<=Q;++i) n4.push_back(tr.energies[std::size_t(i)]);
                        for (int it=0;it<NT;++it) {
                            const double t=TIMES[it];
                            const auto k_1=pmr_term_exp_divdiff(n1.data(),int(n1.size()),{0.0,-t});
                            const auto k_2=pmr_term_exp_divdiff(n2.data(),int(n2.size()),{0.0,t});
                            const auto k_3=pmr_term_exp_divdiff(n3.data(),int(n3.size()),{0.0,-t});
                            const auto k_4=pmr_term_exp_divdiff(n4.data(),int(n4.size()),{-1.0,t});
                            nsum[std::size_t(pair)*NT+std::size_t(it)] += dprod*qpref*k_1*k_2*k_3*k_4;
                        }
                    }
            if (has) ++contributing[std::size_t(pair)];
        }
    };
    for (std::uint64_t root=root_first;root<root_last;++root) recurse(0,root,0);
    std::ofstream out(argv[1]);
    out << "N,q,a,b,t,Z_q12,N_q12_Re,N_q12_Im,contributing_configs,words_examined,closed_words,nonzero_weight,runtime\n" << std::setprecision(17);
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    for (int a=0;a<Nop;++a) for (int b=0;b<Nop;++b) for (int it=0;it<NT;++it) {
        const auto n=nsum[std::size_t(a*Nop+b)*NT+std::size_t(it)];
        out << N << ',' << Q << ',' << a << ',' << b << ',' << TIMES[it] << ',' << zq12 << ','
            << n.real() << ',' << n.imag() << ',' << contributing[std::size_t(a*Nop+b)] << ','
            << words_examined << ',' << closed_words << ',' << nonzero_weight << ',' << elapsed << '\n';
    }
    std::cout << "N=" << N << " q=" << Q << " words_examined=" << words_examined
              << " closed_words=" << closed_words << " nonzero_weight=" << nonzero_weight
              << " runtime=" << elapsed << "\n";
    divdiff_clear_up(); return 0;
}
