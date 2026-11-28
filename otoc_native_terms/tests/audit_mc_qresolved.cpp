#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <chrono>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

struct Probe { int a; int b; double t; };

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: audit_mc_qresolved samples seed output_prefix\n";
        return 2;
    }
    const std::uint64_t samples = std::stoull(argv[1]);
    const unsigned seed = unsigned(std::stoul(argv[2]));
    const std::string prefix = argv[3];
    const std::vector<Probe> probes = {{0,0,0.00},{0,0,0.30},{1,1,1.50},{0,0,2.10}};
    beta = 1.0; rng_seed_override = int(seed); mpi_rank = 0; mpi_size = 1;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2; init_rng(); init();
    for (step = 0; step < Tsteps; ++step) update();

    const std::size_t nq = std::size_t(qmax + 1), np = probes.size();
    std::vector<std::uint64_t> count(nq, 0);
    std::vector<long double> sum_re(nq*np, 0.0L), sum_im(nq*np, 0.0L);
    std::vector<double> max_abs(nq*np, 0.0);
    const auto started = std::chrono::steady_clock::now();
    for (std::uint64_t sample = 0; sample < samples; ++sample) {
        for (step = 0; step < stepsPerMeasurement; ++step) update();
        const PMRTermTrace tr = build_pmr_term_trace(z.to_ullong(), Sq, q);
        const std::size_t qi = std::size_t(std::min(q, qmax));
        ++count[qi];
        for (std::size_t pi = 0; pi < np; ++pi) {
            const auto v = pmr_term_eq44_linear_rooted(tr, probes[pi].a, probes[pi].b, 1.0, probes[pi].t);
            const std::size_t ix = qi*np + pi;
            sum_re[ix] += v.real(); sum_im[ix] += v.imag(); max_abs[ix] = std::max(max_abs[ix], std::abs(v));
        }
    }
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::ofstream out(prefix + ".csv");
    out << "N,q,a,b,t,count,frequency,MC_sum_Re,MC_sum_Im,MC_mean_Re,MC_mean_Im,MC_contribution_Re,MC_contribution_Im,max_abs_estimator\n" << std::setprecision(17);
    for (int qi = 0; qi <= qmax; ++qi) if (count[std::size_t(qi)] != 0) {
        const long double c = static_cast<long double>(count[std::size_t(qi)]);
        const long double freq = c / static_cast<long double>(samples);
        for (std::size_t pi = 0; pi < np; ++pi) {
            const std::size_t ix = std::size_t(qi)*np + pi;
            out << N << ',' << qi << ',' << probes[pi].a << ',' << probes[pi].b << ',' << probes[pi].t << ','
                << count[std::size_t(qi)] << ',' << double(freq) << ',' << double(sum_re[ix]) << ',' << double(sum_im[ix]) << ','
                << double(sum_re[ix]/c) << ',' << double(sum_im[ix]/c) << ','
                << double(sum_re[ix]/static_cast<long double>(samples)) << ','
                << double(sum_im[ix]/static_cast<long double>(samples)) << ',' << max_abs[ix] << '\n';
        }
    }
    std::ofstream meta(prefix + ".meta.txt");
    meta << std::setprecision(17) << "N=" << N << " samples=" << samples << " seed=" << seed
         << " mean_q=";
    long double mq = 0.0L; for (int qi = 0; qi <= qmax; ++qi) mq += static_cast<long double>(qi)*static_cast<long double>(count[std::size_t(qi)]);
    meta << double(mq/static_cast<long double>(samples)) << " max_q=";
    int maxqobs = 0; for (int qi = 0; qi <= qmax; ++qi) if (count[std::size_t(qi)]) maxqobs = qi;
    meta << maxqobs << " runtime=" << elapsed << '\n';
    std::cout << std::setprecision(17) << "N=" << N << " samples=" << samples << " mean_q="
              << double(mq/static_cast<long double>(samples)) << " max_q=" << maxqobs << " seconds=" << elapsed << '\n';
    divdiff_clear_up();
    return 0;
}
