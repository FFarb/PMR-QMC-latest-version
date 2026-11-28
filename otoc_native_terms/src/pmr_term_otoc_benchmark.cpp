#include "otoc_term/pmr_term_otoc.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

struct Accum {
    std::vector<std::complex<double>> sum, sum2;
    double q_sum = 0.0, q_max = 0.0, sign_sum = 0.0;
};

static std::vector<double> grid() {
    std::vector<double> out(15);
    for (int i = 0; i < 15; ++i) out[std::size_t(i)] = 0.15 * i;
    return out;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: pmr_term_otoc_benchmark samples seed output.csv\n";
        return 2;
    }
    const std::uint64_t samples = std::stoull(argv[1]);
    const unsigned seed = unsigned(std::stoul(argv[2]));
    const std::string output = argv[3];
    const double beta_in = 1.0;
    const auto times = grid();
    const int npairs = Nop * Nop;
    auto acc = std::vector<Accum>(static_cast<std::size_t>(npairs));
    for (auto& x : acc) {
        x.sum.assign(times.size(), {});
        x.sum2.assign(times.size(), {});
    }

    beta = beta_in;
    rng_seed_override = int(seed);
    mpi_rank = 0; mpi_size = 1;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2;
    init_rng();
    init();
    for (step = 0; step < Tsteps; ++step) update();

    const auto started = std::chrono::steady_clock::now();
    for (std::uint64_t sample = 0; sample < samples; ++sample) {
        for (step = 0; step < stepsPerMeasurement; ++step) update();
        currWeight = GetWeight();
        const PMRTermTrace sampled_trace = build_pmr_term_trace(
            z.to_ullong(), Sq, q);
        std::vector<std::vector<std::complex<double>>> values(
            std::size_t(npairs), std::vector<std::complex<double>>(times.size()));
        for (int a = 0; a < Nop; ++a) {
            for (int b = 0; b < Nop; ++b) {
                const int p = a * Nop + b;
                auto& row = values[std::size_t(p)];
                for (std::size_t it = 0; it < times.size(); ++it)
                    row[it] = pmr_term_eq44_linear_rooted(
                        sampled_trace, a, b, beta_in, times[it]);
            }
        }
        const double sign = double(currWeight.sgn());
        for (auto& x : acc) { x.q_sum += q; x.q_max = std::max(x.q_max, double(q)); x.sign_sum += sign; }
        for (int p = 0; p < npairs; ++p) {
            for (std::size_t it = 0; it < times.size(); ++it) {
                // Eq. (47): every post-thermalization sampled configuration
                // contributes exactly one estimator value to N_MC.  Native
                // XXZ PMR weights are positive here; do not normalize by the
                // number of matching cuts, embeddings, or nonzero values.
                const auto x = values[std::size_t(p)][it];
                acc[std::size_t(p)].sum[it] += x;
                acc[std::size_t(p)].sum2[it] += std::complex<double>(x.real()*x.real(), x.imag()*x.imag());
            }
        }
        if ((sample + 1) % 10000 == 0) std::cout << "completed " << (sample + 1) << "/" << samples << "\n";
    }
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::ofstream out(output);
    out << "N,a,b,beta,samples,seed,t,MC_Re,MC_Im,stderr_Re,stderr_Im\n" << std::setprecision(17);
    const double inv = 1.0 / double(samples);
    const double sign_mean = acc.empty() ? 0.0 : acc.front().sign_sum * inv;
    for (int a = 0; a < Nop; ++a) for (int b = 0; b < Nop; ++b) {
        const auto& x = acc[std::size_t(a*Nop+b)];
        for (std::size_t it = 0; it < times.size(); ++it) {
            const auto mean = x.sum[it] * inv;
            const double mr = x.sum2[it].real() * inv;
            const double mi = x.sum2[it].imag() * inv;
            const double sr = std::sqrt(std::max(0.0, mr - (x.sum[it].real()*inv)*(x.sum[it].real()*inv)) /
                                        std::max(1.0, double(samples-1)));
            const double si = std::sqrt(std::max(0.0, mi - (x.sum[it].imag()*inv)*(x.sum[it].imag()*inv)) /
                                        std::max(1.0, double(samples-1)));
            out << N << ',' << a << ',' << b << ',' << beta_in << ',' << samples << ',' << seed << ','
                << times[it] << ',' << mean.real() << ',' << mean.imag() << ',' << sr << ',' << si << '\n';
        }
    }
    divdiff_clear_up();
    std::cout << "N=" << N << " pairs=" << npairs << " samples=" << samples
              << " mean_q=" << acc.front().q_sum*inv
              << " max_q=" << acc.front().q_max
              << " average_sign=" << sign_mean
              << " seconds=" << elapsed
              << " samples_per_sec=" << double(samples)/elapsed << "\n";
    return 0;
}
