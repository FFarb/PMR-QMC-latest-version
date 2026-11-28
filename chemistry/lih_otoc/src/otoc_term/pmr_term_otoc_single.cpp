#include "pmr_term_otoc.hpp"
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 7) {
        std::cerr << "usage: pmr_term_otoc_single samples seed beta term_a term_b output.csv\n";
        return 2;
    }
    const auto samples = std::stoull(argv[1]);
    const unsigned seed = unsigned(std::stoul(argv[2]));
    beta = std::stod(argv[3]);
    const int a = std::stoi(argv[4]), b = std::stoi(argv[5]);
    const std::string output = argv[6];
    output_dir = std::filesystem::path(output).parent_path().string();
    if (output_dir.empty()) output_dir = ".";
    validate_pmr_term_operator({a});
    validate_pmr_term_operator({b});
    if (!pmr_term_is_hermitian(a) || !pmr_term_is_hermitian(b))
        throw std::invalid_argument("OTOC operators must be Hermitian native PMR terms D_j P_j");
    rng_seed_override = int(seed);
    mpi_rank = 0; mpi_size = 1;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2;
    init_rng(); init();
    for (step = 0; step < Tsteps; ++step) update();
    const int ntime = 15;
    std::ofstream out(output);
    if (!out) throw std::runtime_error("cannot open output CSV");
    out << "N,term_a,term_b,beta,samples,seed,t,MC_Re,MC_Im\n" << std::setprecision(17);
    std::vector<std::complex<double>> sum(ntime);
    double sign_sum = 0.0, q_sum = 0.0;
    int q_max = 0;
    for (std::uint64_t s = 0; s < samples; ++s) {
        for (int k = 0; k < stepsPerMeasurement; ++k) update();
        currWeight = GetWeight();
        const auto trace = build_pmr_term_trace(lattice.to_ullong(), Sq, q);
        if (!trace.closed) throw std::runtime_error("sampled PMR word is not closed");
        for (int it = 0; it < ntime; ++it) {
            const double t = 0.15 * it;
            sum[it] += pmr_term_eq44_linear_rooted(trace, a, b, beta, t);
        }
        sign_sum += double(currWeight.sgn()); q_sum += q; q_max = std::max(q_max, q);
    }
    for (int it = 0; it < ntime; ++it) {
        const double t = 0.15 * it; const auto mean = sum[it] / double(samples);
        out << N << ',' << a << ',' << b << ',' << beta << ',' << samples << ',' << seed << ',' << t << ',' << mean.real() << ',' << mean.imag() << '\n';
    }
    out.close();
    std::cout << "native_terms=D_aP_a,D_bP_b term_indices=" << a << ',' << b
              << " mean_q=" << q_sum/samples << " max_q=" << q_max
              << " average_sign=" << sign_sum/samples << "\n";
#ifdef LOG_UPDATES
    write_update_log();
#endif
    divdiff_clear_up();
    return 0;
}
