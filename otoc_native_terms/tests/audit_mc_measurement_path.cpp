#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

// Independent literal rooted Eq.44 evaluator for the measurement-path audit.
// It deliberately does not call pmr_term_eq44_linear_rooted or any production
// slicing helper.
static std::complex<double> independent_eq44(const PMRTermTrace& tr, int a, int b,
                                             double beta_in, double t) {
    const int qn = int(tr.word.size());
    if (!tr.closed || qn < 4 || tr.word[0] != b) return {0.0, 0.0};
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), qn + 1, {-beta_in, 0.0});
    if (std::abs(G) == 0.0) return {0.0, 0.0};
    const std::complex<double> tau1(0.0, -t), tau2(0.0, t),
                               tau3(0.0, -t), tau4(-beta_in, t);
    auto segment = [&](int first, int last, std::complex<double> tau) {
        std::vector<double> nodes;
        for (int i = first; i <= last; ++i) nodes.push_back(tr.energies[std::size_t(i)]);
        return pmr_term_exp_divdiff(nodes.data(), int(nodes.size()), tau);
    };
    std::complex<double> total(0.0, 0.0);
    for (int k1 = 1; k1 <= qn - 3; ++k1) if (tr.word[k1] == a)
        for (int k2 = k1 + 1; k2 <= qn - 2; ++k2) if (tr.word[k2] == b)
            for (int k3 = k2 + 1; k3 <= qn - 1; ++k3) if (tr.word[k3] == a)
                total += segment(1, k1, tau1) * segment(k1 + 1, k2, tau2) *
                         segment(k2 + 1, k3, tau3) * segment(k3 + 1, qn, tau4);
    return total / G;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: audit_mc_measurement_path samples seed output_prefix\n";
        return 2;
    }
    const std::uint64_t samples = std::stoull(argv[1]);
    const unsigned seed = unsigned(std::stoul(argv[2]));
    const std::string prefix = argv[3];
    constexpr int A = 0, B = 0;
    constexpr double beta_in = 1.0, time = 2.10;
    beta = beta_in; rng_seed_override = int(seed); mpi_rank = 0; mpi_size = 1;
    divdiff_init();
    divdiff dd(qmax + 4, 500), ddfs(qmax + 4, 500), dd1(qmax + 4, 500), dd2(qmax + 4, 500);
    d = &dd; dfs = &ddfs; ds1 = &dd1; ds2 = &dd2; init_rng(); init();
    for (step = 0; step < Tsteps; ++step) update();
    long double sum_prod_re = 0.0L, sum_prod_im = 0.0L;
    long double sum_ind_re = 0.0L, sum_ind_im = 0.0L;
    std::uint64_t mismatch_count = 0;
    double max_per_sample_diff = 0.0;
    std::vector<std::uint64_t> count_q(std::size_t(qmax + 1), 0);
    std::vector<long double> sum_q(std::size_t(qmax + 1), 0.0L), sum_abs_q(std::size_t(qmax + 1), 0.0L);
    std::vector<double> max_abs_q(std::size_t(qmax + 1), 0.0);
    const auto started = std::chrono::steady_clock::now();
    for (std::uint64_t sample = 0; sample < samples; ++sample) {
        for (step = 0; step < stepsPerMeasurement; ++step) update();
        currWeight = GetWeight();
        const PMRTermTrace tr = build_pmr_term_trace(z.to_ullong(), Sq, q);
        const auto prod = pmr_term_eq44_linear_rooted(tr, A, B, beta_in, time);
        const auto independent = independent_eq44(tr, A, B, beta_in, time);
        const double diff = std::abs(prod - independent);
        max_per_sample_diff = std::max(max_per_sample_diff, diff);
        if (diff > 1e-12) ++mismatch_count;
        sum_prod_re += prod.real(); sum_prod_im += prod.imag();
        sum_ind_re += independent.real(); sum_ind_im += independent.imag();
        const std::size_t qi = std::size_t(std::min(q, qmax));
        ++count_q[qi]; sum_q[qi] += prod.real(); sum_abs_q[qi] += std::abs(prod); max_abs_q[qi] = std::max(max_abs_q[qi], std::abs(prod));
    }
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::ofstream out(prefix + ".summary.csv");
    out << "N,a,b,t,samples,seed,prod_mean_re,prod_mean_im,independent_mean_re,independent_mean_im,mean_diff_re,mean_diff_im,mismatch_count,max_per_sample_diff,runtime\n";
    const long double inv = 1.0L / static_cast<long double>(samples);
    out << N << ',' << A << ',' << B << ',' << time << ',' << samples << ',' << seed << ','
        << double(sum_prod_re*inv) << ',' << double(sum_prod_im*inv) << ','
        << double(sum_ind_re*inv) << ',' << double(sum_ind_im*inv) << ','
        << double((sum_prod_re-sum_ind_re)*inv) << ',' << double((sum_prod_im-sum_ind_im)*inv) << ','
        << mismatch_count << ',' << max_per_sample_diff << ',' << elapsed << '\n';
    std::ofstream qout(prefix + ".q.csv");
    qout << "N,q,count,frequency,mean_estimator_re,mean_abs_estimator,max_abs_estimator\n" << std::setprecision(17);
    for (int qi = 0; qi <= qmax; ++qi) if (count_q[std::size_t(qi)] != 0)
        qout << N << ',' << qi << ',' << count_q[std::size_t(qi)] << ','
             << double(count_q[std::size_t(qi)] * inv) << ','
             << double(sum_q[std::size_t(qi)] / static_cast<long double>(count_q[std::size_t(qi)])) << ','
             << double(sum_abs_q[std::size_t(qi)] / static_cast<long double>(count_q[std::size_t(qi)])) << ','
             << max_abs_q[std::size_t(qi)] << '\n';
    std::cout << std::setprecision(17)
              << "N=" << N << " samples=" << samples << " mean_prod=("
              << double(sum_prod_re*inv) << ',' << double(sum_prod_im*inv) << ") mean_independent=("
              << double(sum_ind_re*inv) << ',' << double(sum_ind_im*inv) << ") mean_diff=("
              << double((sum_prod_re-sum_ind_re)*inv) << ',' << double((sum_prod_im-sum_ind_im)*inv)
              << ") mismatch_count=" << mismatch_count << " max_per_sample_diff=" << max_per_sample_diff
              << " seconds=" << elapsed << '\n';
    divdiff_clear_up();
    return (mismatch_count == 0) ? 0 : 1;
}
