#pragma once

#include "pmr_term_otoc.hpp"

// Public production-facing term reference.  `a` and `b` are indices in the
// Hamiltonian's native PMR term table; no physical-operator compilation is
// performed.  The sampler driver supplies one ordinary closed configuration
// to evaluate_pmr_term_otoc_configuration for all requested times.
inline std::vector<std::complex<double>> measure_otoc_configuration(
    std::uint64_t root, const int* word, int q, int a, int b, double beta,
    const std::vector<double>& times) {
    return evaluate_pmr_term_otoc_configuration(root, word, q, a, b, beta, times);
}
