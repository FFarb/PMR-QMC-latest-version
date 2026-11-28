#pragma once

// PMR-term-only OTOC V1.
// The only supported operators are native Hamiltonian terms D_a P_a.
// This header deliberately contains no Pauli parser, projector, Q(t), ED,
// full-Hilbert object, or generalized contour implementation.

#include "../pmrqmc/mainQMC.hpp"
#include <algorithm>
#include <array>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

struct PMRTermOperator {
    int generator_index = -1;
};

struct PMRTermTrace {
    std::uint64_t root = 0;
    std::vector<int> word;
    std::vector<std::uint64_t> states;
    std::vector<double> energies;
    bool closed = false;
};

inline void validate_pmr_term_operator(PMRTermOperator op) {
    if (op.generator_index < 0 || op.generator_index >= Nop)
        throw std::invalid_argument("PMR_TERM_OPERATOR_INDEX_OUT_OF_RANGE");
}

inline bool pmr_term_is_hermitian(int g) {
    // Every generated XXZ bond term is real diagonal D_g times an involutive
    // permutation P_g.  The only algebraic check needed is [D_g,P_g]=0:
    // every Z-mask in D_g overlaps the flip mask evenly.
    validate_pmr_term_operator({g});
    const auto p = P_matrix[g].to_ullong();
    for (int k = 0; k < D_size[g]; ++k) {
        const auto overlap = D_product[g][k].to_ullong() & p;
        if (std::bitset<64>(overlap).count() & 1)
            return false;
    }
    return true;
}

inline int pmr_term_adjoint_index(int g) {
    if (!pmr_term_is_hermitian(g))
        throw std::invalid_argument("PMR_TERM_ADJOINT_NOT_NATIVE_HERMITIAN");
    return g;
}

inline double pmr_term_energy(std::uint64_t state) {
    std::bitset<N> z(state);
    double value = 0.0;
    for (int k = 0; k < D0_size; ++k) {
        const int parity = int((D0_product[k] & (~z)).count()) & 1;
        value -= double(2 * parity - 1) * D0_coeff[k];
    }
    return value;
}

inline double pmr_term_d(int g, std::uint64_t state) {
    std::bitset<N> z(state);
    double value = 0.0;
    for (int k = 0; k < D_size[g]; ++k) {
        const int parity = int((D_product[g][k] & (~z)).count()) & 1;
        value -= double(2 * parity - 1) * D_coeff[g][k];
    }
    return value;
}

inline PMRTermTrace build_pmr_term_trace(std::uint64_t root,
                                         const int* word, int qn) {
    PMRTermTrace tr;
    tr.root = root;
    tr.word.assign(word, word + qn);
    tr.states.resize(std::size_t(qn) + 1);
    tr.energies.resize(std::size_t(qn) + 1);
    tr.states[0] = root;
    tr.energies[0] = pmr_term_energy(root);
    for (int r = 0; r < qn; ++r) {
        tr.states[std::size_t(r + 1)] =
            tr.states[std::size_t(r)] ^ P_matrix[word[r]].to_ullong();
        tr.energies[std::size_t(r + 1)] =
            pmr_term_energy(tr.states[std::size_t(r + 1)]);
    }
    tr.closed = tr.states.back() == tr.states.front();
    return tr;
}

inline std::complex<double> pmr_term_exp_divdiff(const double* nodes,
                                                 int count,
                                                 std::complex<double> tau) {
    if (count <= 0) return {1.0, 0.0};
    const int order = count - 1;
    if (std::abs(tau) == 0.0)
        return order == 0 ? std::complex<double>(1.0, 0.0)
                          : std::complex<double>(0.0, 0.0);
    // Stable Taylor/Newton evaluation matching the frozen PMR divided
    // difference convention.  Nodes are shifted before the series is formed.
    long double center = 0.0L;
    for (int i = 0; i < count; ++i) center += nodes[i];
    center /= static_cast<long double>(count);
    constexpr int MAX_EXTRA = 160;
    std::array<long double, MAX_EXTRA + 1> complete{};
    complete[0] = 1.0L;
    for (int i = 0; i < count; ++i) {
        const long double y = static_cast<long double>(nodes[i]) - center;
        for (int k = 1; k <= MAX_EXTRA; ++k) complete[k] += y * complete[k - 1];
    }
    const std::complex<long double> z(static_cast<long double>(tau.real()),
                                     static_cast<long double>(tau.imag()));
    std::complex<long double> power(1.0L, 0.0L), sum(0.0L, 0.0L);
    long double factorial = 1.0L;
    for (int i = 1; i <= order; ++i) {
        power *= z; factorial *= static_cast<long double>(i);
    }
    sum = power / factorial;
    int quiet = 0;
    for (int k = 1; k <= MAX_EXTRA; ++k) {
        power *= z; factorial *= static_cast<long double>(order + k);
        const auto term = power * complete[k] / factorial;
        sum += term;
        if (std::abs(term) <= 2e-19L * std::max(1.0L, std::abs(sum))) {
            if (++quiet >= 4) break;
        } else quiet = 0;
    }
    const auto answer = std::exp(z * center) * sum;
    return {double(answer.real()), double(answer.imag())};
}

inline std::complex<double> pmr_term_segment(const PMRTermTrace& tr,
                                             int begin, int end,
                                             std::complex<double> tau) {
    if (begin < 0 || end < begin || end >= int(tr.energies.size())) return {0.0,0.0};
    return pmr_term_exp_divdiff(tr.energies.data() + begin, end - begin + 1, tau);
}

// Production evaluator: literal rooted Eq. (37)-(39)/(44)-(47) for native
// terms.  The sampled word is never rotated: B occupies the prefix
// j[0]==b, and the only free cuts are
//   k1=1..q-3, k2=k1+1..q-2, k3=k2+1..q-1.
// The dynamic sums below are only an O(q) implementation of that ordered
// cut sum; they do not introduce cyclic roots or a second normalization.
inline std::complex<double> pmr_term_eq44_linear_rooted(
    const PMRTermTrace& tr, int a, int b, double beta, double t) {
    if (!tr.closed) return {0.0,0.0};
    const int qn = int(tr.word.size());
    if (qn < 4 || tr.word[0] != b) return {0.0,0.0};
    // Original PMR-QMC convention: exp(-beta)[E_0,...,E_q], with E_q=E_0
    // for a closed walk. The final complex-time segment uses the same full
    // wrap list.
    const auto G = pmr_term_exp_divdiff(tr.energies.data(), qn + 1, {-beta,0.0});
    if (std::abs(G) == 0.0) return {0.0,0.0};
    const std::complex<double> tau1(0.0,-t), tau2(0.0,t),
                               tau3(0.0,-t), tau4(-beta,t);
    auto tail = std::vector<std::complex<double>>(static_cast<std::size_t>(qn));
    auto middle = std::vector<std::complex<double>>(static_cast<std::size_t>(qn));
    // Zero-based k2 is the Eq. (38) cut; word[k2] is j_{k2+1}=b^dagger.
    for (int k2 = qn - 2; k2 >= 1; --k2) {
        if (tr.word[k2] != b) continue;
        std::complex<double> value(0.0,0.0);
        for (int k3 = k2 + 1; k3 <= qn - 1; ++k3) {
            if (tr.word[k3] != a) continue;
            const auto x = pmr_term_segment(tr, k2 + 1, k3, tau3);
            const auto y = pmr_term_segment(tr, k3 + 1, qn, tau4);
            value += x * y;
        }
        tail[std::size_t(k2)] = value;
    }
    // Zero-based k1 is the Eq. (37) cut; word[k1] is j_{k1+1}=a.
    for (int k1 = qn - 3; k1 >= 1; --k1) {
        if (tr.word[k1] != a) continue;
        std::complex<double> value(0.0,0.0);
        for (int k2 = k1 + 1; k2 <= qn - 2; ++k2) {
            if (tr.word[k2] != b) continue;
            const auto x = pmr_term_segment(tr, k1 + 1, k2, tau2);
            value += x * tail[std::size_t(k2)];
        }
        middle[std::size_t(k1)] = value;
    }
    std::complex<double> sum(0.0,0.0);
    // Eq. (39) is included in the tail construction: k3 runs from
    // k2+1 through q-1, and the final segment contains E_{k3+1}...E_q
    // with E_q=E_0 as the single closure node.
    for (int k1 = 1; k1 <= qn - 3; ++k1) {
        if (tr.word[k1] != a) continue;
        const auto x = pmr_term_segment(tr, 1, k1, tau1);
        sum += x * middle[std::size_t(k1)];
    }
    const auto answer = sum / G;
    return answer;
}

inline std::vector<std::complex<double>> evaluate_pmr_term_otoc_configuration(
    std::uint64_t root, const int* word, int qn, int a, int b, double beta,
    const std::vector<double>& times) {
    validate_pmr_term_operator({a});
    validate_pmr_term_operator({b});
    (void)pmr_term_adjoint_index(a);
    (void)pmr_term_adjoint_index(b);
    const PMRTermTrace tr = build_pmr_term_trace(root, word, qn);
    std::vector<std::complex<double>> out(times.size());
    for (std::size_t i = 0; i < times.size(); ++i)
        out[i] = pmr_term_eq44_linear_rooted(tr, a, b, beta, times[i]);
    return out;
}
