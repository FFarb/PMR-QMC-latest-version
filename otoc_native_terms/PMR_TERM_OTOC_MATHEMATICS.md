# PMR-term OTOC V1 mathematics

This test pipeline accepts only native Hamiltonian terms

\[
H=D_0+\sum_{j=0}^{M-1}D_jP_j,\qquad A=D_aP_a,\quad B=D_bP_b.
\]

The sampler supplies one closed ordinary PMR configuration
`C=(z0;j1,...,jq)`, with `z[r+1]=P[j[r]]z[r]`, `z[q]=z0`, energies
`E[r]=<z[r]|D0|z[r]>`, and destination-state product
`D(Gamma)=prod_r D[j[r]](z[r+1])`. The frozen PMR weight is
`W_C=D(Gamma)G_C`; the measurement layer never changes that weight and never
adds another `D_j` factor for a marked native term.

For the generated XXZ terms, the adjoints are the same native terms. Strict
Eq.44 uses one ordinary sampler root. The first word entry must be `b`; the
remaining marks are ordered positions `1 <= k1 < k2 < k3 < q` with
`j[k1]=a`, `j[k2]=b`, and `j[k3]=a`. There is no cyclic root averaging and no
insertion-dependent re-rooting.

The four Eq.45 segment times are

`tau1=-i*t`, `tau2=+i*t`, `tau3=-i*t`, `tau4=-beta+i*t`.

For each valid mark triple the contribution is

\[
G_C^{-1}
K(E_1,\ldots,E_{k_1};\tau_1)
K(E_{k_1+1},\ldots,E_{k_2};\tau_2)
K(E_{k_2+1},\ldots,E_{k_3};\tau_3)
K(E_{k_3+1},\ldots,E_q;\tau_4),
\]

where `K` is the existing complex exponential divided difference. Endpoint
nodes are retained for zero-length gaps exactly as in Eq.45. The production
code accumulates suffix, middle, and prefix sums in
`pmr_term_eq44_linear_rooted`; the explicit triple-loop implementation in
`tests/eq44_bruteforce_reference.hpp` is test-only.

Implementation map:

| Symbol | Code |
|---|---|
| `P_j`, `D_j` | generated `src/pmrqmc/hamiltonian.hpp` tables |
| `z_r`, `E_r` | `build_pmr_term_trace` |
| `G_C` | `pmr_term_exp_divdiff(..., q+1, {-beta,0})` |
| `K` | `pmr_term_segment` |
| `k1,k2,k3` | mark tests in `pmr_term_eq44_linear_rooted` |
| all requested times | `evaluate_pmr_term_otoc_configuration` |

The evaluator uses the sampled word and energy trajectory only; it allocates
no Hilbert-space matrix or operator inventory. Its dynamic suffix/middle
accumulation removes the fourth cut loop and is linear in the number of
requested times; the remaining cut accumulation is bounded by sampled word
length `q` (the benchmark q is at most 6 for n=2/n=4).
