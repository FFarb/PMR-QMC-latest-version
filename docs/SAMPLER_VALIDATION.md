# Ordinary sampler corrections and independent validation

The ordinary sampler now applies Metropolis–Hastings to block rotations and closed-word reorders using the original configuration weight. Cycle completion pairs a contiguous window with a randomly ordered cycle complement. Segment exchange draws four cuts from a distribution with a symmetric inverse. The selected particle and sublattice sectors constrain every trace vertex.

The molecular sampler includes a reversible three- or four-hop proposal that can reach short closed words outside the elementary cycle basis. The optional two-proposal path for complex Hamiltonians allows a zero-real-part intermediate word. The main sampler uses mask popcounts for sector checks, caches diagonal energies and legal hopping lists, and updates the divided difference incrementally for adjacent swaps, pair insertion/deletion, and block rotations. The three preprocessors preserve double precision and retain nonzero coefficients.

The V–t sign experiment uses a separate sampler. Its non-worm updates now apply a single proposal with a saved reference weight. The unwrapped-S filter remains opt-in. The optional worm kernel was outside the scope of the repair.

## Reproduction

From the repository root, with a C++17 compiler and Python with NumPy:

```powershell
python validation/run_sampler_checks.py --compiler g++ --out validation-work --jobs 4
python validation/run_sampler_checks.py --compiler g++ --out validation-frequencies --cases cycle --qmax 5 --configuration-check
python validation/run_sampler_checks.py --compiler g++ --out validation-rings --sign-fork --samples 20000 --warmup 10000 --spacing 5
python validation/run_sampler_checks.py --compiler g++ --out validation-control --cases lih be --define ENABLE_TARGETED_LOOPS=0
python validation/run_sampler_checks.py --compiler g++ --out validation-n2 --cases n2 --samples 50000 --spacing 5
python validation/run_sampler_checks.py --compiler g++ --out validation-n2-cold --cases n2_cold --samples 50000 --warmup 50000 --spacing 5 --qmax 128
```

Each case builds in its own directory and writes an exact reference, the sampled results, and update counters. The dense references are assembled directly from Pauli input and diagonalized in the selected sector. Energy and off-diagonal energy are sign-reweighted. Standard errors use a 50-block jackknife. The validation executable compares each sampled weight with a fresh divided-difference evaluation.

The N2 reference requires SciPy. Its 14,400-dimensional sparse matrix supplies a converged ground-state eigenvalue and a finite-temperature trace estimate from 96 fixed-seed Rademacher probes. Finite-temperature reference errors include stochastic trace uncertainty. Hamiltonians with an edge amplitude that has both a real and an imaginary part are compared on energy and off-diagonal energy. The sign reference uses the absolute-path partition function for real amplitudes and the even-imaginary-edge trace for purely real or purely imaginary amplitudes on each edge.

## Deterministic checks

- The segment test enumerated 14,034 nonidentity transitions through order eight in the independent two-qubit model. Every transition had the same number of forward/reverse cut tuples. To repeat, compile `validation/check_segment.cpp` with the generated case headers from `validation-work/cycle`.
- The order-four configuration frequency test compared 50,000 samples with the independently enumerated weights of all 124 rooted configurations. All 124 appeared. Total variation distance was 0.02066. The sampled energy was −2.18372 ± 0.01294 and the enumerated truncated value was −2.17143.
- The precision probe regenerated the H2-scale constant at full double precision and retained real and imaginary coefficients of order `10^-20` and `10^-21`.
- Microsoft MPI built and ran the H2 model on two ranks. The native-term OTOC driver also built and completed a serial smoke run. The historical OTOC series are archived separately from this sampler validation.

## Molecular mixing control

| Case | Exact sign | Targeted loops disabled, 50,000 samples | Targeted loops enabled, 100,000 samples | Committed targeted proposals |
|---|---:|---:|---:|---:|
| LiH, beta 10, 4/4 | 0.91746 | 0.99908 ± 0.00052 | 0.91364 | 1,003 |
| Be, beta 5, 3/3 | 0.99058 | 1.00000 | 0.99144 | 172 |

These settings use eight updates between samples and a 50,000-update warmup. The control shows that matching energy alone can miss poorly sampled negative words. The targeted move improves the sign comparison in both molecular cases. The resulting evidence applies to these settings and sampled timescales.

## Independent comparison matrix

Each dense case used 50,000 samples, seed 1404, 25,000 warmup updates, eight updates per sample and word capacity 128. The beta 2 fields case uses the Hamiltonian defined in the validation script. The largest discrepancy among available exact targets in these 20 cases was 2.63 blocked standard errors. The cold triangle has a small average sign and correspondingly wide energy intervals.

| Case | beta | Exact energy | PMR energy ± SE | Exact sign | PMR sign ± SE |
|---|---:|---:|---:|---:|---:|
| be | 5 | -14.212890 | -14.216202 ± 0.001644 | 0.990581 | 0.993240 ± 0.001612 |
| complex | 1 | -2.239757 | -2.244825 ± 0.073499 | — | 0.316040 ± 0.007404 |
| cycle | 1 | -2.791660 | -2.804980 ± 0.017754 | 1.000000 | 1.000000 |
| h2 | 10 | -1.132953 | -1.133412 ± 0.000631 | 1.000000 | 1.000000 |
| lih | 10 | -7.790394 | -7.795669 ± 0.002010 | 0.917459 | 0.929960 ± 0.009840 |
| phase | 1 | -2.055244 | -2.063738 ± 0.023831 | 0.916293 | 0.910080 ± 0.004866 |
| projected | 2 | 0.119203 | 0.119020 ± 0.002039 | 1.000000 | 1.000000 |
| ring4 | 2 | -3.340070 | -3.314185 ± 0.017840 | 1.000000 | 1.000000 |
| triangle | 1 | -1.866432 | -1.816645 ± 0.039498 | 0.464887 | 0.468400 ± 0.007359 |
| tv8 | 2 | -5.656244 | -5.697887 ± 0.057319 | 0.843530 | 0.842800 ± 0.017216 |
| fields | 2 | -2.068424 | -2.082352 ± 0.008145 | 1.000000 | 1.000000 |
| h2_cold | 30 | -1.137270 | -1.136808 ± 0.000216 | 1.000000 | 1.000000 |
| h2_full | 10 | -1.128643 | -1.128131 ± 0.001609 | 1.000000 | 1.000000 |
| h2_hot | 1 | -0.615182 | -0.614953 ± 0.002829 | 1.000000 | 1.000000 |
| he | 5 | -2.786376 | -2.786514 ± 0.000594 | 1.000000 | 1.000000 |
| lih_total_cold | 10 | -7.765879 | -7.767221 ± 0.002760 | 0.938158 | 0.947600 ± 0.012584 |
| lih_total_hot | 2 | -7.347622 | -7.358349 ± 0.008578 | 0.998114 | 0.998920 ± 0.000319 |
| ring4_cold | 10 | -3.372281 | -3.370039 ± 0.013527 | 1.000000 | 1.000000 |
| ring4_full | 3 | -3.326211 | -3.332917 ± 0.014694 | 1.000000 | 1.000000 |
| triangle_cold | 3 | -1.997524 | -1.992051 ± 0.647314 | 0.024774 | 0.022120 ± 0.007272 |

The molecular targeted-loop and ring exchange controls are separate from the dense matrix. The ring at beta 2 with reversal, loop exchange, and segment exchange disabled gave energy −3.34712 ± 0.01344 and sign 1. Its exact energy is −3.34007. See [machine-readable results](../validation/results.json) for settings and off-diagonal comparisons.

## V–t filter

The independent audit enumerated legal closed words through order eight with uniform unit hopping and interaction. For every root and energy-node multiset, the signed sum of excluded words was zero. Every retained word was positive within that enumeration. A separate run recorded 20,000 samples per sector at beta 5, with 10,000 warmup updates and five updates per sample. The filter changes the absolute sampling normalization. The sampled sign in this table is therefore the sign of the filtered ensemble.

| Ring length | Occupancy | Enumerated closed words | Vetoed words | Exact energy | PMR energy ± SE | Filtered PMR sign |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 9,366 | 8,000 | -2.561546 | -2.558391 ± 0.015461 | 1.000000 |
| 6 | 2 | 46,215 | 15,984 | -3.366834 | -3.335858 ± 0.032304 | 1.000000 |
| 6 | 4 | 46,215 | 15,984 | -3.366834 | -3.388235 ± 0.026738 | 1.000000 |
| 8 | 2 | 95,612 | 3,840 | -3.348661 | -3.327787 ± 0.033710 | 1.000000 |
| 8 | 6 | 95,612 | 3,840 | -3.348661 | -3.335735 ± 0.036066 | 1.000000 |

These finite-order checks establish cancellation for the enumerated orders and sectors. A proof for arbitrary word length or other Hamiltonians is outside the evidence.

## N2

The independent sparse ground-state calculation gave -107.65282873. At beta 3, the stochastic reference gave energy -106.82112 ± 0.00369 and sign 0.26898 ± 0.00858.

| Seed | Samples | PMR energy ± SE | PMR sign ± SE |
|---:|---:|---:|---:|
| 2203 | 100,000 | -106.876715 ± 0.193213 | 0.310260 ± 0.061353 |
| 3311 | 100,000 | -106.722331 ± 0.379101 | 0.209560 ± 0.061958 |
| 4409 | 100,000 | -106.465642 ± 0.370682 | 0.199600 ± 0.053959 |
| 1404 | 50,000 | -106.684079 ± 0.175827 | 0.385960 ± 0.069220 |

Pooling the three 100,000-sample repeats gives energy -106.717694 ± 0.174326 and sign 0.239807 ± 0.034813. These error estimates use 50 blocks over the combined samples.

At beta 10, the 32-level sums give sign 0.00057265. Bounding the omitted contributions to each partition sum puts the full sign between approximately 0.000563 and 0.00513. The upper bound is loose because the signed trace has a large theoretical tail allowance. The PMR run gave sign 0.030800 ± 0.078435 and energy -107.345980 ± 4.125204. The sign interval spans zero, so this run cannot resolve the small reference sign or establish a converged energy.

### Beta 10 replication

Four independent seeds each recorded 250,000 samples following 100,000 warmup updates, with five updates per sample and word capacity 128.

| Seed | Mean sign | Block SE |
|---:|---:|---:|
| 2203 | -0.012512 | 0.043266 |
| 3311 | 0.019832 | 0.040635 |
| 4409 | 0.017304 | 0.034949 |
| 5519 | -0.108512 | 0.039024 |

The pooled sign was -0.020972. Its 50-block standard error was 0.021333, and the standard error across seed means was 0.030090. The sign remains unresolved at this sample count, so the sign-reweighted energy cannot establish convergence.
