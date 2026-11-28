# Unwrapped-S Filter PMR-QMC Sweep

Systems: L=4, 6, 8, Nf=2. Betas: 1.0, 3.0, 5.0, 7.0.
Measurements per run: 100,000; thermalization updates per run: 10,000.
Hamiltonian: uniform periodic spinless-fermion ring, t_i=v_i=1.0. No additional q cutoff was set.

| L | beta | sign +/- block SE | <q> | E_QMC +/- jackknife SE | E_QMC builtin | E_ED | delta E | vetoes | wall s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 1.000000 +/- 0 | 1.729 | -2.302633990 +/- 0.0108 | -2.302634710 | -2.319657638 | +0.017024 | 33558 | 11.2 |
| 4 | 3 | 1.000000 +/- 0 | 5.801 | -2.555156162 +/- 0.00653 | -2.555155710 | -2.560357984 | +0.0052018 | 46986 | 8.0 |
| 4 | 5 | 1.000000 +/- 0 | 9.719 | -2.564985293 +/- 0.00558 | -2.564987570 | -2.561545791 | -0.0034395 | 50084 | 12.0 |
| 4 | 7 | 1.000000 +/- 0 | 13.527 | -2.554272672 +/- 0.00556 | -2.554273440 | -2.561552771 | +0.0072801 | 49867 | 20.1 |
| 6 | 1 | 1.000000 +/- 0 | 2.423 | -2.756608092 +/- 0.0185 | -2.756608310 | -2.778174200 | +0.021566 | 7136 | 6.7 |
| 6 | 3 | 1.000000 +/- 0 | 8.874 | -3.353000108 +/- 0.0164 | -3.352999900 | -3.351745092 | -0.001255 | 20915 | 8.5 |
| 6 | 5 | 1.000000 +/- 0 | 14.877 | -3.371841303 +/- 0.0127 | -3.371840910 | -3.366833952 | -0.0050074 | 27942 | 20.2 |
| 6 | 7 | 1.000000 +/- 0 | 20.664 | -3.349075997 +/- 0.0123 | -3.349076140 | -3.367745845 | +0.01867 | 29981 | 26.2 |
| 8 | 1 | 1.000000 +/- 0 | 2.567 | -2.466374218 +/- 0.0187 | -2.466374350 | -2.507545803 | +0.041172 | 829 | 7.0 |
| 8 | 3 | 1.000000 +/- 0 | 10.065 | -3.303491693 +/- 0.019 | -3.303491800 | -3.299248347 | -0.0042433 | 5015 | 11.2 |
| 8 | 5 | 1.000000 +/- 0 | 16.927 | -3.342387880 +/- 0.0166 | -3.342387760 | -3.348661446 | +0.0062736 | 11239 | 20.8 |
| 8 | 7 | 1.000000 +/- 0 | 23.703 | -3.345814377 +/- 0.0185 | -3.345814490 | -3.356530436 | +0.010716 | 16560 | 28.4 |

Energy uses the PMR-QMC sample estimator `sum(sign * H_local) / sum(sign)`. `H_local` is already sampled from the |W|-weighted Markov chain; multiplying by `signed_weight` again would double-weight samples.
The clean snapshot preserves the summary table and machine-readable metrics; raw sample traces and per-case logs are not bundled.
`E_QMC_builtin` independently records the executable's built-in H estimator. Errors use 50 contiguous blocks and may not capture long autocorrelation times.
