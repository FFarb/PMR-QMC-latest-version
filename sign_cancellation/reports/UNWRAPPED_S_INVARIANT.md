# Unwrapped-S central-axis invariant

The V–t ring sampler implements a distance-based exclusion filter in `src/mainQMC.hpp::central_filter_rejects`. The sweep driver is `run_unwrapped_central_filter_sweep.py`. Candidate configurations are checked before their PMR weight is accepted into the Markov chain.

## State-space coordinate

For two particles at ring sites `i,j`, lift their circular positions to the integer coordinate

`S = i + j`.

Each allowed nearest-neighbour hop changes `S` by exactly `+1` or `-1`. The filter tracks the running extrema `S_min` and `S_max`; this interval records the unwrapped distance travelled on the covering line instead of collapsing states modulo the ring circumference. A central-axis state has antipodal particles at sites `j` and `j+L/2`, with axis residue `C = 2j (mod L)`.

Before the first central-axis state is seen, the filter rejects if that axis residue already lies within the previously swept interval `[S_min,S_max]`. After the first axis is identified, it rejects any later step with `S mod L = C`. The extrema are updated after these checks. A starting configuration on the central axis is rejected. Retaining the unwrapped interval distinguishes path branches that share a state after coordinates are reduced modulo `L`.

The sampler applies the rule to `Nf=2` and `Nf=L-2`. In the latter sector, the two holes (`~occupation`) are the tracked objects. A nearest-neighbour hop toggles the same pair of bits in particle and hole coordinates, so the unwrapped coordinate and axis test retain the same definition. The archived 100,000-sample sweep tested `Nf=2`. Independent complementary-sector checks are recorded in [Sampler validation](../../docs/SAMPLER_VALIDATION.md).

## Observed 100,000-sample result

Uniform periodic spinless-fermion ring, `t_i=V_i=1`, 10,000 thermalization updates, 100,000 measurements per run. For all tested `Nf=2` cases below, the block estimate was exactly `1.000000 ± 0`:

| L | beta 1 | beta 3 | beta 5 | beta 7 |
|---:|---:|---:|---:|---:|
| 4 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 6 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 8 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |

The run also reported energies consistent with independent exact-diagonalization values within the listed jackknife errors. The summary and machine-readable metrics are [`unwrapped_S_filter_100k_report.md`](unwrapped_S_filter_100k_report.md) and [`unwrapped_S_filter_100k_metrics.csv`](unwrapped_S_filter_100k_metrics.csv); run settings are in [`unwrapped_S_filter_100k_config.json`](unwrapped_S_filter_100k_config.json). Raw sample traces are not included.

## Reproduce or extend

From `sign_cancellation/`, run the existing sweep driver. For both particle and hole sectors use:

```powershell
python run_unwrapped_central_filter_sweep.py --occupancies two_and_holes
```

The default (`--occupancies two`) reproduces the historical `Nf=2` sweep. The extended flag runs `Nf=2` and `Nf=L−2`; results are written to the chosen output directory. `L=4` makes the two sectors identical.

The result is a finite-size constrained-sampler measurement. It does not establish a universal sign-free transformation for other fillings, models, or word lengths.
