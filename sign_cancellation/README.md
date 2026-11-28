# Sign Cancellation Experiment

The finite-size invariant that produced average sign 1.0 is documented in [`reports/UNWRAPPED_S_INVARIANT.md`](reports/UNWRAPPED_S_INVARIANT.md), with the 100k run report and metrics copied beside it. Its implementation is `src/mainQMC.hpp::central_filter_rejects`; `run_unwrapped_central_filter_sweep.py --occupancies two_and_holes` enables the two-particle and two-hole sectors.

This folder contains a localized PMR-QMC experiment for sign-cancellation analysis on the spinless fermion `t-V` model on a 4-site ring with `Np = 2`.

## What is here

- `run_experiment.py`
  - Main entrypoint.
  - Generates the 4-site ring Hamiltonian from the selected bond parameters.
  - Builds the copied PMR-QMC sources under `src/`.
  - Runs the Monte Carlo sampler.
  - Saves raw sample CSVs, comparison CSVs, and HTML reports.
- `configs/example_experiment.json`
  - Example configuration covering the three requested mode families.
- `src/`
  - Local copy of the PMR-QMC core used for this experiment only.
  - `experiment_config.hpp` is generated per case.
- `outputs/<case-label>/`
  - Raw run output, sample trace CSV, comparison CSV, and per-case HTML report.
- `reports/`
  - Combined CSV and combined HTML report across all configured cases.
  - `reports/notes/` contains the sign-cancellation analysis notes.
- `exact_enumeration/`
  - Exact closed-walk enumeration for `q = 4, 6, 8` in every 2-particle
    `z` sector on the 4-site ring.
  - Open `exact_enumeration/exact_ring_walks.html` to choose `z` and `q` and
    compare negative and positive `Sq` weights side by side.
  - `path_appearance_statistics.csv` and `.html` summarize how often each
    closed Pauli word appears by `q` up to `q = 8`.
- `markov_chain_statistics/`
  - Aggregates real PMR-QMC Markov-chain samples into q<=8 path-frequency
    tables and browser reports.
- `midpoint_meron_pairing/`
  - Post-processing diagnostic for state-specific midpoint meron pairing using
    sampled PMR-QMC path statistics.

## Hamiltonian parameters

The experiment uses the 4-site ring bonds in this order:

- `b0 = (0,1)`
- `b1 = (1,2)`
- `b2 = (2,3)`
- `b3 = (3,0)` wrap bond

Edit `t_b` and `v_b` in the JSON config:

- `t_b`: hopping amplitudes `[t0, t1, t2, t3]`
- `v_b`: interaction amplitudes `[V0, V1, V2, V3]`

The Hamiltonian is generated automatically into `src/tv_ring_4site.txt` before each build.

## Experiment modes

- `mode1_heterogeneous_t_only`
  - Use bond-dependent `t_b` and uniform `v_b`.
- `mode2_heterogeneous_v_only`
  - Use uniform `t_b` and bond-dependent `v_b`.
- `mode3_heterogeneous_t_and_v`
  - Use both bond-dependent `t_b` and bond-dependent `v_b`.

The mode name is stored in the raw CSV and in the comparison tables.

## How to run

From this folder:

```powershell
python run_experiment.py --config configs/example_experiment.json
```

Requirements:

- `python`
- `g++`

## Outputs

For each case under `outputs/<case-label>/`:

- `experiment_samples.csv`
  - Raw sampled PMR data for `q = 4` and `q = 6` only.
  - Includes sample id, `x0`, operator string, sign, signed weight, absolute weight, wrap-bond use count, mode, and parameter sets.
- `comparison_results.csv`
  - Negative-to-positive matching table.
- `comparison_report.html`
  - HTML version with coloring:
  - `red` for exact cancellation
  - `blue` for almost cancellation
  - no highlight for unmatched negatives
- `raw_output.txt`
  - PMR-QMC stdout.
- `summary.txt`
  - Short extracted run summary.

Combined outputs:

- `reports/combined_comparison_results.csv`
- `reports/combined_report.html`

## Local PMR-QMC hook

The copied PMR-QMC source in `src/mainQMC.hpp` adds only experiment-local behavior:

- logs measured samples with `q in {4,6}`
- writes the operator string in native PMR operator indices
- counts wrap-bond uses from the sampled operator sequence
- enforces the `Np = 2` sector for classical state updates inside this local copy by using particle-conserving swap proposals

These changes are isolated to this experiment folder.
