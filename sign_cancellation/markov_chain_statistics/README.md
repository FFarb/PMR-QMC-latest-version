# Markov Chain Path Statistics

This folder contains aggregation scripts for real PMR-QMC Markov-chain samples.

Run a focused PMR-QMC case:

```powershell
python ..\run_experiment.py --config ..\configs\markov_chain_q8_statistics.json
```

Aggregate q <= 8 path statistics from a case output:

```powershell
python markov_chain_q8_statistics.py --case-dir ..\outputs\markov_chain_q8_beta7_100k --max-q 8
```

Outputs are written into the selected case directory:

- `markov_chain_path_statistics_q_le_8.csv`
- `markov_chain_q_summary_q_le_8.csv`
- `markov_chain_path_statistics_q_le_8.html`

Build state traces for sampled paths using the same transition convention as
`build_state_trace` in `src/mainQMC.hpp`:

```powershell
python state_trace_report.py --case-dir ..\outputs\uniform_t_uniform_v_beta2_1m --source counts --max-q 8 --max-rows 2000
```

Outputs:

- `state_traces_counts_q_le_8.csv`
- `state_traces_counts_q_le_8.html`

Use `--source measurements` to trace individual measured samples from
`all_measurements_sorted_by_q.csv`; use `--source counts` to trace unique
sampled `(x0, Sq)` rows from `path_measurement_counts_sorted_by_q.csv`.
`--source unique_paths` is an explicit alias for the same unique `(x0, Sq)`
counted-path input.
Use `--source cyclic_unpaired` to trace rows from
`cyclic_midpoint_top_unpaired_rows.csv`.

Use `--no-html` for full all-q dumps where the browser file would be too large.
