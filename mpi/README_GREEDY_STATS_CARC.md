# 8-site 4-particle sign-statistics MPI experiment

This folder is self-contained for the CARC run. Upload the whole
`sign_expirement` directory.

## What this build does

Normal MPI output is preserved, but this copy has an opt-in flag:

```cpp
#define EXPORT_GREEDY_STATS 0
```

The Slurm experiment submitter enables it with:

```bash
EXPORT_GREEDY_STATS_VALUE=1
```

Each MPI rank writes compact aggregated shards:

```text
greedy_path_counts_rank_*.csv
```

These are merged into:

```text
path_measurement_counts_sorted_by_q.csv
```

which is the input needed for the cyclic/independent midpoint greedy
post-processing diagnostics.

## Submit the statistics run

From inside this folder on CARC:

```bash
sbatch scripts/submit_greedy_stats_8site4p_beta6.slurm
```

Defaults:

```text
Hamiltonian: hamiltonians/tv_ring_8site_uniform.txt
beta: 6
sector: 8-site, 4 particles
steps: 5,000,000 per rank
stepsPerMeasurement: 5
default ranks: 32
```

Submit-time size and wall-time overrides use:

```bash
sbatch --export=ALL,STEPS_VALUE=20000000,GREEDY_NTASKS=64,GREEDY_TIME=48:00:00 scripts/submit_greedy_stats_8site4p_beta6.slurm
```

The submitter itself launches the real MPI job using `sbatch scripts/submit.slurm`.
It does not run the MPI job through `bash`.

## Find the output directory

For the default 5M run, the merged run directory should be:

```text
results/8site_4p_beta6_greedy_stats_5000000/beta_6/tv_ring_8site_uniform
```

The first path component matches the configured `RUN_TAG`.

## Merge MPI rank shards

After the MPI job finishes:

```bash
sbatch --export=ALL,RUN_DIR=results/8site_4p_beta6_greedy_stats_5000000/beta_6/tv_ring_8site_uniform scripts/merge_greedy_stats.slurm
```

This writes:

```text
results/.../path_measurement_counts_sorted_by_q.csv
results/.../greedy_stats_merge_summary.txt
```

Download `path_measurement_counts_sorted_by_q.csv` for the existing local
post-processing scripts.

## Quick small test

Before a large run:

```bash
sbatch --export=ALL,STEPS_VALUE=100000,GREEDY_NTASKS=2,GREEDY_TIME=00:30:00 scripts/submit_greedy_stats_8site4p_beta6.slurm
```

Then merge the resulting run directory and check that
`greedy_stats_merge_summary.txt` has a nonzero `unique_rows` and sensible
`raw_sign`.
