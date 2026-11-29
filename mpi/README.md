# mpi_build

MPI + Slurm project using only `.slurm` scripts.

The included `scripts/submit_params.env` is the active example configuration:
- Hamiltonian: `hamiltonians/N2.txt`
- beta trajectory: 1 through 40 by 1
- `steps = 1,000,000`; `Tsteps = 500,000`; 18 updates per measurement
- fixed even/odd populations: 3/3

The Slurm script fallback values are H2, beta 14 and 20,000,000 steps when no parameter file or overrides are provided. All molecular/lattice inputs copied from the benchmark directory are under `hamiltonians/`.

## Scripts

- `scripts/submit.slurm`
  - full pipeline (configure + build + run)
  - creates run folder in `results/<run_tag>/`
  - writes `mpi_stdout.log` and `run.log`
- `scripts/build.slurm`
  - configure + build only
- `scripts/run_test.slurm`
  - run only (expects existing `build/pmr_mpi`)
- `scripts/clean.slurm`
  - reset `build/`, `results/`, `logs/`

All run scripts support env overrides:
- `HAMILTONIAN_PATH` (default `hamiltonians/H2.txt`)
- `BETA_VALUE` (default `14`, build/submit only)
- `BETA_TRAJECTORY` (`OFF`/`ON`, default `OFF`, submit only)
- `BETA_FINAL` (used when `BETA_TRAJECTORY=ON`, submit only)
- `BETA_STEP` (positive step used when `BETA_TRAJECTORY=ON`, submit only)
- `STEPS_VALUE` (default `20000000`, build/submit only)
- `TSTEPS_VALUE` (thermalization updates; default `20000`, build/submit only)
- `STEPS_PER_MEASUREMENT_VALUE` (default `10`, build/submit only)
- `PARTICLE_NUMBER_TARGET_VALUE` (default `-1`; fixed total-particle sector when >= 0)
- `EVEN_SUBLATTICE_TARGET_VALUE` / `ODD_SUBLATTICE_TARGET_VALUE` (fallback `-1/-1`; set together. The supplied N2 preset selects `3/3`.)
- `ENABLE_TARGETED_LOOPS_VALUE` (default `1`; enables reversible three- and four-hop loop proposals)
- `ENABLE_TRUE_LOOP_UPDATES_VALUE` (default `1`)
- `ENABLE_CYCLE_COMPLETION_VALUE` (default `1`)
- `ENABLE_BLOCK_SWAP_VALUE` (default `1`)
- `RESULTS_ROOT` (default `results`)
- `RUN_TAG` (default auto-tag with job id)

## CARC Usage (H2 production run)

Always submit from a valid existing directory (to avoid `getcwd failed`):

```bash
cd /project2/hen_48/Nikita/newupdates/mpi_build
sbatch scripts/submit.slurm
```

`submit.slurm` loads settings from `scripts/submit_params.env` by default. An alternate configuration file is selected with `PARAMS_FILE=<path>`.

Default parameter file contents:

```bash
HAMILTONIAN_PATH=hamiltonians/H2.txt
BETA_VALUE=14
BETA_TRAJECTORY=OFF
BETA_FINAL=20
BETA_STEP=2
STEPS_VALUE=20000000
TSTEPS_VALUE=20000
STEPS_PER_MEASUREMENT_VALUE=10
PARTICLE_NUMBER_TARGET_VALUE=-1
EVEN_SUBLATTICE_TARGET_VALUE=3
ODD_SUBLATTICE_TARGET_VALUE=3
ENABLE_TRUE_LOOP_UPDATES_VALUE=1
ENABLE_CYCLE_COMPLETION_VALUE=1
ENABLE_BLOCK_SWAP_VALUE=1
RESULTS_ROOT=results
RUN_TAG=h2_beta14_20m
```

Optional alternate parameter file example:

```bash
cd /project2/hen_48/Nikita/newupdates/mpi_build
sbatch --export=ALL,PARAMS_FILE=scripts/my_params.env scripts/submit.slurm
```

Build+submit chain (pure Slurm, no extra shell script):

```bash
cd /project2/hen_48/Nikita/newupdates/mpi_build
sbatch --export=ALL,CHAIN_SUBMIT=ON scripts/build.slurm
# or with alternate params file:
sbatch --export=ALL,CHAIN_SUBMIT=ON,PARAMS_FILE=scripts/my_params.env scripts/build.slurm
```

## Where Results Are Saved

For `RUN_TAG=h2_beta14_20m`:
- Slurm stdout/stderr: `logs/submit-<jobid>.out`
- Per-beta MPI stdout: `results/h2_beta14_20m/mpi_stdout_beta_<beta>.log`
- Per-beta run log copy: `results/h2_beta14_20m/run_beta_<beta>.log`
- Per-beta summary copy: `results/h2_beta14_20m/summary_beta_<beta>.txt`
- Per-beta progress copy: `results/h2_beta14_20m/progress_beta_<beta>.txt`
- Final trajectory summary table: `results/h2_beta14_20m/beta_trajectory_summary.txt`
- Final trajectory summary TSV: `results/h2_beta14_20m/beta_trajectory_summary.tsv`

When `BETA_TRAJECTORY=ON`, submit script runs a sequence:
- increasing beta: `BETA_VALUE -> BETA_FINAL` by `+BETA_STEP`
- decreasing beta: `BETA_VALUE -> BETA_FINAL` by `-BETA_STEP`

The final summary table contains one beta per row with:
- standard/derived observables (`mean` and `std`)
- `mean(q)`, `max(q)`
- total CPU time and wall-clock time
- MPI ranks, samples per CPU, total samples

Important:
- `src/main.cpp` appends to `summary.txt` inside each beta run directory.
- `submit.slurm` now extracts the **last completed summary block** per beta.
- For clean trajectories, use a new `RUN_TAG` (or clean old run directories) to avoid resume/data mixing.

By default, `weight_trace*.txt` is disabled. Enable it only for diagnostics by uncommenting:
- `LOG_WEIGHT_TRACE` in `src/parameters.hpp`

Quick check:

```bash
grep -E "Total mean\\(sgn\\(W\\)\\)|Total mean\\(O\\)|Total std.dev.\\(O\\)|Total mean\\(q\\)|Total max\\(q\\)|Wall-clock time" results/h2_beta14_20m/run_beta_14.log
```
