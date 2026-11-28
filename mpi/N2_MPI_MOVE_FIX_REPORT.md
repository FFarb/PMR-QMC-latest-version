# N2 MPI PMR-QMC Move Fix Report

## Goal

Make the projected-sector N2 PMR-QMC run stable in MPI with all intended moves enabled:

- true inner-loop reversal enabled
- true loop segment exchange enabled
- cycle completion enabled
- block swap enabled
- legacy multiset cut-glue disabled
- `stepsPerMeasurement = 18`

The projected-sector FCI reference used for validation is approximately:

```text
E_FCI(projected N2 sector) ~= -107.653
```

The target behavior is that beta 30-40 runs do not fall dramatically below this value across MPI ranks / random seeds.

## Symptom

The old MPI beta trajectory could fall into a nonphysical low-energy regime, for example values around:

```text
H ~= -107.9 to -108.0
```

This was not caused by compiler optimization. Rebuilding with different optimization levels did not remove the issue.

The important diagnostic was seed dependence:

- MPI rank 0 uses seed `1000`
- MPI rank 1 uses seed `1001`
- the bad two-rank aggregate was reproduced by running seed `1001` alone

Therefore the issue was in the sampler/move logic, not in MPI reduction.

## Invariants Required For Projected N2

For a sampled configuration `(z, S_q)`, where

```text
S_q = (P_1, P_2, ..., P_q)
```

the path states are

```text
z_0 = z
z_i = P_i z_{i-1},  i = 1..q
```

Projected-sector sampling must satisfy:

```text
z_i in target sector for all i = 0..q
```

and because non-worm PMR samples closed traces:

```text
z_q = z_0
```

The common sector/path guard now enforces both:

```text
configuration_stays_in_target_sector(z, q, S_q)
  = all intermediate z_i are in target sector AND z_q == z_0
```

## True Loop Moves

True inner-loop reversal and true loop exchange are kept as exact symmetry moves.

For a true loop segment `[a,b)`:

```text
z_a = z_b
```

The reversal move transforms

```text
S = A + L + B
```

to

```text
S' = A + reverse_inverse(L) + B
```

For PMR permutation operators here:

```text
P_k^{-1} = P_k
```

so the inverse operator is the same operator.

For true loop exchange, if two adjacent closed-loop segments share the same anchor state:

```text
z_i = z_j = z_k
```

then

```text
S = A + L1 + L2 + B
S' = A + L2 + L1 + B
```

This preserves the path and has acceptance probability:

```text
A = 1
```

These moves were not treated as the source of the bug.

## Block Swap Bug And Fix

Block swap is a cyclic trace rotation. It changes the base state and rotates the operator string.

Before:

```text
z_0 --S[0..m]--> z_{m+1} --S[m+1..q-1]--> z_0
```

After block swap, the new base is:

```text
z'_0 = z_{m+1}
```

and the operator sequence is rotated so the same closed trace is represented from a different starting point.

The old implementation treated this as an ordinary Metropolis proposal with a partial divided-difference energy replacement:

```text
UpdateWeightReplace(E_old, E_new)
A = min(1, |W_new / W_old|)
```

That is wrong for this move. A cyclic trace rotation is a symmetry of the trace representation once the rotated path is legal. It should not bias the chain as an ordinary energy-changing proposal.

Fixed behavior:

```text
if rotated path is sector-valid and closed:
    accept the block swap
    recompute full weight
else:
    reject
```

So the effective acceptance for legal block swaps is:

```text
A_block = 1
```

The full weight is recomputed because the energy ordering along the trace changes:

```text
W(C) = exp[-beta E_0, ..., -beta E_q] * (-beta)^q/q! * Re(D)
```

where `exp[...]` denotes the divided difference of the exponential inputs.

## Cycle Completion Bug And Fix

Cycle completion replaces a subsequence `S` of length `r` by its complement `S'` of length `p` inside a fundamental cycle.

The generic old Hastings factor contained:

```text
w = (n_forward / n_reverse) * (p! / r!) * (N_r(q) / N_p(q'))
```

where:

- `n_forward` = number of cycles available in the old state
- `n_reverse` = number of cycles available in the new state
- `N_r(q)` = number of allowed subsequence-length choices in the old path
- `N_p(q')` = number of allowed subsequence-length choices in the new path

That old factor is not valid after projected-sector filtering because illegal projected candidates must not count as proposal support.

The corrected projected-sector implementation:

1. Builds candidate cycle completions.
2. Filters candidates by the full projected path constraint.
3. Selects uniformly from the legal projected candidates.
4. Computes the reverse legal candidate count from the proposed state.

For projected runs the corrected factor is:

```text
w_projected =
  (# legal forward completions / # legal reverse completions)
  * (N_r(q) / N_p(q'))
```

The stale permutation term was removed:

```text
p! / r!
```

because the projected implementation now builds a concrete deterministic replacement sequence and samples uniformly over legal projected completions rather than over all algebraic permutations.

Final composite acceptance is:

```text
A = min(1, |W_new * R / W_old|)
```

where `R` accumulates proposal-ratio factors from any non-symmetry moves in the composite update.

The same correction was also applied to the older projected helper path
`update_projected_sector_simple()`. The production projected run uses
`update()`, but keeping the helper consistent prevents accidentally compiling
the stale projected cycle/block logic later.

## Segment Exchange Depth

Legacy multiset cut-glue is disabled:

```text
ENABLE_MULTISET_CUT_GLUE = 0
```

The supported segment exchange is the true-loop exchange path only:

```text
ENABLE_TRUE_LOOP_EXCHANGE = 1
```

This is effectively depth-1 segment exchange and has acceptance probability `1` for valid true-loop candidates.

`MULTISET_CUT_GLUE_DEPTH_MAX` is kept at `1` only as a defensive cap if that diagnostic path is ever re-enabled.

## Validation

### Failing Case Before Final Fix

MPI two ranks, beta 40, all moves enabled, 100k steps per rank:

```text
seeds: 1000, 1001
Total mean(H) = -107.816328
```

The bad contribution was reproduced by seed `1001` alone:

```text
seed 1001, non-MPI, all moves enabled
mean(H) = -107.966799
```

### After Final Fix

MPI one rank, beta 40, seed `1001`, all moves enabled, 100k steps:

```text
mean(H) = -107.644385
```

MPI two ranks, beta 40, seeds `1000` and `1001`, all moves enabled, 100k steps per rank:

```text
Total mean(H) = -107.653591
Total std.dev.(H) = 0.00451944559
Total mean(sgn(W)) = 0.997454545
Total mean(q) = 44.370207
```

This is stable against the seed that previously caused the MPI aggregate to fall too low, and it is essentially on the projected FCI reference:

```text
E_FCI ~= -107.653
```

### Windows MPI-SDK Sanity Checks

The MPI source in `mpi_build/src/main.cpp` was also compiled on Windows against
the Microsoft MPI SDK:

```text
g++ -std=c++17 -O3
  -I"C:\Program Files (x86)\Microsoft SDKs\MPI\Include"
  -I"C:\Program Files (x86)\Microsoft SDKs\MPI\Include\x64"
  src/main.cpp
  -L"C:\Program Files (x86)\Microsoft SDKs\MPI\Lib\x64" -lmsmpi
```

`mpiexec` on the local Windows machine fails before launching any executable
with OS error 5, including Microsoft MPI's bundled benchmark executable, so
local multi-rank verification was not possible on Windows. The MPI binary does
run directly as a one-rank MPI job, which exercises the MPI driver and the same
PMR move code.

Production thermalization and production measurement length checks:

```text
Tsteps = 200000
steps = 300000
stepsPerMeasurement = 18
all moves enabled
seed = 1001
```

Results:

```text
beta 30:
  Total mean(H) = -107.639938
  Total std.dev.(H) = 0.0112453907
  Total mean(sgn(W)) = 0.920484848
  Total mean(q) = 32.3347534

beta 40:
  Total mean(H) = -107.669176
  Total std.dev.(H) = 0.00849584336
  Total mean(sgn(W)) = 0.955878788
  Total mean(q) = 45.3130925
```

Both beta 30 and beta 40 are close to the projected FCI reference and do not
show the old catastrophic low-energy drift around `-107.8` to `-108.0`.

## Current N2 MPI Settings

`mpi_build/src/parameters.hpp` now has:

```text
Tsteps = 200000
steps = 300000
stepsPerMeasurement = 18
beta_default = 40
ENABLE_TRUE_LOOP_UPDATES = 1
ENABLE_TRUE_LOOP_EXCHANGE = 1
ENABLE_MULTISET_CUT_GLUE = 0
ENABLE_CYCLE_COMPLETION = 1
ENABLE_BLOCK_SWAP = 1
MULTISET_CUT_GLUE_DEPTH_MAX = 1
```

`mpi_build/scripts/submit_params.env` now has the beta trajectory:

```text
HAMILTONIAN_PATH=hamiltonians/N2.txt
BETA_VALUE=1
BETA_TRAJECTORY=ON
BETA_FINAL=40
BETA_STEP=1
STEPS_VALUE=300000
TSTEPS_VALUE=200000
STEPS_PER_MEASUREMENT_VALUE=18
PARTICLE_NUMBER_TARGET_VALUE=-1
EVEN_SUBLATTICE_TARGET_VALUE=3
ODD_SUBLATTICE_TARGET_VALUE=3
ENABLE_TRUE_LOOP_UPDATES_VALUE=1
ENABLE_TRUE_LOOP_EXCHANGE_VALUE=1
ENABLE_MULTISET_CUT_GLUE_VALUE=0
ENABLE_CYCLE_COMPLETION_VALUE=1
ENABLE_BLOCK_SWAP_VALUE=1
RUN_TAG=N2_beta1_40_true_cycle_block_segment_spm18
```

## Files To Update On Server

Copy these files to the server MPI build:

```text
mpi_build/src/mainQMC.hpp
mpi_build/src/main.cpp
mpi_build/src/parameters.hpp
mpi_build/scripts/submit.slurm
mpi_build/scripts/build.slurm
mpi_build/scripts/submit_params.env
mpi_build/N2_MPI_MOVE_FIX_REPORT.md
```

For the server layout shown in the Slurm log, `HAMILTONIAN_PATH` must be relative to:

```text
/project2/hen_48/Nikita/mpi_build
```

so if N2 is located at:

```text
/project2/hen_48/Nikita/mpi_build/hamiltonians/N2.txt
```

use:

```text
HAMILTONIAN_PATH=hamiltonians/N2.txt
```

For a separate non-MPI build on the server, update these root files as well:

```text
mainQMC.hpp
parameters.hpp
```

## Server Run

From `mpi_build` on the server:

```bash
sbatch scripts/submit.slurm
```

Expected trajectory points are beta `1..40` from:

```text
BETA_VALUE=1
BETA_FINAL=40
BETA_STEP=1
```

For a single beta-40 MPI check before launching the trajectory, set:

```text
BETA_TRAJECTORY=OFF
BETA_VALUE=40
RUN_TAG=N2_beta40_all_moves_spm18_check
```

Then submit:

```bash
sbatch scripts/submit.slurm
```

## Notes

- `mpi_build/src/main.cpp` accepts an optional third argument for debugging the seed base:

```text
./build/pmr_mpi <hamiltonian> <results_dir> <seed_base>
```

Default behavior is unchanged. Without the third argument, deterministic MPI seeds remain:

```text
seed = 1000 + mpi_rank
```

- The Hdiag/Hoffdiag split can look noisy after trace rotations. The validated target metric for this task is total `H`.
