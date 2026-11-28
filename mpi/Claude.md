# Current Issue: N2 Projected-Sector MPI PMR-QMC Is Not Seed Independent

## Status

The MPI build is not ready for server production trajectory yet.

The target N2 projected-sector FCI energy is:

```text
E_FCI(3/3 sector) = -107.65280469
```

This was independently verified from the generated `mpi_build/src/hamiltonian.hpp` by sparse exact diagonalization of the even/odd sector:

```text
EVEN_SUBLATTICE_TARGET = 3
ODD_SUBLATTICE_TARGET  = 3
sector dimension       = 14400
```

So the bad QMC energies are not due to a wrong Hamiltonian/reference mismatch.

## Required Run Configuration

The intended production configuration is:

```text
Tsteps = 200000
steps = 300000
stepsPerMeasurement = 18
beta trajectory = 1..40, step 1
PARTICLE_NUMBER_TARGET = -1
EVEN_SUBLATTICE_TARGET = 3
ODD_SUBLATTICE_TARGET = 3

ENABLE_TRUE_LOOP_UPDATES = 1
ENABLE_TRUE_LOOP_EXCHANGE = 1
ENABLE_MULTISET_CUT_GLUE = 0
ENABLE_CYCLE_COMPLETION = 1
ENABLE_BLOCK_SWAP = 1
```

The seven intended move classes are:

```text
1. adjacent swap
2. adjacent pair delete
3. adjacent pair insert
4. projected cycle completion
5. true inner-loop reversal
6. true loop segment exchange
7. block swap / trace rotation
```

True loop reversal and true loop exchange are assumed mathematically sector-preserving and accepted with probability 1 when a valid true loop is found.

## Observed Failure

One-rank MPI-driver checks compiled from `mpi_build/src/main.cpp` with Microsoft MPI SDK run, but different seed bases produce different beta 30/40 energies.

Production settings:

```text
Tsteps = 200000
steps = 300000
stepsPerMeasurement = 18
all moves enabled
```

Results:

```text
beta 30:
seed 1000: H = -107.714144 +/- 0.03615
seed 1001: H = -107.639938 +/- 0.01125
seed 1002: H = -107.995209 +/- 0.01075
seed 1003: H = -107.839367 +/- 0.01297

beta 40:
seed 1000: H = -107.681237 +/- 0.01137
seed 1001: H = -107.669176 +/- 0.00850
seed 1002: H = -107.785945 +/- 0.01056
seed 1003: H = -107.626005 +/- 0.00878
```

Seed `1002` is clearly wrong. The run falls far below the exact projected-sector ground energy, so this is sampler/estimator bias, not just ordinary variance.

## Important Failed Hypotheses

### Not MPI Reduction

The failure appears in direct one-rank MPI-driver execution. It is not caused by `MPI_Reduce` or rank aggregation.

Local Windows `mpiexec` cannot launch because Microsoft MPI fails before starting even bundled benchmark executables with OS error 5, but the MPI executable can be run directly as a single-rank MPI process.

### Not The Hamiltonian

Exact sparse diagonalization of `mpi_build/src/hamiltonian.hpp` gives:

```text
E0 = -107.65280469
```

Both pre-operator and post-operator off-diagonal matrix construction gave the same projected spectrum, so the operator convention used for exact comparison is not the source.

### Not Segment Exchange / True Loop Moves Alone

For the bad case `beta=40`, `seed=1002`, disabling true-loop updates did not fix the drift:

```text
ENABLE_TRUE_LOOP_UPDATES = 0
ENABLE_TRUE_LOOP_EXCHANGE = 0
H = -108.10064
```

So true loops and true loop exchange are not the root cause.

### Not Cycle Completion Alone

For `beta=40`, `seed=1002`, disabling cycle completion did not fix it:

```text
ENABLE_CYCLE_COMPLETION = 0
H = -108.03205
```

### Not Block Swap Alone

For `beta=40`, `seed=1002`, disabling block swap did not fix it:

```text
ENABLE_BLOCK_SWAP = 0
H = -107.968252
```

Disabling both cycle completion and block swap also did not fix it:

```text
ENABLE_CYCLE_COMPLETION = 0
ENABLE_BLOCK_SWAP = 0
H = -107.980682
```

Therefore the remaining bug is likely in the base projected-sector chain or estimator path.

### Not Divided-Difference Cache Drift

Projected proposal checks were tested with full `GetWeight()` recomputation instead of incremental `UpdateWeight*()` updates. The bad seed result did not change:

```text
beta 40, seed 1002:
H = -107.785945
```

So stale divided-difference bookkeeping is unlikely to be the primary source.

### Not Random Initial State Alone

A deterministic lowest-diagonal-energy sector initialization was tested and made results worse, producing values near `-108.0` for many seeds. Do not keep this change.

### Not Classical Move Frequency Alone

Increasing sector-preserving classical move probability made the bad seed worse:

```text
beta 40, seed 1002, schedule composite/block/classical = 60/10/30:
H = -108.096702
```

## Changes Already Made In Current Working Tree

These changes are present and should generally be kept unless contradicted by stronger evidence:

1. `configuration_stays_in_target_sector(...)` requires:

```text
all intermediate states stay in target sector
final state equals start state
```

2. Legacy multiset cut-glue is disabled:

```text
ENABLE_MULTISET_CUT_GLUE = 0
```

3. True-loop exchange remains enabled:

```text
ENABLE_TRUE_LOOP_EXCHANGE = 1
```

4. Cycle completion projected candidate selection filters legal projected completions and uses legal forward/reverse candidate counts.

5. The stale `p! / r!` factor was removed from projected cycle completion.

6. Block swap is treated as cyclic trace rotation:

```text
if rotated path is legal:
    accept
    recompute full weight
else:
    reject and restore
```

7. `stepsPerMeasurement = 18`.

8. `mpi_build/src/main.cpp` logs build timestamp and move toggles into summary output.

## Most Likely Remaining Target

Focus on the base projected-sector moves and the standard energy estimator:

```text
adjacent swap
adjacent pair delete
adjacent pair insert
sector-preserving classical state move
measure_H()
```

The bad result persists even when cycle completion, block swap, and true-loop updates are disabled. Therefore the likely issue is one of:

```text
1. pair insert/delete proposal ratio is wrong after sector filtering
2. adjacent swap proposal is not symmetric under projected path filtering
3. sector-preserving classical state move proposal ratio is not symmetric
4. measure_H() estimator is invalid or incomplete for projected path-restricted sampling
5. target-sector filtering changes the ensemble and requires a different proposal correction
```

The strongest suspect is pair insert/delete proposal support under the projected path constraint. The current code proposes insert operators uniformly via `diceNop`, rejects illegal sector transitions, but the reverse delete support may not include the same projected legality factor. This can bias the sampled sequence-length distribution and produce sub-FCI energy estimates.

## Suggested Next Debug Runs

Use beta 40, seed 1002 as the canonical failing case.

First isolate base moves only:

```text
ENABLE_TRUE_LOOP_UPDATES = 0
ENABLE_TRUE_LOOP_EXCHANGE = 0
ENABLE_CYCLE_COMPLETION = 0
ENABLE_BLOCK_SWAP = 0
```

Then test pair moves:

```text
A. swap only + classical
B. pair insert/delete only + classical
C. insert/delete with proposal correction based on legal sector-preserving insert count
D. no classical move, only sequence moves, if initialization is valid
```

For insert/delete correction, compare:

```text
forward insert support = number of operators k such that applying k at insertion point stays in sector
reverse delete support = whether the adjacent identical pair is deletable and resulting path remains legal
```

The current simple `Nop` factor is probably wrong if only a subset of operators are legal at a given insertion position.

## Server Guidance

Do not copy this build to the server as final until the following condition holds:

```text
beta 40, seeds 1000/1001/1002/1003:
all H estimates stay close to -107.653 and do not fall near -107.8 or below
```

The server files that will eventually need updating are:

```text
src/mainQMC.hpp
src/main.cpp
src/parameters.hpp
scripts/submit.slurm
scripts/build.slurm
scripts/submit_params.env
Claude.md
N2_MPI_MOVE_FIX_REPORT.md
```

