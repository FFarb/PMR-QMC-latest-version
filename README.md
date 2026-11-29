# PMR-QMC lab version

This repository contains the MPI PMR-QMC sampler, the native-term OTOC estimator, the chemistry-to-Hamiltonian pipeline, and V–t sign-cancellation research tools. OTOC operators are limited to Hamiltonian terms `D_j P_j`, selected by generator-table index.

## Repository map

| Path | Contents |
|---|---|
| `mpi/src/` | Hamiltonian preparation, PMR state and weight calculations, Monte Carlo updates, observables, and MPI runtime. |
| `mpi/hamiltonians/` | Pauli-string Hamiltonian inputs, including molecular models and lattice examples. |
| `mpi/scripts/` | Slurm build, submit, run, cleanup, beta-trajectory, and post-processing scripts. |
| `otoc_native_terms/src/` | PMR-term OTOC estimator and benchmark/single-pair drivers. |
| `chemistry/pipeline/` | Psi4/OpenFermion integral generation, fermion-term export, Jordan–Wigner mapping, and Hamiltonian comparison. |
| `chemistry/generated/` | Generated molecular integrals, Hamiltonians, PMR headers, OTOC data, and run logs. |
| `sign_cancellation/` | V–t ring sampler, unwrapped-S invariant, exact walk enumeration, and sign-pairing analysis. |
| `examples/` | 100,000-sample scripts for LiH, Be, and the four-site ring. |
| `docs/` | Algorithm definitions, measurement catalog, pipeline reference, and example results. |

## Pipeline overview

```mermaid
flowchart TD
  H[Pauli Hamiltonian text] --> P[prepare.cpp]
  P --> T[Generated PMR tables]
  C[parameters.hpp and Slurm settings] --> B[Compile MPI sampler]
  T --> B
  B --> INIT[Initialize closed PMR word]
  INIT --> U[Propose update]
  U --> W[Calculate configuration weight]
  W --> M[Metropolis decision and rollback]
  M --> U
  M --> O[Measure sign-weighted observables]
  O --> R[Bin statistics and run summaries]
  INIT --> S[Sampled closed trace]
  S --> Q[Native-term OTOC: D_aP_a, D_bP_b]
  Q --> QO[Complex OTOC time series]
  G[Molecule geometry and basis] --> PSI[Psi4/OpenFermion]
  PSI --> F[Fermion Hamiltonian]
  F --> JW[Jordan-Wigner mapping]
  JW --> H
```

## Navigation

- [Sampler state, weight, updates, and measurements](docs/ALGORITHMS.md)
- [Hamiltonians, parameters, and observable definitions](docs/MODELS_AND_MEASUREMENTS.md)
- [Source and pipeline inventory](docs/PIPELINES_AND_STATUS.md)
- [Live examples, inputs, and saved results](docs/LIVE_EXAMPLES.md)
- [Unwrapped-S sign invariant and evidence](sign_cancellation/reports/UNWRAPPED_S_INVARIANT.md)
- [Move selection and detailed balance](docs/MOVE_SEMANTICS.md)
- [Independent sampler validation](docs/SAMPLER_VALIDATION.md)

## Build entry points

The MPI sampler is built and launched with the Slurm scripts in `mpi/scripts/`. The molecular OTOC examples use PowerShell scripts in `examples/`; they build the Hamiltonian, compile the native-term driver, and write CSV results and update statistics under `chemistry/generated/<system>/`.

See the path-specific README files for prerequisites and commands. Build artifacts and run outputs are excluded by `.gitignore` where appropriate.
