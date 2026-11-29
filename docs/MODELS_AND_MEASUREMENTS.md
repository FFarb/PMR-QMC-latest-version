# Hamiltonians, parameters, and measurements

## Hamiltonian format

Each input line contains a real coefficient followed by one-based site/Pauli pairs, for example `-0.5 1 X 2 X`. `prepare.cpp` parses the terms and generates arrays in `hamiltonian.hpp`. The PMR decomposition is `H = D_0 + Σ_j D_j P_j`: `D_0` and each `D_j` are diagonal functions of a bitstring; `P_j` is a bit-flip permutation mask. The sampled operator word stores generator indices, and each `D_j` is evaluated on the destination state. The generated header defines system size, generators, coefficients, and allowed transitions.

## Included model families

- Molecular Pauli Hamiltonians include H2, N2, Be, He, LiH, H2O, and C2H4. These files are expanded Hamiltonians; the paired molecular pipeline can regenerate LiH and Be from geometry and basis inputs.
- The eight-site XXZ input uses `-0.5 XX -0.5 YY + 0.25 ZZ` on each adjacent bond, including the periodic wrap bond.
- The four-site periodic Heisenberg ring is in `mpi/hamiltonians/heisenberg_ring_4.txt`.
- Spinless-fermion `t–V` ring tools generate hopping and density interactions on periodic bonds, including `(L-1,0)`. Particle number is fixed by the experiment configuration.
- Triangular and other ZZ+XX inputs use the same Pauli-text parser.

## Main sampler parameters

| Parameter | Meaning |
|---|---|
| `Tsteps` | Thermalization update count. |
| `steps` | Production measurement count. Slurm builds may override it. |
| `stepsPerMeasurement` | Updates between recorded measurements. |
| `beta_default` | Default inverse temperature β. |
| `PARTICLE_NUMBER_TARGET` | Fixed total occupancy; a negative value disables total-number projection. |
| `EVEN_SUBLATTICE_TARGET`, `ODD_SUBLATTICE_TARGET` | Fixed even/odd sublattice populations when enabled. |
| `qmax` | Operator-word capacity and maximum sampled order. |
| `Nbins` | Number of bins used for uncertainty estimates. |
| `ENABLE_LOOP_REVERSAL` | Enables closed-loop reversal. |
| `ENABLE_LOOP_EXCHANGE` | Enables exchange of same-vertex closed loops. |
| `ENABLE_SEGMENT_EXCHANGE` | Enables one distinct-endpoint depth-one segment proposal. |
| `ENABLE_TARGETED_LOOPS` | Enables insertion/removal of three- and four-hop closed loops to improve mixing. |
| `ENABLE_CYCLE_COMPLETION`, `ENABLE_BLOCK_SWAP` | Enables cycle-completion and block-swap proposal families. |
| `LOG_UPDATE_STATS` | Enables per-rank attempted/transformed update counts. |
| `MEASURE_*` | Compile-time switches for standard observables. Energy and its diagonal/off-diagonal components and squares are enabled in the packaged MPI parameters; magnetization switches are available separately. |
| `EXACTLY_REPRODUCIBLE` | Selects deterministic RNG seeding by rank. |
| `ABS_WEIGHTS` | Optional absolute-weight sampling mode. |
| `EXPORT_GREEDY_STATS` | Enables diagnostic path-statistics CSV output. |
| `WORM_UPDATE` | Selects the alternate worm update implementation. |

The ordinary cycle proposal uses gap-free windows. `EXHAUSTIVE_CYCLE_SEARCH` controls its maximum window length. Checkpoint and trace diagnostics are controlled by `SAVE_*`, `RESUME_CALCULATION`, `HURRY_ON_SIGTERM`, `LOG_H_SERIES`, and `LOG_WEIGHT_TRACE` macros in the parameter header.

Slurm environment settings include `HAMILTONIAN_PATH`, `BETA_VALUE`, `BETA_TRAJECTORY`, `BETA_FINAL`, `BETA_STEP`, `STEPS_VALUE`, `TSTEPS_VALUE`, `STEPS_PER_MEASUREMENT_VALUE`, particle and sublattice targets, the three independent update toggles, `LOG_UPDATE_STATS_VALUE`, `RESULTS_ROOT`, and `RUN_TAG`. A beta trajectory runs the configured sequence and writes per-beta outputs plus combined text and TSV summaries.

## Measurement catalog

- `H`, `H²`
- `H_diag`, `H_diag²`
- `H_offdiag`, `H_offdiag²`
- `Z_magnetization`, `Z_magnetization²` when their compile-time switches are enabled
- Average sign, mean and maximum expansion order, timing, and update statistics
- Native-term OTOC `F_ab(t)=⟨A†(t)B†A(t)B⟩β` with `A=D_aP_a`, `B=D_bP_b`; inputs are generator-table indices
- V–t sign/path observables and finite-order walk, mirror-pairing, occupancy-sector, and residual-mass diagnostics in the research scripts

Specific heat and magnetic susceptibility are derived from the corresponding energy and magnetization moments. They are derived quantities rather than separate primitive measurements. The OTOC driver is separate from the MPI measurement loop.
