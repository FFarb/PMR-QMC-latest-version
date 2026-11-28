# Pipeline and source reference

## MPI sampler

`mpi/src/prepare.cpp` reads a Pauli-string Hamiltonian and generates PMR tables in `hamiltonian.hpp`. `parameters.hpp` controls compile-time model, measurement, and update settings. `mainQMC.hpp` implements configurations, energies, divided-difference weights, proposal moves, Metropolis acceptance, and measurements. `PMRQMC_mpi.cpp` and `main.cpp` provide parallel runtime coordination and reporting. `divdiff.hpp` implements the exponential divided differences used in the weight calculation.

The Slurm pipeline in `mpi/scripts/` applies parameter overrides, builds the program, runs the selected beta values, and writes rank logs and aggregate summaries. Beta-trajectory plotting and summary conversion are post-processing steps in the same scripts directory.

## Native-term OTOC

`otoc_native_terms/src/otoc_term/pmr_term_otoc.hpp` implements the rooted four-cut OTOC estimator. The drivers accept Hamiltonian generator indices only. Index `a` denotes `D_aP_a`; index `b` denotes `D_bP_b`. Arbitrary Pauli strings and externally supplied operators are not part of this interface. Validation and exact-reference tools are separate from the production driver.

## V–t sign-cancellation research

`sign_cancellation/` contains the spinless-fermion ring sampler, the unwrapped-S central-axis filter, fixed-order walk enumeration, and mirror/pairing analyses. The unwrapped-S implementation and its archived L=4,6,8 results are documented in `sign_cancellation/reports/UNWRAPPED_S_INVARIANT.md`. The archived 100,000-sample data directly covers Nf=2; the code also supports the complementary Nf=L-2 sector, for which a matched run remains outstanding.

Exact enumerations and finite-sector reports describe their tested model, initial states, and word lengths. They do not establish universal sign-free behavior beyond those tested conditions.

## Psi4 chemistry pipeline

`chemistry/pipeline/of_build_molecule.py` reads a molecule YAML and runs Psi4 through OpenFermion-Psi4. It saves one- and two-electron integrals, a geometry-keyed cache, and metadata. `export_fermion_ham.py` writes the second-quantized Hamiltonian; `make_spin_ham.py` applies the Jordan-Wigner mapping and emits Pauli terms for `prepare.cpp`. Metadata records basis, geometry, charge, multiplicity, mapping, integral hashes, spin-orbital ordering, and nuclear-repulsion handling.

The LiH STO-3G neutral-singlet output contains 1,861 fermion terms and 631 Pauli terms, matching the paired reference Hamiltonians term-for-term. The Be STO-3G neutral-singlet atom output contains 450 fermion terms and 156 Pauli terms. The generated molecule artifacts are under `chemistry/generated/`.

## Build and verification status

The native-term OTOC examples for LiH, Be, and the four-site ring were built and run with 100,000 samples; input parameters and output values are listed in `docs/LIVE_EXAMPLES.md`. The MPI executable has not been built in the local Windows environment because an MPI compiler/runtime is unavailable. Cluster builds use the Slurm pipeline in `mpi/scripts/`.
