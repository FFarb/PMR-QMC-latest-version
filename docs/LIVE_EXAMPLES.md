# Reproducible PMR-QMC examples

The CSVs and update counts below are archived from the initial release, before the sampler corrections. The commands rebuild the current sampler. Independent sampler validation is recorded in [Sampler validation](SAMPLER_VALIDATION.md).

Each example builds a Hamiltonian and the native-term OTOC driver, then records 100,000 measurement samples. OTOC inputs are Hamiltonian-table indices for `D_aP_a` and `D_bP_b`. Each output directory contains the complex time-series CSV and, when enabled, the update-count log.

## Execution

PowerShell commands:

```powershell
$gxx = "C:\path\to\g++.exe"
$env:PYTHON_EXE = "C:\path\to\python.exe" # Psi4/OpenFermion environment used by Be
./examples/run_lih.ps1 -Compiler $gxx
./examples/run_ring4.ps1 -Compiler $gxx
./examples/run_beryllium.ps1 -Compiler $gxx
```

The Be script rebuilds the molecular Hamiltonian from `chemistry/pipeline/molecule_Be.yaml`. LiH uses the included generated/reference Hamiltonian. The ring script stages its included four-site Hamiltonian. The common build script writes generated PMR tables to `chemistry/generated/<system>/hamiltonian.hpp`.

## LiH molecule

Neutral singlet, STO-3G; Li at `(0,0,0)` and H at `(0,0,1.595 Å)`. Jordan-Wigner mapping gives 12 spin-orbital qubits, 83 PMR generators, and 75 fundamental cycles. Alpha and beta orbitals are interleaved.

```mermaid
graph LR
  Li((Li)) ---|1.595 Å| H((H))
  JW[12 Jordan-Wigner qubits]
  Li -. orbital mapping .-> JW
```

Run settings: beta 5, seed 1404, 50,000 thermalization updates, 8 updates per sample, 100,000 samples, terms `(0,0)`. The CSV is [`LiH_beta5_D0P0_D0P0.csv`](../chemistry/generated/LiH/otoc/LiH_beta5_D0P0_D0P0.csv). Mean q was 0.42779, maximum q was 6, and average sign was 1. The sampled four-cut estimator was zero at all 15 times; this finite run does not establish that the physical OTOC is zero.

The molecular interaction graph is encoded by the generated Pauli Hamiltonian at `chemistry/generated/LiH/spin_ham.txt`; it is not identical to the Li-H geometry bond graph.

## Four-site periodic Heisenberg ring

Four qubits with bonds `(1,2)`, `(2,3)`, `(3,4)`, `(4,1)`. Each bond contributes `-0.5 X_iX_j - 0.5 Y_iY_j + 0.25 Z_iZ_j`. The PMR Hamiltonian has four generators and one fundamental cycle.

```mermaid
graph TD
  q1 --- q2
  q2 --- q3
  q3 --- q4
  q4 --- q1
```

Run settings: beta 2, seed 404, 50,000 thermalization updates, 8 updates per sample, 100,000 samples, terms `(0,1)`. The CSV is [`ring4_beta2_terms0_1.csv`](../chemistry/generated/FourSiteRing/otoc/ring4_beta2_terms0_1.csv). At `t=0.15`, `F=0.0011181323+0.0016560640i`; at `t=2.10`, `F=716.8323+2778.2934i`. The large late-time magnitude requires independent convergence and estimator-normalization validation before physical interpretation. The update log recorded 22,851 reversals, 3,283 loop exchanges, and 74,383 segment transformations.

## Beryllium atom

Neutral singlet Be atom at `(0,0,0) Å`, STO-3G. The pipeline generated 450 fermion terms and 156 Pauli terms, mapped to 10 spin-orbital qubits from five spatial orbitals with alpha/beta spin. The qubit interaction graph is encoded in `chemistry/generated/Be/spin_ham.txt`.

```mermaid
graph TD
  Be((Be atom))
  JW[10 Jordan-Wigner qubits]
  Be -. five spatial orbitals .-> JW
```

Run settings: beta 5, seed 413, 50,000 thermalization updates, 8 updates per sample, 100,000 samples, terms `(0,0)`. The CSV is [`Be_beta5_D0P0_D0P0.csv`](../chemistry/generated/Be/otoc/Be_beta5_D0P0_D0P0.csv). Mean q was 0.13812, maximum q was 6, and average sign was 1. The sampled four-cut estimator was zero at all 15 times; this finite run does not establish that the physical OTOC is zero.

## Other measurements

The MPI sampler includes `H`, `H²`, diagonal and off-diagonal energy components and their squares, and (when enabled) `Z_magnetization` and its square. Specific heat and magnetic susceptibility are derived from the corresponding moments. Native-term OTOC is computed by a separate driver. The three saved examples focus on the OTOC path; the ring’s large late-time values and the molecular zero estimates remain convergence and estimator-validation questions.
