# Chemistry to PMR-QMC

`pipeline/` contains the Psi4/OpenFermion generator and Jordan–Wigner converter. `reference_hamiltonians/LiH/` holds paired fermion and spin references; `generated/LiH/` holds fresh outputs. `lih_otoc/` is the native-term OTOC build staging area.

| File | Role |
|---|---|
| `pipeline/molecule_LiH.yaml` | LiH geometry, basis, charge, spin, mapping, and backend parameters. |
| `pipeline/of_build_molecule.py` | Runs Psi4/OpenFermion, caches integrals, and writes molecular metadata. |
| `pipeline/export_fermion_ham.py` | Exports second-quantized fermion terms. |
| `pipeline/fermion_to_spin.py` | Applies the Jordan–Wigner mapping. |
| `pipeline/make_spin_ham.py` | Formats the Pauli Hamiltonian for PMR `prepare.cpp`. |
| `pipeline/compare_hamiltonians.py` | Compares fresh fermion and Pauli forms with LiH references. |
| `build_lih_otoc.ps1`, `run_lih_otoc.ps1` | Generate a LiH PMR header, build the native-term OTOC, and run a selected term pair. |

## Chemistry pipeline

From `chemistry/generated/LiH`, run the configured Python environment:

```powershell
$py = "C:\path\to\python.exe"
& $py ..\..\pipeline\of_build_molecule.py --config ..\..\pipeline\molecule_LiH.yaml --force
& $py ..\..\pipeline\export_fermion_ham.py --metadata metadata.json --out fermion_ham.txt
& $py ..\..\pipeline\make_spin_ham.py --fermion fermion_ham.txt --out spin_ham.txt --sha spin_ham.sha256
```

Psi4 runs SCF/FCI and saves one- and two-electron integrals. The exporter creates the fermionic operator form; the converter maps it to Pauli strings for `prepare.cpp`. Nuclear repulsion is included in the constant term; spin-orbital ordering is interleaved alpha/beta.

The checked LiH calculation matched references term-for-term: 1,861 fermion terms and 631 Pauli terms, with no missing/extra terms and zero coefficient difference. `prepare.cpp` generates a 12-qubit, 83-generator, 75-cycle header.

## Native-term LiH OTOC

Build with `build_lih_otoc.ps1 -Compiler <path-to-g++.exe> -LogUpdateStats`, then run for example:

```powershell
./run_lih_otoc.ps1 -Samples 2000 -Seed 1404 -Beta 5 -TermA 0 -TermB 1
```

The only accepted OTOC operators are Hamiltonian table terms `D_a P_a` and `D_b P_b`, specified by integer term indices. The run writes a 15-point CSV for times `0, 0.15, ..., 2.10`; update statistics are written to `update_log_0.txt` when enabled.

The 100,000-sample beta=5 example is saved at `generated/LiH/otoc/LiH_beta5_D0P0_D0P0.csv` (seed 1404, 50,000 thermalization updates, 8 updates/sample). For this term pair the sampled estimator is zero at all 15 times; this does not establish that the physical OTOC vanishes. See [`../docs/MOVE_SEMANTICS.md`](../docs/MOVE_SEMANTICS.md) for update definitions and proposal factors.

For 100,000-sample live examples on LiH, Be, and a four-site periodic ring, see [`../docs/LIVE_EXAMPLES.md`](../docs/LIVE_EXAMPLES.md) and the reusable scripts in `../examples/`.
