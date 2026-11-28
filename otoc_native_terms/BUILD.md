# Build

The generated Hamiltonian header is selected by staging one of
`src/hamiltonians/n2.hpp` or `n4.hpp` as
`src/pmrqmc/hamiltonian.hpp`.  The benchmark script does this automatically.

With MinGW:

```powershell
$env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
g++ -std=c++17 -O2 -Isrc `
  -DTsteps=500000 -Dsteps=1000000 -DstepsPerMeasurement=20 `
  -DPARTICLE_NUMBER_TARGET=-1 -DEVEN_SUBLATTICE_TARGET=-1 -DODD_SUBLATTICE_TARGET=-1 -DNbins=1 `
  src/pmr_term_otoc_benchmark.cpp -o pmr_term_otoc_benchmark.exe
```

`validation_tools/run_term_benchmark.ps1` performs the n=2/n=4 staging,
independent ED generation, PMRQMC runs, CSV comparison, and plot generation.
