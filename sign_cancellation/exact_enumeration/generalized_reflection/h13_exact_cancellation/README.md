# H13 Exact Cancellation Audit

Research-only audit code. It does not import or modify the production Monte Carlo sampler.

Run the configured system matrix from the repository root:

```powershell
python sign_cancellation/exact_enumeration/generalized_reflection/h13_exact_cancellation/h13_audit.py `
  --max-paths 600000 `
  --benchmark-paths 100000 `
  --out-dir sign_cancellation/exact_enumeration/generalized_reflection/h13_exact_cancellation/results
```

`--max-paths` limits exhaustive pathwise auditing per `(L,Nf,q)` sector. Exact signed-adjacency DP counts are still reported above the cap, but those filter results are explicitly `NOT VERIFIED`. The L=8, Nf=4, q=8 focal state `11110000` is audited separately.

Particle-hole uses the bipartite staggered Fock-space convention `C c_i^dag C^-1 = (-1)^i c_i`. Each proposed symmetry must pass occupation-space, diagonal-energy, and signed-edge checks before it is used as a filter. The performance test generates deterministic legal graph walks; it is not Monte Carlo sampling.

The output folder contains the requested CSV/JSON/Markdown audit tables. Interpret `EXACT_SIGN_FREE` only as the tested finite-sector result; do not extrapolate it to unverified orders or arbitrary q.
