# Generalized Reflection Research Module

Standalone, exact finite-graph diagnostics for periodic spinless-fermion rings. It does not import or modify PMR-QMC sampling or update code.

Run from the repository root in PowerShell:

```powershell
python sign_cancellation/exact_enumeration/generalized_reflection/run_reflection_research.py
```

The default systems are `(L,Nf)=(4,2),(6,2),(6,4),(8,2),(8,4),(8,6),(10,4),(10,6),(12,4),(12,6),(12,8)`. Signed/unsigned closed-walk counts and H8 signature tests use dynamic programming through q=12. Explicit H1-H7 and energy-multiset path comparisons are bounded to q<=10 for L=4, q<=8 for L=6,8 and q<=4 for L>=10; the actual caps are recorded in `results/run_manifest.json`.

Optional focused run:

```powershell
python sign_cancellation/exact_enumeration/generalized_reflection/run_reflection_research.py `
  --systems 4:2,6:2,6:4,8:4 --max-q 12 --path-qmax 6 `
  --out-dir sign_cancellation/exact_enumeration/generalized_reflection/focused_results
```

## Outputs

- `reflection_graph_audit.md`, `reflection_profiles.csv`: graph geometry and all reflection data `R_a`, `eta_a`, `chi_a`, fixed sites, `p_a`, degrees, stabilizers, and D_L orbits.
- `reflection_edge_deltas.csv`: before/after `chi`, `eta`, fixed-axis, fixed-site, and `p_a` profiles for each allowed hopping edge.
- `exact_walk_counts.csv`: per-start positive, negative, signed, and unsigned closed-walk counts by even q from exact dynamic programming.
- `path_enumeration_matrix_check.csv`, `h8_matrix_power_check.csv`: bounded word enumeration and H8-signature dynamic programming versus exact graph-power totals.
- `winding_exact_dp_check.csv`: direct winding-parity versus fermionic-edge-sign check through the requested q.
- `particle_hole_report.md`, `particle_hole_exact_checks.csv`: direct complement-map checks on edge signs, stabilizers, and reflection phases.
- `invariant_hypothesis_report.md`, `invariant_hypothesis_matrix.csv`, `minimal_counterexamples.json`: H1-H7 bounded path collisions and H8 dynamic mixed-sign collisions, with explicit operator words and traces.
- `same_diagonal_multiset_path_classes.csv`, `meron_path_classes.md`: bounded equal-diagonal-multiset positive/negative path classes. These are opportunities, not a proved involution.
- `meron_path_class_summary.csv`: for each tested q, the exact matching capacity inside same-energy-multiset buckets, as an offline oracle upper bound.
- `minimal_memory_report.md`: separation of sign memory from pairing/filter memory.
- `winding_sign_mismatches.json`: must be empty for the tested winding-sign identity.

Labels are deliberately conservative: a bounded collision is a `COUNTEREXAMPLE`; a clean bounded table is only `NO_COUNTEREXAMPLE_IN_BOUNDED_TEST`; exact graph/profile and finite sums are `EXACT_FINITE_TEST`; `PROVEN` is reserved for algebraic identities justified independently of a finite search. No production-QMC result is generated.
