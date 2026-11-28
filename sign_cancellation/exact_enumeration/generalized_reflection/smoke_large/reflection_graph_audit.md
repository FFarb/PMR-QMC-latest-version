# Reflection Graph Audit

Scope labels: `EXACT_FINITE_TEST` means finite graph identities/counts were computed exactly; `OBSERVATION` is descriptive; no generalized sign-free filter is claimed `PROVEN`.

The graph uses occupation masks, nearest-neighbor directed hops, hopping coefficient `-t`, and Jordan-Wigner parity in site order 0..L-1. Reflection `R_a(i)=a-i mod L` is evaluated for every a, covering site- and bond-centered axes.

For each state the companion `reflection_profiles.csv` records all `eta_a`, `chi_a`, fixed-site counts, `p_a`, fixed axes, degree, and dihedral stabilizer size. The identities `sum p_a=C(Nf,2)` and `sum a*p_a=(Nf-1)*sum occupied sites mod L` are asserted for every row.

| L | Nf | states | directed edges | degree histogram | D_L orbit sizes | stabilizer histogram |
|---:|---:|---:|---:|---|---|---|
| 8 | 4 | 70 | 320 | `{2: 8, 4: 36, 6: 24, 8: 2}` | `[2, 4, 8, 8, 8, 8, 16, 16]` | `{1: 32, 2: 32, 4: 4, 8: 2}` |
| 12 | 4 | 495 | 2880 | `{2: 12, 4: 126, 6: 252, 8: 105}` | `[3, 6, 6, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24]` | `{1: 336, 2: 144, 4: 12, 8: 3}` |

## Signed Walks And Sign Geometry

Closed-walk signed and unsigned counts were obtained by exact sparse dynamic programming through q=12; see `exact_walk_counts.csv`. Full operator-path enumeration checked q<=6 for L<=8 and q<=4 for L>=10. Enumerated total closed counts are compared with matrix powers in `path_enumeration_matrix_check.csv`.

For the even-L sectors tested, direct edge-sign products are checked against the closed-path seam-winding parity `(-1)^((Nf-1) winding)`. `winding_sign_mismatches.json` must be empty for this check to pass.

## Particle-Hole

See `particle_hole_report.md` and `particle_hole_exact_checks.csv` for direct graph-edge and reflection-phase checks.

## Interpretation

This graph audit does not prove that any history feature defines a measure-preserving sign-free filter. A reflection character identifies symmetry action; it does not by itself pair path weights. See the bounded hypothesis table and explicit path witnesses in the other reports.
