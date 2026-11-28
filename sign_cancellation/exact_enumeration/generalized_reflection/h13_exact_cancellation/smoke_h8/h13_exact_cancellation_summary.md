# H13 Exact Meron-Cancellation Audit

No production sampler or Monte Carlo run was used. Signed-adjacency DP gives exact original positive/negative totals for every requested sector. Pathwise filter claims are made only for sectors fully streamed; others are `NOT VERIFIED`.

## Verification status

Exact pathwise sectors: 1; NOT VERIFIED pathwise sectors: 5.

## Findings

C1 central-distance filter: 0 pathwise per-x0 sector records. Exact-sign-free records: 0; exact-partial: 0; invalid: 0.
D2 anchor filter: 70 records. Exact-sign-free: 70; exact-partial: 0; invalid: 0.
K half-filling fixed-state audit rows: 16. Exact comparison of hK to the derived Fock character is tabulated in `h13_symmetry_overlap.csv`.

Every validated symmetry candidate has an individual first-conflict audit (`D1_*` rows), including ordinary reflections and half-filling particle-hole compositions. The union rule is diagnostic only: its deletion set is a maximum bipartite matching, not the naive union of all covered paths. C1 applies only to Nf=2 or Nf=L-2.

## Exact versus unverified

`h13_sector_matrix.csv` includes exact signed-DP counts in every requested q sector. A filter row exists only when all paths for that entire (L,Nf,q) sector were enumerated. This is intentional: no incomplete path sample is promoted to exact coverage.

## Weights

`h13_energy_class_balance.csv` groups removed paths by the exact multiset of E/V nodes. Numerical divided-difference deltas are independently evaluated for V/t = 0,1,2,-1 and beta = 1,3,5. A valid cancellation requires zero count balance in every profile, not merely a small total floating-point delta.

## Answers A-G

A. See C1 rows in `h13_filter_coverage.csv`; existing controls establish L4/L6 through q<=10 and L8 through q<=8. This run's exhaustive pathwise rows are listed separately from higher-order NOT VERIFIED sectors.
B. Additional ordinary-reflection cancellations are reported per axis, x0, q in the same coverage table; only fully enumerated sectors are counted.
C-D. CT4/CT6 candidates are used only if the exact signed-edge and diagonal invariance checks pass; their coverage and hK-character comparisons are in the overlap and filter tables.
E. D2 involution validity is in `h13_involution_checks.csv`; exact full-positive residue requires `EXACT_SIGN_FREE` and balanced profiles.
F. Minimal uncovered examples are in `h13_uncovered_negative_paths.json`, including a same-profile positive example when present.
G. On 1000 deterministic legal walks at L=12, feature scans take O(q); measured rates are in `h13_performance_audit.md`.

## Status definitions

`EXACT_SIGN_FREE`: removed energy profiles balance and no negative paths remain. `EXACT_PARTIAL`: balances hold but negatives remain. `INVALID_FILTER`: profile balance or involution checks fail. `NOT VERIFIED`: pathwise exhaustive enumeration exceeded the configured cap.
