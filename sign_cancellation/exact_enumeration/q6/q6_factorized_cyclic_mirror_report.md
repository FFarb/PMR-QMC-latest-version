# q=6 Factorized Mirrors with Cyclic Shifts

The test starts from the existing state-valid meron/anti-meron factorization candidates. Each full q=6 output word is rotated through all six cyclic shifts; the source `x0` is held fixed. A shifted output is accepted only when exact q=6 enumeration contains it as a positive closed walk with matching absolute weight.

## One-to-one matching
- Factorized meron/anti-meron only: 264/384
- Factorized mirrors plus all cyclic output shifts: 360/384 (change +96)
- Factorized mirrors plus midpoint mirrors: 296/384
- Both extensions together: 368/384
- Additional matches from cyclic shifts on top of midpoint+factorized: +72

## Candidate coverage
- Distinct positive configs reachable before shifts: 272
- Distinct positive configs reachable from shifted factorized mirrors: 432
- New positive configs opened by factorized output shifts: 160
- Distinct positive configs reachable from midpoint mirrors: 128
- Distinct positive configs reachable by the combined graph: 448
- Unmatched negatives after both extensions: 16
- Unmatched negatives with no valid candidate: 0

## Interpretation
Cyclic output shifts test the factorized-mirror endpoint symmetry directly; they do not rotate/re-root the source before factorization. Invalid, zero, nonclosed, wrong-sign, or wrong-weight rotations are excluded by exact same-state positive inventory lookup.

## Outputs
- `q6_factorized_cyclic_mirror_edges.csv`: valid shifted factorized mirror candidates
- `q6_factorized_cyclic_mirror_rejected.csv`: rejected rotations
- `q6_factorized_cyclic_mirror_assignments.csv`: maximum one-to-one assignments for each variant
- `q6_factorized_cyclic_mirror_unmatched.csv`: residual negative sources and their valid alternatives
