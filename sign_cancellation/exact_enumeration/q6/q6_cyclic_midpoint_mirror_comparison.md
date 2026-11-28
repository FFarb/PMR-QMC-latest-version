# q=6 Cyclic-Midpoint Mirrors vs Meron Pairing

## Method
For every negative q=6 `(x0, sq)`, rotate `sq` through all six cuts, split each rotation 3+3 as `P|Q`, then try exact mirror words `P+reverse(P)` and `reverse(Q)+Q`. A candidate counts only if the exact inventory contains a positive word at the same `x0` with the same absolute weight. The comparison uses maximum-cardinality one-to-one matching.

This differs from cyclic-midpoint signature inventory: here each candidate is an explicit q=6 word, not a pooled count family.

## Results
- Negative state configurations: 384
- Positive state configurations: 640
- Existing meron candidate edges: 2176
- Valid cyclic-midpoint mirror edges: 2112
- New source-to-positive edges added by midpoint mirrors: 1600
- Positive words reachable by meron candidates: 272
- Positive words reachable by midpoint mirrors: 128
- Overlap of reachable positive words: 96
- Distinct positive words reachable by the union: 304
- Maximum one-to-one matches, meron only: 264/384
- Maximum one-to-one matches, midpoint mirrors only: 128/384
- Maximum one-to-one matches, union: 296/384
- Increment from adding midpoint mirror edges to meron graph: 32
- Negatives left unmatched by union: 88; unmatched sources with no candidate edge: 0
- At x0=0101, exact positive 001221 assignment changes from `003021` to `001203` after adding midpoint mirrors
- Cyclic-midpoint family-inventory fully paired rows: 352/384; unpaired rows: 32

## Interpretation
The family-inventory fully-paired row count is mass-capacity based and must not be read as a one-to-one path matching count. The direct-word matching counts above are comparable to the exact meron one-to-one matching. Any midpoint mirror candidate absent from the exact positive inventory is listed as rejected; absent means it is zero, not closed, or not present as a positive same-state word under this exact enumeration.

## Files
- `q6_cyclic_midpoint_mirror_edges.csv`: valid exact midpoint mirror edges and cuts
- `q6_cyclic_midpoint_mirror_rejected_candidates.csv`: generated mirrors missing from exact positive inventory
- `q6_cyclic_midpoint_mirror_assignments.csv`: selected maximum one-to-one assignments for each mode
- `q6_cyclic_midpoint_mirror_unmatched_negatives.csv`: sources still unmatched after combining both candidate families
