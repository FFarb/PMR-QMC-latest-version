# Minimal Memory Report

## Exact sign memory

For a fixed even ring and the hopping graph implemented here, the sign of a closed even-Nf path is determined by the parity of its net seam winding. An append update needs only one parity bit (toggle on each seam hop); the occupation state is already required by the Markov chain. This determines sign, not whether a path has a sign-reversing partner.

## Candidate reflection memory

The H1-H8 comparisons are path-history signatures, not proofs of filter sufficiency. `invariant_hypothesis_matrix.csv` counts mixed-sign signature buckets; `minimal_counterexamples.json` gives the shortest stored positive/negative traces for each collision.

No candidate in this module is accepted as sufficient memory for (a) a sign-free admissibility filter or (b) an involutive meron pairing unless exact signed-sum preservation and a bijection are separately established. The existing Nf=2 central unwrapped-S rule is a sector-specific empirical/exact-finite reference, not a derived general rule for Nf=4,6,... .

## Current conclusion

There is a proven O(1) sign-parity update for the sign observable, but no generalized sign-free invariant is established by these tests. Minimum additional memory for an involution remains open; sign memory and pairing memory must not be conflated.
