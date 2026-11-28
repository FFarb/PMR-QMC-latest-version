# Meron Path Classes

`OBSERVATION`: exact signed path counts and bounded explicit traces are generated without changing the sampler. `EXACT_FINITE_TEST`: signed/unsigned closed-walk counts are cross-checked against graph powers; explicit path enumeration is bounded as described in the report.

For even Nf on an even ring, the edge signs reduce on a closed walk to seam-winding parity. This is a sign diagnostic/updateable parity, not a sign-free filter. For uniform t-V, paths with the same `(x0,q,diagonal-energy-multiset)` have equal absolute PMR weight because the hopping magnitudes agree and the divided difference is symmetric in its energy nodes. `same_diagonal_multiset_path_classes.csv` lists these exact finite classes; `meron_path_class_summary.csv` reports the maximum number of one-to-one cancellations possible within these classes.

An opposite-sign path in one such class establishes an exact equal-weight cancellation opportunity, but not a canonical involution. The oracle's `max_exact_pairs` is an upper bound on pairing inside these classes; any globally deployable algorithm still needs a deterministic reversible selector and exact weight-preserving proof.

No local segment transformation is promoted as an involution here. A local transformation must preserve endpoints and the complete energy multiset and admit a canonical inverse, not merely flip the sign.
