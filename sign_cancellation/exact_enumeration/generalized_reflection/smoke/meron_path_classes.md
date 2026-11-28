# Meron Path Classes

`OBSERVATION`: exact signed path counts and bounded explicit traces are generated without changing the sampler. `EXACT_FINITE_TEST`: signed/unsigned closed-walk counts are cross-checked against graph powers; explicit path enumeration is bounded as described in the report.

For even Nf on an even ring, the edge signs reduce on a closed walk to seam-winding parity. This is a sign diagnostic/updateable parity, not a sign-free filter: paths of both signs can have the same endpoints, order, and diagonal-energy multiset. `same_diagonal_multiset_path_classes.csv` reports classes with both signs in the enumerated range.

An opposite-sign path in the same `(x0,q,diagonal-energy-multiset)` class establishes a possible equal-weight cancellation opportunity for uniform t-V after summing state-energy contributions, but does not establish a canonical involution. The CSV does not assert that a globally one-to-one matching exists.

No local segment transformation is promoted as an involution here. Constructing one requires a reversible canonical selector and proof that transformed PMR divided-difference weights agree, not merely endpoint and sign agreement.
