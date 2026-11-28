# H13 Feature-Update Performance Audit

This benchmark generates legal random walks from the exact graph with a fixed seed; it is not PMR-QMC sampling and performs no energy/Monte Carlo measurement. State symmetry masks and characters are precomputed. The central and anchor predicates scan each trace once.

- L=12, Nf=2, walks=1000, edges/walk=64
- Valid anchor symmetries=6
- Anchor scan: 0.0039s, 256581 walks/s
- Central distance scan: 0.0287s, 34895 walks/s
- Asymptotic path check: O(q); state lookup is O(1) with precomputed bit masks.
- Memory: O(number_of_occupation_states × number_of_candidate_symmetries), independent of q, plus O(q) trace for edits/reconstruction.
