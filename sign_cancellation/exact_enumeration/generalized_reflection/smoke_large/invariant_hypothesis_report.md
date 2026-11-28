# Invariant Hypothesis Matrix

Feature signatures are evaluated on closed paths with fixed `(x0,q)`. A mixed-sign bucket is a direct counterexample to the claim that that signature alone determines path sign. It is not a test of signed-sum-preserving filtering or of a pairing involution.

| L | Nf | q cap | ID | mixed-sign buckets | result |
|---:|---:|---:|---|---:|---|
| 8 | 4 | 6 | H1 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H1 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H2 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H2 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H3 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H3 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H4 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H4 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H5 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H5 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H6 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H6 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H7 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H7 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 8 | 4 | 6 | H8 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |
| 12 | 4 | 4 | H8 | 0 | NO COUNTEREXAMPLE IN BOUNDED TEST |

## Feature definitions used

- H1: first fixed-reflection axis and its fermionic phase, plus whether that same axis later appears with opposite phase.
- H2: set of full reflection-character vectors visited.
- H3: set of `p_a` vectors visited.
- H4: set of `p_a mod 2` vectors visited.
- H5: set of full reflection actions `(R_a x, eta_a(x))` visited.
- H6: ordered stabilizer sequence along the trace.
- H7: all ordered pairs of phases on a common reflection axis among fixed-state visits.
- H8: minimum/maximum lifted coordinate and endpoint coordinate modulo L.

Full bounded witnesses, with operator words and state traces, are in `minimal_counterexamples.json`. The finite path caps are in `run_manifest.json`. Zero observed collisions is only a bounded observation, never proof of sufficiency.
