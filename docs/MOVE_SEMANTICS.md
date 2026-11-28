# Update move semantics and LiH OTOC

## Independently selected moves

The composite scheduler selects among enabled elementary moves uniformly. Set `ENABLE_LOOP_REVERSAL`, `ENABLE_LOOP_EXCHANGE`, and `ENABLE_SEGMENT_EXCHANGE` independently in `mpi/src/parameters.hpp` or their matching Slurm environment variables. Each enabled move adds one scheduler slot, so its actual selection probability is `1 / active_moves`; this is part of the proposal probability.

Loop reversal selects two trace positions `a<b` with the same vertex and replaces the intervening closed word by its reverse with each generator inverted. It preserves the endpoints and energy-node multiset, so its PMR absolute weight ratio is one. The attempt costs O(1) after cached trace construction; rewriting and refreshing the PMR weight costs O(q C_H + q²), where q is word length and C_H is diagonal-energy evaluation cost.

Loop exchange selects `i<j<k` with all three trace vertices equal and exchanges the two adjacent closed subwords `S[i:j]` and `S[j:k]`. Thus the loops share their root vertex, and their words may otherwise overlap or revisit vertices. It preserves closure and the energy-node multiset; the weight ratio is one. The chosen triple is checked in O(1), followed by O(q C_H + q²) weight refresh.

Depth-one segment exchange uses the separate repeated-vertex construction with distinct endpoints, including `u,v,u,v`. It can therefore exchange two `u→v` pieces around a `v→u` connector, with inverse and degenerate candidate classes handled by the same candidate enumerator. `general_cut_glue_step()` enumerates valid anchors and candidates, applies one transformation, verifies that the exact reverse candidate exists, and returns

`q_reverse/q_forward = (m_reverse A_forward C_forward)/(m_forward A_reverse C_reverse)`

where `A` is the number of valid anchors, `C` the candidate count for the chosen anchor, and `m` the multiplicity of the same transformed candidate. The scheduler multiplies this factor into the composite Hastings factor before its final Metropolis decision. No multi-cut or chained segment proposal is scheduled. Candidate construction/reverse counting is O(q²) in the current implementation; rebuilding the trace and weight is O(q C_H + q²), with O(q) temporary storage.

`LOG_UPDATE_STATS=1` (or the LiH build switch `-LogUpdateStats`) writes attempted/accepted proposal counts and the segment candidate-class counters to `update_log_<rank>.txt`. “Accepted” counts successful elementary transformations in a composite chain; the final composite Metropolis decision still determines whether the full chain state is committed.

## Native-term OTOC contract

The supported OTOC input is exclusively two indices into the Hamiltonian generator table, interpreted as `A=D_aP_a` and `B=D_bP_b`. The LiH scripts accept `-TermA` and `-TermB`, never physical Pauli strings. Both terms are bounds checked and checked for Hermiticity. The estimator consumes a sampled closed PMR trace, uses the rooted four-cut Eq. 44 implementation, and writes 15 times from 0 to 2.10 in steps of 0.15. The CSV records the native indices, beta, sample count, seed, and complex mean. It does not build an ED matrix or accept arbitrary operators.

## LiH verification record

The included smoke route generates the LiH PMR header from the chemistry pipeline, compiles the native-term single-pair driver, then runs `chemistry/run_lih_otoc.ps1`. A beta=5 run with seed 1404, 50,000 thermalization updates, 8 updates/sample and 2,000 samples completed for native terms 0 and 1; it reported mean q=0.4415, max q=4, average sign 1.0. The finite sampled trace did not contain the ordered four-cut pattern for this chosen pair, so its measured values were zero. Treat this as a path/build verification, not evidence of a resolved LiH OTOC signal. Update statistics showed nonzero reversal, loop-exchange, and segment-exchange proposal counts in that run.
