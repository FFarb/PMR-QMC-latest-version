# Update switches and diagnostics

The word scheduler selects among enabled moves uniformly. Each move's selection probability is the reciprocal of the number of enabled slots, conditional on selecting the word scheduler. The acceptance test uses the saved original weight and the proposal's reverse/forward probability ratio.

| Parameter | Proposal |
|---|---|
| `ENABLE_LOOP_REVERSAL` | Reverse a closed subword. |
| `ENABLE_LOOP_EXCHANGE` | Exchange two adjacent closed subwords at the same vertex. |
| `ENABLE_SEGMENT_EXCHANGE` | Exchange or reverse/invert the outer segments at four compatible cuts. |
| `ENABLE_CYCLE_COMPLETION` | Shuffle a cycle complement into the selected contiguous window. |
| `ENABLE_TARGETED_LOOPS` | Insert or remove short closed loops proposed from nonzero local hops. |
| `ENABLE_BLOCK_SWAP` | Rotate a closed word and its root. The root energy changes the weight when it differs at the cut. |

The Slurm scripts expose the same switches with a `_VALUE` suffix. `LOG_UPDATE_STATS=1` records attempts and committed moves in `update_log_<rank>.txt`. The reported counts for the older sampler use its historical logging conventions.

[Sampler algorithms](ALGORITHMS.md) describes the inverse proposals and weight calculation. [Live examples](LIVE_EXAMPLES.md) documents the native-term OTOC interface and archived outputs.
