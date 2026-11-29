# Changelog

## 0.0.1 — Sampler correctness patch

The first numbered patch follows the initial snapshot, [`f4b64f3`](https://github.com/FFarb/PMR-QMC-latest-version/commit/f4b64f3293df9ecf8de0fff06dc37e77835259a6). The line numbers below refer to that snapshot.

| Finding | Original code | Bug and repair |
|---|---|---|
| D1 | `mpi/src/mainQMC.hpp:2464–2477` | Block rotation accepted every legal cut even when changing the duplicated root energy changed the weight. Apply Metropolis acceptance against the saved weight and restore the root and word on rejection. |
| D2 | `mpi/src/mainQMC.hpp:1425–1440,2375–2408` | Cycle completion sorted the outgoing complement and appended the gaps. Some positive-probability proposals could never reconstruct the original word in reverse. Use gap-free contiguous windows, shuffle the complement, and account for window lengths, matching cycles, and permutation counts. |
| D3 | `mpi/src/mainQMC.hpp:114–116,656–665` | The projection predicate returned false for every configuration. A requested sector could be violated at intermediate vertices. Enforce configured particle and sublattice targets throughout the trace. |
| D4 | `mpi/src/mainQMC.hpp:996–1029,1107–1122,1205–1222` | Both anchors could generate the same cut tuple, but inverse lookup always used the first cut's anchor. This gave unequal accepted flux between equal-weight words. Draw four cuts uniformly and pair them with an equally probable inverse tuple. |
| D5 | `mpi/src/mainQMC.hpp:1511,1598,2416–2454` | Loop proposals overwrote the original acceptance denominator. For complex hopping, partial loop reversal can change the real weight. Preserve the denominator and apply one acceptance decision. |
| D6 | `mpi/src/prepare.cpp:1026` | Default output precision rounded generated Hamiltonian coefficients. Emit round-trip double precision in all three preprocessors. |
| D7 | `mpi/src/mainQMC.hpp:2267–2448` | The existing move set rarely reached some negative-weight molecular words. Add reversible three- and four-hop loop proposals. LiH and Be controls show improved sign estimates. |
| D9 | `sign_cancellation/src/mainQMC.hpp:1600–1699` | The separate fork already tested block-rotation acceptance, but its legacy non-worm cycle and reorder logic required a separate audit. Use reversible proposals with a saved reference weight and verify the unwrapped-S filter in the two-particle and two-hole sectors. |
| D10 | `mpi/src/mainQMC.hpp:82–89,554–571,1988`, `mpi/src/prepare.cpp:484,527`, `mpi/scripts/submit.slurm:52–57` | Fixed absolute thresholds discarded small coefficients and local sums. The generic Slurm fallback selected the N₂ sector even for other Hamiltonians, and a stale projected scheduler had no caller. Retain nonzero coefficients, remove the absolute clamp, use unrestricted generic defaults, keep 3/3 in the explicit N₂ preset, and remove the unused scheduler. |
| D11 | `mpi/src/mainQMC.hpp:92–105,2295–2306` | Sector checks repeatedly scanned bits and common moves rebuilt the full weight. Use mask popcounts, bounded caches, and incremental divided-difference updates for local moves. |

D8, the optional worm kernel, remains outside this patch.

All 20 dense-reference cases agreed within 2.63 blocked standard errors. All 14,034 enumerated nonidentity segment transitions matched their reverse multiplicities. The N₂ beta-10 repeat collected one million measurements and still could not resolve the average sign. The earlier OTOC outputs remain archived with their original sampler provenance.

- [Historical defect review](docs/COLLABORATOR_DEFECT_REVIEW.md)
- [Independent validation report](docs/SAMPLER_VALIDATION.md)
- [Machine-readable validation results](validation/results.json)
