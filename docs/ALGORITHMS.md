# PMR-QMC sampler and algorithms

## Configuration and trace

The Hamiltonian is represented as

`H = D_0 + Σ_j D_j P_j`,

where `D_j` is diagonal in the computational basis and `P_j` is a permutation operator. A Monte Carlo configuration is `(z_0,q,S)`: root bitstring `z_0`, word length `q`, and ordered generator indices `S[0:q)`. Applying the word generates `z[r+1] = P_{S[r]} z[r]`. A valid trace closes at `z[q]=z[0]`.

The diagonal factor for a generator is evaluated on its destination state, `D_{S[r]}(z[r+1])`; their product is `currD`. `GetEnergies()` reconstructs diagonal energies along the trace. `GetWeight()` evaluates the order-q exponential divided difference on the scaled energy nodes `-β E[r]`, multiplies by `(-β)^q/q!` and `Re(currD)`, and returns the signed PMR configuration weight. Metropolis acceptance uses the absolute weight ratio; measurement estimates retain the weight sign and divide signed observable sums by the mean sign.

For Hamiltonian evaluation cost `C_H`, trace reconstruction costs `O(q C_H)` and stores `O(qN)` state bits. The divided-difference recurrence is `O(q²)` in the ordinary path, so a full weight refresh is `O(q C_H + q²)`. Scaling-bound recovery may trigger additional rebuild work.

## Update scheduler

The ordinary scheduler reserves 80% of attempts for word proposals. It selects uniformly among enabled moves: adjacent swap, pair delete, pair insert, cycle completion, loop reversal, loop exchange, segment exchange, and targeted loop insertion/removal. The next 10% of attempts go to block rotation when enabled and the word has at least two operators. Remaining attempts go to classical root moves. Each proposal retains the old weight as the Metropolis denominator and restores the old configuration on rejection.

For Hamiltonians with imaginary hopping coefficients, 10% of word attempts draw two elementary proposals independently and apply one Metropolis decision to the resulting word. The forward/reverse ratios multiply, and the reverse route visits the intermediate word in the opposite order. This allows a transition through an intermediate word with zero real-part weight. A configured sector applies to every visited vertex of each proposed trace.

Cycle completion draws a contiguous window of distinct generators and replaces it by a uniformly shuffled complement from a uniformly selected fundamental cycle containing the window. Let the original and proposed word lengths be `q,q'`, and the removed and inserted window lengths be `r,p`. With `R(q)=min(q,rmax)+1` possible window lengths and `n_f,n_r` matching cycles, the reverse/forward probability ratio is `R(q)/R(q') × n_f/n_r × p!/r!`. The number of cut positions is identical in both directions.

The targeted move selects a length of three or four and a cut. Insertion walks through legal nonzero hops without repeating a generator, with the last hop constrained to return to the cut state. Removal evaluates the insertion probability of the selected word by replaying that same rule. For an insertion the Hastings factor is the product of the available choices at each step. Removal uses its reciprocal.

The independent compile-time switches are `ENABLE_LOOP_REVERSAL`, `ENABLE_LOOP_EXCHANGE`, and `ENABLE_SEGMENT_EXCHANGE`. `LOG_UPDATE_STATS` enables per-rank move statistics. Slurm variables with the corresponding `_VALUE` suffix configure cluster builds.

## Loop reversal

Choose trace indices `a<b` such that `b-a≥2` and `z[a]=z[b]`. The subword is a closed loop. Replace it by its reverse with each generator inverted. The proposal is symmetric and preserves the energy-node multiset. For complex hopping, conjugating one subloop can change the real part of the full amplitude. The sampler therefore evaluates a candidate weight and applies Metropolis acceptance.

## Same-vertex loop exchange

Choose `i<j<k`, with both spans at least two, and require `z[i]=z[j]=z[k]`. The words `A=S[i:j]` and `B=S[j:k]` are closed loops at the same vertex. Exchange their order:

`S1 · A · B · S5  →  S1 · B · A · S5`.

The move preserves closure and the multiset of visited energy nodes; its absolute-weight ratio is one. Loops may revisit or share other vertices. Candidate selection checks one sampled index triple, then rewrites the word and refreshes weight in `O(q C_H + q²)`.

## Distinct-endpoint depth-one segment exchange

`propose_segment_exchange()` draws four distinct trace indices uniformly. It exchanges the outer segments at a `u,v,u,v` pattern. At a `u,v,v,u` pattern, it also reverses and inverts both outer segments. In either case, the middle connector stays in place between them. Distinct endpoint states `u≠v` are required. The inverse uses the same outer cuts with the inner cuts shifted to match the exchanged lengths. This pairs cut tuples with equal probability and yields a Hastings factor of one. Trace construction and the cut proposal take linear time in word length before the weight refresh.

## Weight and update statistics

`LOG_UPDATE_STATS=1` writes `update_log_<rank>.txt` with attempt counts and committed proposals. Two-proposal attempts have a separate counter.

## Measurements and OTOC

After thermalization, the sampler performs `stepsPerMeasurement` updates before each measurement. `measure()` refreshes the weight, computes its sign, evaluates enabled observables, and accumulates sign-weighted values into bins. The final estimate is the signed observable sum divided by the signed-weight sum; uncertainty is estimated from bins.

OTOC is computed by the separate native-term driver. Its inputs are Hamiltonian term indices `a,b`, interpreted only as `A=D_aP_a` and `B=D_bP_b`. The driver validates each index and Hermiticity and evaluates the rooted four-cut estimator on a sampled closed PMR trace. Arbitrary Pauli strings and user-supplied operators are not accepted.

## V–t ring sign invariant

For the uniform periodic spinless-fermion `t–V` ring, the sign experiment includes the unwrapped-S central-axis filter. It tracks the summed positions of two particles on the covering line and maintains the swept interval `[S_min,S_max]`; the filter rejects central-axis path recrossings that collapse distinct winding branches when states are viewed modulo `L`. For `Nf=L-2`, the same coordinate is formed from the two holes. The archived 100,000-sample results directly test `Nf=2` for `L=4,6,8` and β=1,3,5,7, with measured average sign 1.000000. Complementary-sector runs are configurable but not included in that archive. See `sign_cancellation/reports/UNWRAPPED_S_INVARIANT.md` for the precise predicate and evidence.
