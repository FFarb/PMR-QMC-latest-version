# PMR-QMC sampler and algorithms

## Configuration and trace

The Hamiltonian is represented as

`H = D_0 + Σ_j D_j P_j`,

where `D_j` is diagonal in the computational basis and `P_j` is a permutation operator. A Monte Carlo configuration is `(z_0,q,S)`: root bitstring `z_0`, word length `q`, and ordered generator indices `S[0:q)`. Applying the word generates `z[r+1] = P_{S[r]} z[r]`. A valid trace closes at `z[q]=z[0]`.

The diagonal factor for a generator is evaluated on its destination state, `D_{S[r]}(z[r+1])`; their product is `currD`. `GetEnergies()` reconstructs diagonal energies along the trace. `GetWeight()` evaluates the order-q exponential divided difference on the scaled energy nodes `-β E[r]`, multiplies by `(-β)^q/q!` and `Re(currD)`, and returns the signed PMR configuration weight. Metropolis acceptance uses the absolute weight ratio; measurement estimates retain the weight sign and divide signed observable sums by the mean sign.

For Hamiltonian evaluation cost `C_H`, trace reconstruction costs `O(q C_H)` and stores `O(qN)` state bits. The divided-difference recurrence is `O(q²)` in the ordinary path, so a full weight refresh is `O(q C_H + q²)`. Scaling-bound recovery may trigger additional rebuild work.

## Update scheduler

The ordinary scheduler selects a composite update with probability 0.8, block swap with probability 0.1, and classical spin move with probability 0.1. The composite chain selects among enabled elementary moves: adjacent swap, pair delete, pair insert, optional cycle completion, loop reversal, loop exchange, and depth-one segment exchange. Each enabled elementary move occupies one scheduler slot; toggles therefore change its selection probability. The chain saves the original word and cycle metadata, accumulates proposal factors, and applies a final Metropolis decision. Rejection restores the original state.

The independent compile-time switches are `ENABLE_LOOP_REVERSAL`, `ENABLE_LOOP_EXCHANGE`, and `ENABLE_SEGMENT_EXCHANGE`. `LOG_UPDATE_STATS` enables per-rank move statistics. Slurm variables with the corresponding `_VALUE` suffix configure cluster builds.

## Loop reversal

Choose trace indices `a<b` such that `b-a≥2` and `z[a]=z[b]`. The subword is a closed loop. Replace `S = S1 · loop · S3` by `S' = S1 · reverse(inverse(loop)) · S3`. The transformation preserves endpoints and closure. For the Hermitian PMR terms used by this code, it reverses the intermediate path and energy nodes and has unit absolute-weight ratio. Sector checks still apply. After trace-cache construction, selecting/checking a pair is constant time; rewriting and refreshing the weight is `O(q C_H + q²)`.

## Same-vertex loop exchange

Choose `i<j<k`, with both spans at least two, and require `z[i]=z[j]=z[k]`. The words `A=S[i:j]` and `B=S[j:k]` are closed loops at the same vertex. Exchange their order:

`S1 · A · B · S5  →  S1 · B · A · S5`.

The move preserves closure and the multiset of visited energy nodes; its absolute-weight ratio is one. Loops may revisit or share other vertices. Candidate selection checks one sampled index triple, then rewrites the word and refreshes weight in `O(q C_H + q²)`.

## Distinct-endpoint depth-one segment exchange

The segment proposal uses repeated vertices with pattern `u,v,u,v`. Its two exchanged outer pieces both connect `u→v`; the intervening connector returns `v→u`. This is distinct from loop exchange, whose subwords are both `u→u`. The candidate family also includes inverse and degenerate-inverse forms.

`general_cut_glue_step()` builds the valid anchors and candidates, applies one candidate, and verifies that the reverse candidate exists. Its Hastings factor is the ratio of reverse to forward proposal probability:

`q_reverse/q_forward = (m_reverse A_forward C_forward)/(m_forward A_reverse C_reverse)`,

where `A` is the number of valid anchors, `C` the number of candidates at the selected anchor, and `m` the multiplicity of the selected transformation. The scheduler multiplies this factor into the composite proposal factor before the final Metropolis test. Exactly one segment proposal is made per selected move; there is no multicut chain. Candidate generation and reverse counting are `O(q²)` in the current implementation, followed by an `O(q C_H + q²)` weight refresh.

## Weight and update statistics

`LOG_UPDATE_STATS=1` writes `update_log_<rank>.txt` with per-move proposal and transformation counts, loop-class diagnostics, and weight-consistency data. “Accepted” for elementary moves records a successful transformation inside the composite chain; the final composite Metropolis decision determines whether the entire chain is committed.

## Measurements and OTOC

After thermalization, the sampler performs `stepsPerMeasurement` updates before each measurement. `measure()` refreshes the weight, computes its sign, evaluates enabled observables, and accumulates sign-weighted values into bins. The final estimate is the signed observable sum divided by the signed-weight sum; uncertainty is estimated from bins.

OTOC is computed by the separate native-term driver. Its inputs are Hamiltonian term indices `a,b`, interpreted only as `A=D_aP_a` and `B=D_bP_b`. The driver validates each index and Hermiticity and evaluates the rooted four-cut estimator on a sampled closed PMR trace. Arbitrary Pauli strings and user-supplied operators are not accepted.

## V–t ring sign invariant

For the uniform periodic spinless-fermion `t–V` ring, the sign experiment includes the unwrapped-S central-axis filter. It tracks the summed positions of two particles on the covering line and maintains the swept interval `[S_min,S_max]`; the filter rejects central-axis path recrossings that collapse distinct winding branches when states are viewed modulo `L`. For `Nf=L-2`, the same coordinate is formed from the two holes. The archived 100,000-sample results directly test `Nf=2` for `L=4,6,8` and β=1,3,5,7, with measured average sign 1.000000. Complementary-sector runs are configurable but not included in that archive. See `sign_cancellation/reports/UNWRAPPED_S_INVARIANT.md` for the precise predicate and evidence.
