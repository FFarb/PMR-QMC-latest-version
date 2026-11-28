# q=6: Previous vs Updated Invariant Split

Exact enumeration of state-specific q=6 rows. Path words are shown without source display brackets. Weights are summed over state-specific rows. Positive configurations flagged by an invariant are cancellation-side candidates, not confirmed one-to-one pair assignments. Negative-sign configurations are labeled merons by sign.

## Previous invariant

Previous rule: linked interleaving, or the original nested-loop multiset condition. Positive rows not meeting either are called physical positives here.

| Classification | State-specific rows | Unique words | Signed weight |
|---|---:|---:|---:|
| same_type_nesting | 112 | 40 | +1995.748692982333392 |
| negative_meron | 384 | 192 | -6450.276003154887936 |
| physical_positive | 288 | 132 | +4723.288810304008208 |
| linked | 240 | 84 | +4031.422501971804960 |

## Updated invariant

Updated rule: previous invariant plus nested closed-loop cases where erasing the child leaves four identical outer operators (aaaa). Added-nesting rows are separated below.

| Classification | State-specific rows | Unique words | Signed weight |
|---|---:|---:|---:|
| same_type_nesting_old | 112 | 40 | +1995.748692982333392 |
| negative_meron_unmatched | 384 | 192 | -6450.276003154887936 |
| same_type_nesting_added_aaaa | 96 | 36 | +1498.150808726564240 |
| physical_positive | 192 | 96 | +3225.138001577443968 |
| linked | 240 | 84 | +4031.422501971804960 |

## Reading the split

- Physical positive: positive row not flagged by the corresponding structural invariant.
- Candidate cancellation-side positive: positive row flagged by link or nesting. This does not prove a negative partner was selected.
- Meron: negative-sign row.
- Negative meron unmatched: negative row not classified by these positive structural rules; inspect its exact row in the CSV.

Row-level classifications for all 1024 configurations are in `q6_previous_vs_current_invariant.csv`.
