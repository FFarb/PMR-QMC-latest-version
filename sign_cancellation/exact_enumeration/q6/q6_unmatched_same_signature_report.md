# Remaining Positive Paths by Unmatched Negative

Remaining positives are exact q=6 positive state configurations not consumed by the combined maximum one-to-one assignment (factorized mirror rotations plus midpoint mirrors). For each unmatched negative, candidate words from its valid exact mirror graph define operator-count signatures. Remaining positives are grouped by the same `(x0, q, operator-count signature)`.

Words that can be partitioned entirely into adjacent identical-operator pairs are excluded from the nonstack candidate list. This catches linear or cyclic pair stacks such as `112222` and `111111`; excluded words remain listed separately in the summary CSV.

Unmatched negatives audited: 16
Remaining exact positive configurations before signature filtering: 272
Signature-compatible nonstack positive rows: 64
Unmatched negatives with at least one signature-compatible nonstack positive: 16
Signature-compatible stacked-pair positives excluded: 0 (counts can repeat across unmatched negatives)

## Per-negative summary
| x0 | unmatched negative | nonstack remaining positives | excluded pair stacks |
|---|---|---:|---:|
| 0011 | `200301` | 4 | 0 |
| 0011 | `203001` | 4 | 0 |
| 0011 | `230331` | 4 | 0 |
| 0011 | `233031` | 4 | 0 |
| 0110 | `311210` | 4 | 0 |
| 0110 | `312110` | 4 | 0 |
| 0110 | `321220` | 4 | 0 |
| 0110 | `322120` | 4 | 0 |
| 1001 | `311210` | 4 | 0 |
| 1001 | `312110` | 4 | 0 |
| 1001 | `321220` | 4 | 0 |
| 1001 | `322120` | 4 | 0 |
| 1100 | `200301` | 4 | 0 |
| 1100 | `203001` | 4 | 0 |
| 1100 | `230331` | 4 | 0 |
| 1100 | `233031` | 4 | 0 |

The summary CSV has the complete per-negative word lists. The detail CSV has one row per compatible remaining positive, including matching mirror words and operator-count signature.

- `q6_unmatched_same_signature_summary.csv`
- `q6_unmatched_same_signature_remaining_positive.csv`
