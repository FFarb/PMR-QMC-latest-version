# State-Specific Midpoint Meron Pairing

Standalone post-processing diagnostic for sampled PMR-QMC path statistics.

It reads `outputs/<case>/path_measurement_counts_sorted_by_q.csv`, using only
sampled Markov-chain path masses. It does not enumerate factorial candidates.

Run:

```powershell
python midpoint_meron_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta2_1m
```

Batch example:

```powershell
python midpoint_meron_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta2_1m --case-dir ..\outputs\uniform_t_uniform_v_beta3_1m --case-dir ..\outputs\uniform_t_uniform_v_beta4_1m --case-dir ..\outputs\uniform_t_uniform_v_beta5_1m
```

Outputs written into each case directory:

- `midpoint_meron_summary.txt`
- `midpoint_meron_report.html`
- `midpoint_meron_paired_rows.csv`
- `midpoint_meron_unpaired_rows.csv`
- `midpoint_meron_sector_breakdown.csv`

Build one beta 2-5 comparison report after the per-case diagnostics exist:

```powershell
python combined_midpoint_report.py
```

Outputs:

- `../reports/midpoint_meron_beta2_5_comparison.html`
- `../reports/midpoint_meron_beta2_5_comparison.csv`
- `../reports/midpoint_meron_beta2_5_top_sectors.csv`

Run cyclic-midpoint pairing, which tries every cyclic cut for each negative
sampled word and chooses the cut with maximal remaining mirror capacity:

```powershell
python cyclic_midpoint_meron_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta5_1m
```

Outputs written into each case directory:

- `cyclic_midpoint_metrics.csv`
- `cyclic_midpoint_failed_sectors.csv`
- `cyclic_midpoint_top_unpaired_rows.csv`
- `cyclic_midpoint_rotation_choices.csv`
- `cyclic_midpoint_report.html`

Build one fixed-vs-cyclic beta 2-5 comparison:

```powershell
python combined_cyclic_midpoint_report.py
```

Outputs:

- `../reports/cyclic_midpoint_beta2_5_comparison.html`
- `../reports/cyclic_midpoint_beta2_5_comparison.csv`
- `../reports/cyclic_midpoint_beta2_5_top_sectors.csv`

Run prime-loop local meron pairing. This uses O(q) stack-erasure loop
factorization, chooses the best bad q=4 primitive loop by available mirror
capacity, and preserves the surrounding word context:

```powershell
python prime_loop_meron_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta5_2m
```

Optional count-family fallback, written to separate `_family_fallback` files:

```powershell
python prime_loop_meron_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta5_2m --allow-family-fallback
```

Outputs:

- `prime_loop_pairing_metrics.csv`
- `prime_loop_unpaired_rows.csv`
- `prime_loop_factorizations.csv`
- `prime_loop_bad_loop_choices.csv`
- `prime_loop_sign_prediction_mismatches.csv`
- `prime_loop_failed_loops.csv`
- `prime_loop_generated_mirrors.csv`
- `prime_loop_pairing_report.html`

Run dressed prime-loop pairing. This preserves nested child loops when a bad
q=4 skeleton is mirrored:

```powershell
python dressed_prime_loop_diagnostic.py --case-dir ..\outputs\uniform_t_uniform_v_beta5_2m --max-q 8
```

Outputs:

- `dressed_prime_loop_metrics_exact.csv`
- `dressed_prime_loop_unpaired_rows_exact.csv`
- `dressed_prime_loop_tree_factorizations_exact.csv`
- `dressed_prime_loop_candidate_choices_exact.csv`
- `dressed_prime_loop_reattach_failures_exact.csv`
- `dressed_prime_loop_inventory_hits_exact.csv`
- `dressed_prime_loop_generated_mirrors_exact.csv`
- `dressed_prime_loop_report_exact.html`

The dressed report separates construction failures from true inventory misses:
`construction_length_mismatch`, `construction_subtree_length_mismatch`,
`construction_not_closed`, `construction_not_positive`,
`child_reattach_failure`, `true_inventory_missing`, and `partial_capacity`.
