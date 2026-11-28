# Exact Ring Walk Enumeration

This folder contains exact closed-walk enumeration for the 4-site ring in the
2-particle sector.

Generate the report:

```powershell
python exact_ring_walks.py --beta 7 --q 4,6,8
```

Outputs:

- `exact_ring_walks.html`: browser view with selectors for `z` and `q`.
- `exact_ring_walks.json`: full machine-readable data.
- `z_<bits>_q_<q>.txt`: plain text tables in `Pauli word | weight` format.
- `path_appearance_statistics.csv`: one row per appearing Pauli word and `q`,
  counting how many 2-particle `z` sectors contain that closed walk.
- `path_appearance_statistics.html`: browser view of the same path statistics.
- `path_appearance_summary.txt`: compact totals by `q`.
- `exact_state_traces_q_le_8.csv`: exact closed-walk state traces for
  `q = 0, 2, 4, 6, 8`.
- `exact_state_traces_q_le_8.html`: browser preview of the trace table.
- `exact_state_traces_q_le_8_nonzero.csv`: same exact trace table with
  zero-weight closed walks removed.
- `exact_state_traces_q_le_8_nonzero.html`: browser preview of nonzero traces.

The default browser view starts at `z=|0101>` and `q=4`.

Generate the exact trace table:

```powershell
python exact_state_traces.py --beta 7 --q 0,2,4,6,8
```

Generate only nonzero-weight traces:

```powershell
python exact_state_traces.py --beta 7 --q 0,2,4,6,8 --nonzero-only
```
