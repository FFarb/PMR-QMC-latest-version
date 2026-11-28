# q=6 Midpoint Mirror Output Cyclic Orbits

For each negative source, each cyclic source cut is split 3+3. Regular midpoint mirrors are `P+reverse(P)` and `reverse(Q)+Q`; every generated mirror output is then itself rotated through all six shifts while keeping the original `x0`. Nonlocal anti-mirrors are also generated for every nonlocal pair within either half: `ababcc` and `baba cc`, with `c` the remaining half operator, then all six output shifts.

Only exact same-state positive q=6 configurations with matching absolute weight become candidate edges.

## Maximum one-to-one matches
- Factorized mirrors with cyclic output shifts: 360/384
- Plus regular midpoint mirror output orbits: 384/384 (gain +24)
- Plus anti-mirrors from any half: 384/384 (additional gain +0)
- Remaining unmatched negatives: 0
- Remaining unmatched negatives with no candidate edge: 0
- Valid exact midpoint candidates: 14592; rejected output shifts: 49920

## Files
- `q6_midpoint_endpoint_orbit_edges.csv`: valid exact midpoint/anti-midpoint candidate words and shifts
- `q6_midpoint_endpoint_orbit_rejected.csv`: absent or wrong-weight output shifts
- `q6_midpoint_endpoint_orbit_assignments.csv`: maximum one-to-one assignments at each stage
- `q6_midpoint_endpoint_orbit_unmatched.csv`: remaining unmatched sources
