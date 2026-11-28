# q=8 Factorized and Midpoint Mirror Endpoint-Orbit Exact Enumeration

The q4 factorized mode scans all cyclic q8 windows for a state-closed negative q4 core, replaces that core with each state-valid q4 regular/anti mirror, preserves the remaining four-operator context, and tests all cyclic shifts of the resulting q8 word.
Midpoint anti-mirrors are enabled only when a half contains at least 3 distinct operator labels. For eligible halves, each nonlocal pair (`02`, `20`, `13`, `31`) is anti-mirrored as `abab`; the remaining half symbols are reflected regularly, then the full q8 word is cyclically shifted through all eight endpoints.
Regular midpoint mirrors are generated for every cyclic source cut and output-shifted independently. The source `x0` remains fixed. Candidates count only when exact inventory contains a same-state positive q8 word with equal absolute weight.

## Results
- Negative state configurations: 3584
- Positive state configurations: 4608
- State-valid q4-core factorized mirror output orbits: 2368/3584
- Regular midpoint output orbits alone: 1424/3584
- Factorized q4 mirrors plus regular midpoint output orbits: 2640/3584
- Plus gated anti-mirrors from either half: 2640/3584
- Increment from gated anti-mirrors: +0
- Gated anti-midpoint alone: 0/3584
- Distinct positive configurations reachable: factorized=2560, regular=1424, anti=0, union=2704
- Anti-eligible half instances: 33792; qualifying nonlocal-pair tests: 61440
- Valid candidate records: 271872; rejected shifts: 1243648
- Unmatched negatives after combined pairing: 944

## Outputs
- `q8_midpoint_endpoint_orbit_edges.csv`: valid same-state positive candidates
- `q8_midpoint_endpoint_orbit_rejected.csv`: absent or wrong-weight candidates
- `q8_midpoint_endpoint_orbit_assignments.csv`: maximum one-to-one assignments by mode
- `q8_midpoint_endpoint_orbit_unmatched.csv`: remaining unmatched negatives
