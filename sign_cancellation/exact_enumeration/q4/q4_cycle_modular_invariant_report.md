# q=4 Cycle-Modular Invariant Audit

Each closed interval is a cycle node. Returns to the interval's entry state split sequential cycles into siblings (so `2233` is `22 + 33`); closed intervals strictly inside a cycle become nested children (so `2332` is a length-4 parent containing a length-2 `33` child). For each node, count each operator in the full interval, including nested content, and reduce each count modulo that interval's length. The invariant is trivial only if every residue at every node is zero.

Exact nonzero q=4 state configurations: 128

## Sign by invariant class
| Sign | Trivial | Nontrivial | Total |
|---|---:|---:|---:|
| Positive | 48 | 48 | 96 |
| Negative | 0 | 32 | 32 |

Positive configurations classified nontrivial: 48
Negative configurations classified trivial: 0

## Examples
- `2233`: x0=0101 positive trivial — `22[2;2:2%2=0] + 33[2;3:2%2=0]`; x0=1010 positive trivial — `22[2;2:2%2=0] + 33[2;3:2%2=0]`
- `2222`: x0=0011 positive trivial — `22[2;2:2%2=0] + 22[2;2:2%2=0]`; x0=0101 positive trivial — `22[2;2:2%2=0] + 22[2;2:2%2=0]`; x0=1010 positive trivial — `22[2;2:2%2=0] + 22[2;2:2%2=0]`; x0=1100 positive trivial — `22[2;2:2%2=0] + 22[2;2:2%2=0]`
- `2332`: x0=0011 positive nontrivial — `2332[4;2:2%4=2,3:2%4=2](33[2;3:2%2=0])`; x0=1100 positive nontrivial — `2332[4;2:2%4=2,3:2%4=2](33[2;3:2%2=0])`
- `3223`: x0=0110 positive nontrivial — `3223[4;2:2%4=2,3:2%4=2](22[2;2:2%2=0])`; x0=1001 positive nontrivial — `3223[4;2:2%4=2,3:2%4=2](22[2;2:2%2=0])`
- `0123`: x0=0110 negative nontrivial — `0123[4;0:1%4=1,1:1%4=1,2:1%4=1,3:1%4=1]`; x0=1001 negative nontrivial — `0123[4;0:1%4=1,1:1%4=1,2:1%4=1,3:1%4=1]`
- `1212`: x0=0011 positive nontrivial — `1212[4;1:2%4=2,2:2%4=2]`; x0=0101 positive nontrivial — `1212[4;1:2%4=2,2:2%4=2]`; x0=1010 positive nontrivial — `1212[4;1:2%4=2,2:2%4=2]`; x0=1100 positive nontrivial — `1212[4;1:2%4=2,2:2%4=2]`

## Interpretation
The trivial/nontrivial split does not perfectly separate signs in this exact q=4 inventory; inspect the counterexamples below and the configuration CSV.
Positive nontrivial examples: 0011:1001, 0011:1212, 0011:1221, 0011:1331, 0011:2002, 0011:2112, 0011:2121, 0011:2332, 0101:0303, 0101:0330, 0101:1212, 0101:1221, 0101:2112, 0101:2121, 0101:3003, 0101:3030, 0110:0110, 0110:0220, 0110:0303, 0110:0330, 0110:3003, 0110:3030, 0110:3113, 0110:3223, 1001:0110, 1001:0220, 1001:0303, 1001:0330, 1001:3003, 1001:3030, 1001:3113, 1001:3223, 1010:0303, 1010:0330, 1010:1212, 1010:1221, 1010:2112, 1010:2121, 1010:3003, 1010:3030

Full per-configuration data: `q4_cycle_modular_invariant.csv`
