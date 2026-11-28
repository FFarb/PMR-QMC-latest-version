# H12 Symmetry-Relation Graphs

Research-only exact route analysis. It imports the signed occupation graph and D_L action from the neighboring `generalized_reflection` module; it does not change or invoke the production sampler.

Run the requested systems with:

```powershell
python h12_relation_graphs.py --out-dir results\exact_full
```

Use `--systems 8:4:3-4` for the focused L=8, Nf=4 q=6/q=8 comparison. Each system token is `L:Nf:t-t-...`, with q=2t.

Direct route enumeration preserves a typed multigraph edge per exact route signature and records its multiplicity. Larger q layers (q>=10) and L=10, Nf=4, q=8 use exact endpoint/seam-parity dynamic programming and one representative route per branch bin; those layers do not materialize the complete route-history multigraph. Every branching count is checked against `signed_counts_dp`.

The result directory contains the requested CSV/Markdown reports plus route JSON and Graphviz DOT files. In the DOT files, a displayed route word is a representative of the edge type; `xN` is its exact multiplicity.
