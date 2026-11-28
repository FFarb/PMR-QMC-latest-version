#!/usr/bin/env python3
"""Exact per-sector PMR/Dyson-weight test of the proposed central-state filter."""

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path

from analyze_signed_fermion_paths import build_graph, pauli_hamiltonian_matrix, state_bits, verify_pauli_hopping
from test_central_unwrapped_filter import filter_trace


BETAS = (1.0, 3.0, 5.0)


def diagonal_terms(path, length):
    terms = []
    for line in path.read_text(encoding="utf-8").splitlines():
        tok = line.split()
        if not tok:
            continue
        coeff = float(tok[0])
        ops = [(int(tok[i]) - 1, tok[i + 1].upper()) for i in range(1, len(tok), 2)]
        if all(pauli == "Z" for _, pauli in ops):
            terms.append((coeff, tuple(site for site, _ in ops)))
    return terms


def diagonal_energy(mask, terms):
    energy = 0.0
    for coeff, sites in terms:
        value = 1
        for site in sites:
            value *= 1 if mask & (1 << site) else -1
        energy += coeff * value
    return energy


def exp_dd(energies, beta):
    xs = sorted(-beta * e for e in energies)
    n = len(xs)
    dd = [[0.0] * n for _ in range(n)]
    for i, x in enumerate(xs):
        dd[i][0] = math.exp(x)
    factorial = 1
    for order in range(1, n):
        factorial *= order
        for i in range(n - order):
            if xs[i] == xs[i + order]:
                dd[i][order] = math.exp(xs[i]) / factorial
            else:
                dd[i][order] = (dd[i + 1][order - 1] - dd[i][order - 1]) / (xs[i + order] - xs[i])
    return dd[0][n - 1]


def new_sector():
    return {"paths": 0, "rejected": 0, "original": 0.0, "kept": 0.0,
            "rejected_weight": 0.0, "original_abs": 0.0, "kept_abs": 0.0}


def accumulate(sectors, length, q, x0, trace, dirs, sign, terms, include_x0, beta):
    reject, _, _ = filter_trace(trace, dirs, length, include_x0)
    energy_seq = [diagonal_energy(z, terms) for z in trace]
    weight = sign * ((-beta) ** q) * exp_dd(energy_seq, beta)
    key = (x0, q, beta)
    st = sectors.setdefault(key, new_sector())
    st["paths"] += 1
    st["original"] += weight
    st["original_abs"] += abs(weight)
    if reject:
        st["rejected"] += 1
        st["rejected_weight"] += weight
    else:
        st["kept"] += weight
        st["kept_abs"] += abs(weight)


def from_saved(length, model, data_dir, include_x0):
    terms = diagonal_terms(model, length)
    states, _, _, adjacency = build_graph(length, 2)
    err, _ = verify_pauli_hopping(model, states, length, adjacency)
    if err > 1e-10:
        raise AssertionError(f"L={length} Pauli/JW graph mismatch {err}")
    sectors = {}
    path = data_dir / f"exact_closed_paths_L{length}_Nf2_q_le_10.csv.gz"
    with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            q = int(row["q"])
            trace = [sum(1 << i for i, c in enumerate(bits) if c == "1") for bits in row["state_trace"].split(">")]
            dirs = [1 if op.startswith("R") else -1 for op in row["operator_word"].split()]
            for beta in BETAS:
                accumulate(sectors, length, q, row["x0"], trace, dirs, int(row["fermion_sign"]), terms, include_x0, beta)
    return sectors, err


def generate_l8(model, max_q, include_x0):
    length = 8
    terms = diagonal_terms(model, length)
    states, _, edges, adjacency = build_graph(length, 2)
    err, _ = verify_pauli_hopping(model, states, length, adjacency)
    if err > 1e-10:
        raise AssertionError(f"L=8 Pauli/JW graph mismatch {err}")
    sectors = {}
    for start_i, start in enumerate(states):
        trace = [start]
        dirs = []
        x0 = state_bits(start, length)

        def dfs(current, q, sign):
            if q % 2 == 0 and current == start_i:
                for beta in BETAS:
                    accumulate(sectors, length, q, x0, trace, dirs, sign, terms, include_x0, beta)
            if q >= max_q:
                return
            for edge in edges[current]:
                dirs.append(edge["direction"])
                trace.append(states[edge["dst"]])
                dfs(edge["dst"], q + 1, sign * edge["sign"])
                trace.pop()
                dirs.pop()

        dfs(start_i, 0, 1)
    return sectors, err


def write_output(out_dir, variants):
    rows = []
    for length, label, sectors, graph_err in variants:
        for (x0, q, beta), st in sorted(sectors.items(), key=lambda p: (p[0][2], p[0][1], p[0][0])):
            delta = st["kept"] - st["original"]
            scale = max(1.0, abs(st["original"]), st["original_abs"])
            rows.append({"L": length, "Nf": 2, "filter_variant": label, "x0": x0, "q": q, "beta": beta,
                         **st, "weighted_sum_delta": delta, "relative_delta": delta / scale,
                         "weighted_sum_preserved": int(abs(delta) <= 2e-11 * scale),
                         "graph_offdiag_max_error": graph_err})
    fields = list(rows[0])
    with (out_dir / "central_filter_full_weight_sector_audit.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    summary = []
    for length, variant, sectors, graph_err in variants:
        items = [r for r in rows if r["L"] == length and r["filter_variant"] == variant]
        summary.append({"L": length, "filter_variant": variant, "beta_values": ";".join(str(b) for b in BETAS),
                        "sectors": len(items), "weighted_sum_preserved_sectors": sum(r["weighted_sum_preserved"] for r in items),
                        "max_abs_delta": max((abs(r["weighted_sum_delta"]) for r in items), default=0.0),
                        "max_relative_delta": max((abs(r["relative_delta"]) for r in items), default=0.0),
                        "graph_offdiag_max_error": graph_err})
    with (out_dir / "central_filter_full_weight_summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    lines = ["# Full-Diagonal Exact Weight Audit", "",
             "For each exact hopping path the weight is `K_path * (-beta)^q * exp[-beta E_0,...,-beta E_q]`, the divided-difference/Dyson term for the real diagonal Hamiltonian and signed off-diagonal hopping matrix. The Hamiltonian files provide all diagonal ZZ terms; Pauli/Jordan-Wigner off-diagonal matrices are independently checked against the signed graph.", "",
             "The table compares the sum of all paths and retained paths separately for each `(x0,q,beta)`. `q<=10` is used for L4/L6 from the saved exact trace data; L8 is independently enumerated through the requested small `qmax`.", "",
             "| L | interpretation | sectors | weighted sums preserved | max abs delta | max relative delta | graph error |", "|---:|---|---:|---:|---:|---:|---:|"]
    for r in summary:
        lines.append(f"| {r['L']} | {r['filter_variant']} | {r['sectors']} | {r['weighted_sum_preserved_sectors']}/{r['sectors']} | {r['max_abs_delta']:.4g} | {r['max_relative_delta']:.4g} | {r['graph_offdiag_max_error']:.1e} |")
    lines.extend(["", "No Monte Carlo runs are performed by this audit. Any sector mismatch blocks integration and benchmarking.", "", "Per-sector data: `central_filter_full_weight_sector_audit.csv`.", ""])
    (out_dir / "central_filter_full_weight_report.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--l8-qmax", type=int, default=8)
    args = parser.parse_args()
    data_dir = args.data_dir.resolve()
    out_dir = (args.out_dir or data_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    exp_src = Path(__file__).resolve().parents[2] / "src"
    variants = []
    for include_x0 in (True, False):
        label = "include_x0_central" if include_x0 else "exclude_x0_from_first_hit_test"
        for length in (4, 6):
            sec, err = from_saved(length, exp_src / f"tv_ring_{length}site.txt", data_dir, include_x0)
            variants.append((length, label, sec, err))
        sec, err = generate_l8(exp_src / "tv_ring_8site.txt", args.l8_qmax, include_x0)
        variants.append((8, f"L8_qle{args.l8_qmax}_{label}", sec, err))
    write_output(out_dir, variants)
    print(f"[full-weight] audited {sum(len(v[2]) for v in variants)} (x0,q,beta) sectors in {out_dir}")


if __name__ == "__main__":
    main()
