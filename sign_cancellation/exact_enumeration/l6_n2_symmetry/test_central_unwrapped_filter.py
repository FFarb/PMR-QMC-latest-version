#!/usr/bin/env python3
"""Exact signed-walk audit of the proposed central-state unwrapped-S filter."""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

from analyze_signed_fermion_paths import build_graph, state_bits


def central_axis(mask, length):
    sites = [i for i in range(length) if mask & (1 << i)]
    if len(sites) != 2:
        return None
    if (sites[1] - sites[0]) % length != length // 2:
        return None
    return (2 * sites[0]) % length


def filter_trace(trace_masks, directions, length, include_first_state=True):
    s = sum(i for i in range(length) if trace_masks[0] & (1 << i))
    s_min = s_max = s
    axis = None
    rejected = False
    first_hit_time = None
    if include_first_state:
        axis = central_axis(trace_masks[0], length)
        if axis is not None:
            first_hit_time = 0
            if (axis - s_min) % length <= s_max - s_min:
                rejected = True
    for t, direction in enumerate(directions, 1):
        s += direction
        if axis is None:
            axis = central_axis(trace_masks[t], length)
            if axis is not None:
                first_hit_time = t
                # At the first central-state hit, test the range strictly before this state.
                old_min, old_max = s_min, s_max
                if (axis - old_min) % length <= old_max - old_min:
                    rejected = True
        else:
            if s % length == axis:
                rejected = True
        s_min = min(s_min, s)
        s_max = max(s_max, s)
    return rejected, axis, first_hit_time


def analyze_saved(length, data_dir, include_first_state):
    path = data_dir / f"exact_closed_paths_L{length}_Nf2_q_le_10.csv.gz"
    sectors = defaultdict(lambda: {"total": 0, "pos": 0, "neg": 0, "signed": 0,
                                   "kept": 0, "kept_pos": 0, "kept_neg": 0, "kept_signed": 0,
                                   "rejected_pos": 0, "rejected_neg": 0, "rejected_signed": 0})
    with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            q = int(row["q"])
            trace = [sum(1 << i for i, c in enumerate(bits) if c == "1") for bits in row["state_trace"].split(">")]
            ops = row["operator_word"].split()
            dirs = [1 if op.startswith("R") else -1 for op in ops]
            reject, _, _ = filter_trace(trace, dirs, length, include_first_state)
            sign = int(row["fermion_sign"])
            st = sectors[(row["x0"], q)]
            st["total"] += 1
            st["pos"] += sign > 0
            st["neg"] += sign < 0
            st["signed"] += sign
            st["kept"] += not reject
            if reject:
                st["rejected_pos"] += sign > 0
                st["rejected_neg"] += sign < 0
                st["rejected_signed"] += sign
            else:
                st["kept_pos"] += sign > 0
                st["kept_neg"] += sign < 0
                st["kept_signed"] += sign
    return sectors


def analyze_generated(length, max_q, include_first_state):
    states, ids, edges, _ = build_graph(length, 2)
    sectors = defaultdict(lambda: {"total": 0, "pos": 0, "neg": 0, "signed": 0,
                                   "kept": 0, "kept_pos": 0, "kept_neg": 0, "kept_signed": 0,
                                   "rejected_pos": 0, "rejected_neg": 0, "rejected_signed": 0})
    for start_i, start in enumerate(states):
        trace = [start]
        directions = []

        def dfs(current, depth, sign):
            if depth % 2 == 0 and current == start_i:
                reject, _, _ = filter_trace(trace, directions, length, include_first_state)
                st = sectors[(state_bits(start, length), depth)]
                st["total"] += 1
                st["pos"] += sign > 0
                st["neg"] += sign < 0
                st["signed"] += sign
                st["kept"] += not reject
                if reject:
                    st["rejected_pos"] += sign > 0
                    st["rejected_neg"] += sign < 0
                    st["rejected_signed"] += sign
                else:
                    st["kept_pos"] += sign > 0
                    st["kept_neg"] += sign < 0
                    st["kept_signed"] += sign
            if depth >= max_q:
                return
            for edge in edges[current]:
                trace.append(states[edge["dst"]])
                directions.append(edge["direction"])
                dfs(edge["dst"], depth + 1, sign * edge["sign"])
                directions.pop()
                trace.pop()

        dfs(start_i, 0, 1)
    return sectors


def write_outputs(out_dir, variants):
    summary_rows = []
    for length, source, sectors in variants:
        for (x0, q), st in sorted(sectors.items(), key=lambda kv: (kv[0][1], kv[0][0])):
            summary_rows.append({"L": length, "Nf": 2, "source": source, "x0": x0, "q": q, **st,
                                 "signed_sum_delta": st["kept_signed"] - st["signed"],
                                 "sign_free_kept": int(st["kept_neg"] == 0),
                                 "sum_preserved": int(st["kept_signed"] == st["signed"])})
    fields = list(summary_rows[0])
    with (out_dir / "central_unwrapped_filter_sector_audit.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(summary_rows)
    aggregate = []
    for length, source, sectors in variants:
        rows = [r for r in summary_rows if r["L"] == length and r["source"] == source]
        aggregate.append({"L": length, "source": source, "sectors": len(rows),
                          "sign_free_sectors": sum(r["sign_free_kept"] for r in rows),
                          "sum_preserved_sectors": sum(r["sum_preserved"] for r in rows),
                          "both_pass_sectors": sum(r["sign_free_kept"] and r["sum_preserved"] for r in rows),
                          "remaining_negative_paths": sum(r["kept_neg"] for r in rows),
                          "signed_sum_delta_total": sum(r["signed_sum_delta"] for r in rows)})
    with (out_dir / "central_unwrapped_filter_summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(aggregate[0]))
        w.writeheader()
        w.writerows(aggregate)
    report = ["# Central-State Unwrapped-S Filter: Exact Signed-Walk Test", "",
              "This is a path-count audit with hopping signs ±1 and equal diagonal energy. It is a necessary screening test only; it does not validate full PMR weights or Monte Carlo detailed balance.", "",
              "The tested rule selects the first diametrically opposite two-particle state, sets `T=2j mod L`, tests the previous unwrapped-S range strictly before that hit, and rejects later states when `S mod L == T`. Both interpretations of an initially central `x0` are tested.", "",
              "| L | source | sectors | sign-free sectors | sum-preserved sectors | both | retained negative paths | net signed-sum delta |",
              "|---:|---|---:|---:|---:|---:|---:|---:|"]
    for r in aggregate:
        report.append(f"| {r['L']} | {r['source']} | {r['sectors']} | {r['sign_free_sectors']} | {r['sum_preserved_sectors']} | {r['both_pass_sectors']} | {r['remaining_negative_paths']} | {r['signed_sum_delta_total']} |")
    report.extend(["", "Sector-level rows are in `central_unwrapped_filter_sector_audit.csv`. Any failure blocks sampler integration and benchmarks. Full Hamiltonian-weight preservation must still be tested separately if the combinatorial filter passes.", ""])
    (out_dir / "central_unwrapped_filter_report.md").write_text("\n".join(report), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--l8-qmax", type=int, default=8)
    args = parser.parse_args()
    out_dir = (args.out_dir or args.data_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    variants = []
    for include_x0 in (True, False):
        label = "include_x0_central" if include_x0 else "exclude_x0_from_first_hit_test"
        for length in (4, 6):
            sectors = analyze_saved(length, args.data_dir.resolve(), include_x0)
            variants.append((length, label, sectors))
        sectors = analyze_generated(8, args.l8_qmax, include_x0)
        variants.append((8, f"L8_qle{args.l8_qmax}_{label}", sectors))
    write_outputs(out_dir, variants)
    print(f"[central-filter] wrote exact audits to {out_dir}")


if __name__ == "__main__":
    main()
