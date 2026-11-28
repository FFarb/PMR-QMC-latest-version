#!/usr/bin/env python3
"""Test a deterministic partial local-mirror realization of the D3 braid relation."""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

from analyze_local_reflection_mirrors import character, mirror_operator, reflection


def parse_trace(value):
    return [sum(1 << i for i, char in enumerate(state) if char == "1") for state in value.split(">")]


def state_text(mask):
    return "".join("1" if mask & (1 << i) else "0" for i in range(6))


def pick_mirror(trace, ops, axis):
    options = []
    for start in range(len(ops)):
        x = trace[start]
        if reflection(x, axis) != x:
            continue
        cx = character(x, axis)
        for end in range(start + 1, len(trace)):
            y = trace[end]
            if reflection(y, axis) == y and character(y, axis) == -cx:
                options.append((end - start, start, end))
    if not options:
        return None
    _, start, end = min(options)
    new_ops = tuple(ops[:start]) + tuple(mirror_operator(op, axis) for op in ops[start:end]) + tuple(ops[end:])
    new_trace = trace[:start] + [reflection(s, axis) for s in trace[start:end + 1]] + trace[end + 1:]
    return new_trace, new_ops, (start, end)


def apply_sequence(trace, ops, axes):
    choices = []
    for axis in axes:
        result = pick_mirror(trace, ops, axis)
        if result is None:
            return None
        trace, ops, interval = result
        choices.append((axis, interval[0], interval[1]))
    return trace, ops, choices


def run(data_dir):
    path_file = data_dir / "exact_closed_paths_L6_Nf2_q_le_10.csv.gz"
    by_q = defaultdict(Counter)
    counterexamples = defaultdict(list)
    choice_rows = []
    with gzip.open(path_file, "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            q = int(row["q"])
            if q not in (6, 8, 10) or int(row["fermion_sign"]) >= 0:
                continue
            trace = parse_trace(row["state_trace"])
            ops = tuple(row["operator_word"].split())
            lhs = apply_sequence(trace, ops, (0, 1, 0))
            rhs = apply_sequence(trace, ops, (1, 0, 1))
            c = by_q[q]
            c["negative_paths"] += 1
            c["lhs_defined"] += lhs is not None
            c["rhs_defined"] += rhs is not None
            if lhs is not None and rhs is not None:
                c["both_defined"] += 1
                equal = lhs[1] == rhs[1] and lhs[0] == rhs[0]
                c["braid_equal"] += equal
                if not equal:
                    c["braid_different"] += 1
                    if len(counterexamples[q]) < 5:
                        counterexamples[q].append({"x0": row["x0"], "q": q, "source_word": row["operator_word"],
                                                "state_trace": row["state_trace"],
                                                "lhs_axes_intervals": repr(lhs[2]), "lhs_word": " ".join(lhs[1]),
                                                "lhs_trace": ">".join(state_text(s) for s in lhs[0]),
                                                "rhs_axes_intervals": repr(rhs[2]), "rhs_word": " ".join(rhs[1]),
                                                "rhs_trace": ">".join(state_text(s) for s in rhs[0])})
            else:
                c["at_least_one_undefined"] += 1
            choice_rows.append({"x0": row["x0"], "q": q, "source_word": row["operator_word"],
                                "lhs_defined": int(lhs is not None), "rhs_defined": int(rhs is not None),
                                "lhs_choices": repr(lhs[2]) if lhs else "", "rhs_choices": repr(rhs[2]) if rhs else "",
                                "lhs_word": " ".join(lhs[1]) if lhs else "", "rhs_word": " ".join(rhs[1]) if rhs else "",
                                "braid_equal_when_defined": int(lhs is not None and rhs is not None and lhs[0] == rhs[0] and lhs[1] == rhs[1])})

    summary = []
    for q in (6, 8, 10):
        c = by_q[q]
        for name in ("negative_paths", "lhs_defined", "rhs_defined", "both_defined", "braid_equal", "braid_different", "at_least_one_undefined"):
            c[name] += 0
        summary.append({"q": q, **c, "defined_both_fraction": c["both_defined"] / c["negative_paths"],
                        "braid_equal_fraction_given_both_defined": c["braid_equal"] / c["both_defined"] if c["both_defined"] else float("nan")})

    def write(path, rows):
        with path.open("w", newline="", encoding="utf-8") as f:
            fields = list(dict.fromkeys(name for row in rows for name in row)) if rows else ["x0", "q", "source_word"]
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    write(data_dir / "local_mirror_artin_summary.csv", summary)
    counterexample_rows = [row for q in sorted(counterexamples) for row in counterexamples[q]]
    write(data_dir / "local_mirror_artin_counterexamples.csv", counterexample_rows)
    write(data_dir / "local_mirror_artin_path_results.csv", choice_rows)

    report = ["# Artin Relation Test for Local D3 Mirrors", "",
              "## Precise Scope", "",
              "The ambient site reflections satisfy the D3 braid relation as permutations: `R0 R1 R0 = R1 R0 R1`. The cancellation move `M_k([i,j])` is different: it reflects only a contiguous path interval and is defined only when both boundary occupation states are fixed by `R_k` with opposite fermionic characters.", "",
              "For the same interval, a composition involving both R0 and R1 would require both boundary states to be fixed by both reflections. Their product is a nontrivial two-site rotation of order three. An N=2 occupation state fixed by that rotation would have to occupy a union of its three-site orbits, which is impossible. Therefore neither three-step Artin word is defined on a common fixed support for L=6,N=2. The group relation is true, but it is not a relation between these partial local cancellation moves.", "",
              "As a separate overlap diagnostic, define each `M_k` deterministically as the shortest valid interval on axis k, breaking ties by earliest start. Apply the sequences left-to-right. The table reports when both sides are defined and whether their resulting full state traces and directed operator words agree.", "",
              "| q | negative paths | LHS defined | RHS defined | both defined | equal among both-defined | different among both-defined |", "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in summary:
        report.append(f"| {r['q']} | {r['negative_paths']} | {r['lhs_defined']} | {r['rhs_defined']} | {r['both_defined']} | {r['braid_equal']} | {r['braid_different']} |")
    report.extend(["", "A partial-map relation must be defined on the same domain on both sides and return the same path. Undefined compositions are not counted as equalities.", "",
                   "## Smallest Computed Counterexamples", ""])
    if counterexample_rows:
        ex = counterexample_rows[0]
        report.extend([f"The smallest tested counterexample is q={ex['q']}, `x0={ex['x0']}`, source `{ex['source_word']}` with trace `{ex['state_trace']}`.",
                       f"LHS choices {ex['lhs_axes_intervals']} produce `{ex['lhs_word']}` with trace `{ex['lhs_trace']}`.",
                       f"RHS choices {ex['rhs_axes_intervals']} produce `{ex['rhs_word']}` with trace `{ex['rhs_trace']}`. The outputs differ although both compositions are defined.", ""])
    else:
        report.append("The tested canonical selector produced no defined-but-unequal example; the common-support domain argument above still applies.")
    report.extend(["The counterexample CSV contains up to five negative paths per q for which both canonical compositions are defined but differ.", "",
                   "## Exact Cancellation Implication", "",
                   "The offline maximum matching in `local_reflection_max_matching_by_sector.csv` pairs all negatives at q=6,8,10, while shortest-window canonical selection develops collisions at q=8,10. The Artin relation does not itself remove those collisions: the partial local maps cannot be composed on a shared interval, and overlapping-interval selectors are domain-dependent. No O(1) path-only cancellation invariant is established here.", "",
                   "Production PMR-QMC code was not changed. Finite checks through q=10 are not a proof for arbitrary q.", ""])
    (data_dir / "local_mirror_artin_report.md").write_text("\n".join(report), encoding="utf-8")
    print(f"[artin] wrote q=6,8,10 partial-map braid tests to {data_dir}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    run(args.data_dir.resolve())


if __name__ == "__main__":
    main()
