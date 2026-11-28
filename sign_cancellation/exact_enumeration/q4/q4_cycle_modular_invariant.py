#!/usr/bin/env python3
"""Classify exact q=4 walks by nested-cycle operator counts modulo cycle length."""

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
DETAILS = HERE / "q4_cycle_modular_invariant.csv"
SUMMARY = HERE / "q4_cycle_modular_invariant_report.md"
OPS = "0123"


def read_rows():
    with SOURCE.open(newline="", encoding="utf-8-sig") as stream:
        return [row for row in csv.DictReader(stream) if int(row["q"]) == 4]


def repeated_intervals(states, start, end):
    pairs = []
    for i in range(start + 1, end):
        for j in range(i + 1, end):
            if states[i] == states[j]:
                pairs.append((i, j))
    # Keep only maximal proper closed intervals; their descendants are found recursively.
    return [interval for interval in pairs
            if not any(a <= interval[0] and interval[1] <= b and (a, b) != interval
                       for a, b in pairs)]


def factor_interval(word, states, start, end):
    """Return sibling cycles, splitting returns to the interval entry state."""
    returns = [i for i in range(start + 1, end) if states[i] == states[start]]
    if returns:
        cut = returns[0]
        return factor_interval(word, states, start, cut) + factor_interval(word, states, cut, end)

    length = end - start
    cycle_word = word[start:end]
    counts = Counter(cycle_word)
    residues = {op: counts.get(op, 0) % length for op in OPS}
    children = []
    for child_start, child_end in repeated_intervals(states, start, end):
        children.extend(factor_interval(word, states, child_start, child_end))
    return [{"start": start, "end": end, "word": cycle_word, "length": length,
             "counts": counts, "residues": residues, "children": children}]


def tree_string(nodes):
    def fmt(node):
        nonzero = ",".join(f"{op}:{node['counts'][op]}%{node['length']}={node['residues'][op]}"
                           for op in OPS if node["counts"].get(op, 0))
        body = f"{node['word']}[{node['length']};{nonzero}]"
        if node["children"]:
            body += "(" + ";".join(fmt(child) for child in node["children"]) + ")"
        return body
    return " + ".join(fmt(node) for node in nodes)


def is_trivial(nodes):
    def visit(node):
        return all(value == 0 for value in node["residues"].values()) and all(visit(child) for child in node["children"])
    return all(visit(node) for node in nodes)


def main():
    out = []
    for row in read_rows():
        word = row["sq"].strip("[]")
        states = re.findall(r"z\d+=([01]+)", row["state_trace"])
        roots = factor_interval(word, states, 0, len(word))
        trivial = is_trivial(roots)
        out.append({"x0": row["x0"], "q": 4, "sq": word, "sign": row["sign"],
                    "weight": row["weight"], "cycle_tree_and_residues": tree_string(roots),
                    "invariant_class": "trivial" if trivial else "nontrivial",
                    "top_level_cycles": len(roots)})

    with DETAILS.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)

    counts = defaultdict(Counter)
    words = defaultdict(lambda: defaultdict(list))
    for row in out:
        counts[row["sign"]][row["invariant_class"]] += 1
        words[row["sign"]][row["invariant_class"]].append(f"{row['x0']}:{row['sq']}")

    positive_trivial = counts["positive"]["trivial"]
    positive_nontrivial = counts["positive"]["nontrivial"]
    negative_trivial = counts["negative"]["trivial"]
    negative_nontrivial = counts["negative"]["nontrivial"]
    lines = [
        "# q=4 Cycle-Modular Invariant Audit",
        "",
        "Each closed interval is a cycle node. Returns to the interval's entry state split sequential cycles into siblings (so `2233` is `22 + 33`); closed intervals strictly inside a cycle become nested children (so `2332` is a length-4 parent containing a length-2 `33` child). For each node, count each operator in the full interval, including nested content, and reduce each count modulo that interval's length. The invariant is trivial only if every residue at every node is zero.",
        "",
        f"Exact nonzero q=4 state configurations: {len(out)}",
        "",
        "## Sign by invariant class",
        "| Sign | Trivial | Nontrivial | Total |",
        "|---|---:|---:|---:|",
        f"| Positive | {positive_trivial} | {positive_nontrivial} | {positive_trivial+positive_nontrivial} |",
        f"| Negative | {negative_trivial} | {negative_nontrivial} | {negative_trivial+negative_nontrivial} |",
        "",
        f"Positive configurations classified nontrivial: {positive_nontrivial}",
        f"Negative configurations classified trivial: {negative_trivial}",
        "",
        "## Examples",
    ]
    for sample in ("2233", "2222", "2332", "3223", "0123", "1212"):
        matches = [row for row in out if row["sq"] == sample]
        lines.append(f"- `{sample}`: " + ("; ".join(
            f"x0={row['x0']} {row['sign']} {row['invariant_class']} — `{row['cycle_tree_and_residues']}`"
            for row in matches[:4]) if matches else "not present in exact q=4 inventory"))
    lines += [
        "",
        "## Interpretation",
        ("The trivial/nontrivial split perfectly separates signs in this exact q=4 inventory."
         if positive_nontrivial == 0 and negative_trivial == 0
         else "The trivial/nontrivial split does not perfectly separate signs in this exact q=4 inventory; inspect the counterexamples below and the configuration CSV."),
    ]
    if positive_nontrivial:
        lines.append("Positive nontrivial examples: " + ", ".join(words["positive"]["nontrivial"][:40]))
    if negative_trivial:
        lines.append("Negative trivial examples: " + ", ".join(words["negative"]["trivial"][:40]))
    lines += ["", f"Full per-configuration data: `{DETAILS.name}`"]
    SUMMARY.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
