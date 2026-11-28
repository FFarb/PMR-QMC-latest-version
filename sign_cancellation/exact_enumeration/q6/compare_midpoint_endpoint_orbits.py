#!/usr/bin/env python3
"""Test cyclic output orbits of regular and nonlocal anti midpoint mirrors."""

import csv
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXACT = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
FACTORIZED = HERE / "q6_factorized_cyclic_mirror_edges.csv"
REPORT = HERE / "q6_midpoint_endpoint_orbit_report.md"
EDGES_OUT = HERE / "q6_midpoint_endpoint_orbit_edges.csv"
REJECTED_OUT = HERE / "q6_midpoint_endpoint_orbit_rejected.csv"
ASSIGN_OUT = HERE / "q6_midpoint_endpoint_orbit_assignments.csv"
UNMATCHED_OUT = HERE / "q6_midpoint_endpoint_orbit_unmatched.csv"
NONLOCAL = {"02", "20", "13", "31"}


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def number(v):
    return float(str(v).strip().replace(",", "."))


def maximum_matching(edges, masses):
    owner = {}

    def augment(source, seen):
        for target in sorted(edges.get(source, ())):
            if target in seen:
                continue
            seen.add(target)
            old = owner.get(target)
            if old is None or augment(old, seen):
                owner[target] = source
                return True
        return False

    for source in sorted(edges, key=lambda s: (len(edges[s]), -masses[s], s)):
        augment(source, set())
    return {source: target for target, source in owner.items()}


def main():
    exact = [r for r in read_csv(EXACT) if int(r["q"]) == 6]
    negative = {(r["x0"], r["sq"].strip("[]")): abs(number(r["weight"]))
                for r in exact if r["sign"] == "negative"}
    positive = {(r["x0"], r["sq"].strip("[]")): number(r["weight"])
                for r in exact if r["sign"] == "positive"}

    factorized = defaultdict(set)
    for r in read_csv(FACTORIZED):
        src, dst = (r["x0"], r["negative_sq"]), (r["x0"], r["rotated_mirror"])
        if src in negative and dst in positive:
            factorized[src].add(dst)

    regular, anti = defaultdict(set), defaultdict(set)
    valid_rows, rejected_rows = [], []

    def add_orbit(src, family, cut, rotated_source, half_name, half, base_word, anti_info=""):
        mass = negative[src]
        for shift in range(6):
            candidate = base_word[shift:] + base_word[:shift]
            target = (src[0], candidate)
            row = {"x0": src[0], "negative_sq": src[1], "negative_abs_weight": mass,
                   "family": family, "source_cut": cut, "rotated_source": rotated_source,
                   "half": half_name, "half_word": half, "base_mirror": base_word,
                   "output_shift": shift, "candidate_positive_word": candidate, "anti_detail": anti_info}
            if target not in positive:
                rejected_rows.append({**row, "reason": "not_in_exact_positive_inventory", "positive_weight": ""})
            elif abs(positive[target] - mass) > 1e-8 * max(1.0, mass):
                rejected_rows.append({**row, "reason": "positive_weight_mismatch", "positive_weight": positive[target]})
            else:
                (regular if family == "regular_midpoint" else anti)[src].add(target)
                valid_rows.append({**row, "positive_weight": positive[target],
                                   "already_factorized_candidate": target in factorized[src]})

    for src in negative:
        word = src[1]
        for cut in range(6):
            rotated = word[cut:] + word[:cut]
            halves = (("P", rotated[:3]), ("Q", rotated[3:]))
            p, q = halves[0][1], halves[1][1]
            add_orbit(src, "regular_midpoint", cut, rotated, "P", p, p + p[::-1])
            add_orbit(src, "regular_midpoint", cut, rotated, "Q", q, q[::-1] + q)
            for half_name, half in halves:
                for i in range(3):
                    for j in range(i + 1, 3):
                        a, b = half[i], half[j]
                        if a + b not in NONLOCAL:
                            continue
                        c = half[3 - i - j]
                        detail = f"pair={a+b}; leftover={c}"
                        add_orbit(src, "anti_midpoint", cut, rotated, half_name, half, a+b+a+b+c+c, detail)
                        add_orbit(src, "anti_midpoint", cut, rotated, half_name, half, b+a+b+a+c+c, detail)

    def union_edges(*groups):
        out = defaultdict(set)
        for src in negative:
            for group in groups:
                out[src].update(group.get(src, set()))
        return out

    graphs = {
        "factorized_cyclic_only": union_edges(factorized),
        "plus_regular_midpoint_output_orbits": union_edges(factorized, regular),
        "plus_regular_and_anti_midpoint_output_orbits": union_edges(factorized, regular, anti),
    }
    matches = {name: maximum_matching(graph, negative) for name, graph in graphs.items()}
    assignment_rows = []
    for name, matching in matches.items():
        for src, dst in sorted(matching.items()):
            assignment_rows.append({"mode": name, "x0": src[0], "negative_sq": src[1],
                                   "positive_sq": dst[1], "negative_abs_weight": negative[src],
                                   "positive_weight": positive[dst]})

    final_graph = graphs["plus_regular_and_anti_midpoint_output_orbits"]
    unmatched_rows = []
    for src in sorted(set(negative) - set(matches["plus_regular_and_anti_midpoint_output_orbits"])):
        targets = sorted(final_graph[src])
        unmatched_rows.append({"x0": src[0], "negative_sq": src[1], "negative_abs_weight": negative[src],
                               "factorized_candidates": len(factorized[src]),
                               "regular_midpoint_candidates": len(regular[src]),
                               "anti_midpoint_candidates": len(anti[src]),
                               "union_candidate_count": len(targets),
                               "positive_candidates": "|".join(t[1] for t in targets)})

    write_csv(EDGES_OUT, valid_rows)
    write_csv(REJECTED_OUT, rejected_rows)
    write_csv(ASSIGN_OUT, assignment_rows)
    write_csv(UNMATCHED_OUT, unmatched_rows)

    lines = [
        "# q=6 Midpoint Mirror Output Cyclic Orbits",
        "",
        "For each negative source, each cyclic source cut is split 3+3. Regular midpoint mirrors are `P+reverse(P)` and `reverse(Q)+Q`; every generated mirror output is then itself rotated through all six shifts while keeping the original `x0`. Nonlocal anti-mirrors are also generated for every nonlocal pair within either half: `ababcc` and `baba cc`, with `c` the remaining half operator, then all six output shifts.",
        "",
        "Only exact same-state positive q=6 configurations with matching absolute weight become candidate edges.",
        "",
        "## Maximum one-to-one matches",
        f"- Factorized mirrors with cyclic output shifts: {len(matches['factorized_cyclic_only'])}/384",
        f"- Plus regular midpoint mirror output orbits: {len(matches['plus_regular_midpoint_output_orbits'])}/384 (gain {len(matches['plus_regular_midpoint_output_orbits'])-len(matches['factorized_cyclic_only']):+d})",
        f"- Plus anti-mirrors from any half: {len(matches['plus_regular_and_anti_midpoint_output_orbits'])}/384 (additional gain {len(matches['plus_regular_and_anti_midpoint_output_orbits'])-len(matches['plus_regular_midpoint_output_orbits']):+d})",
        f"- Remaining unmatched negatives: {len(unmatched_rows)}",
        f"- Remaining unmatched negatives with no candidate edge: {sum(not row['positive_candidates'] for row in unmatched_rows)}",
        f"- Valid exact midpoint candidates: {len(valid_rows)}; rejected output shifts: {len(rejected_rows)}",
        "",
        "## Files",
        f"- `{EDGES_OUT.name}`: valid exact midpoint/anti-midpoint candidate words and shifts",
        f"- `{REJECTED_OUT.name}`: absent or wrong-weight output shifts",
        f"- `{ASSIGN_OUT.name}`: maximum one-to-one assignments at each stage",
        f"- `{UNMATCHED_OUT.name}`: remaining unmatched sources",
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
