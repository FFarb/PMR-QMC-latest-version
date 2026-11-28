#!/usr/bin/env python3
"""Exact q=8 midpoint mirror endpoint-orbit matching, with gated anti-mirrors."""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.setrecursionlimit(10000)
HERE = Path(__file__).resolve().parent
EXACT = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
REPORT = HERE / "q8_midpoint_endpoint_orbit_report.md"
EDGES = HERE / "q8_midpoint_endpoint_orbit_edges.csv"
REJECTED = HERE / "q8_midpoint_endpoint_orbit_rejected.csv"
ASSIGNMENTS = HERE / "q8_midpoint_endpoint_orbit_assignments.csv"
UNMATCHED = HERE / "q8_midpoint_endpoint_orbit_unmatched.csv"
NONLOCAL = {"02", "20", "13", "31"}
Q = 8
H = Q // 2
ANTI_MIN_UNIQUE = 3


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    return float(str(value).strip().replace(",", "."))


def max_matching(edges, source_mass):
    owner = {}

    def augment(source, seen):
        for target in sorted(edges.get(source, ())):
            if target in seen:
                continue
            seen.add(target)
            prior = owner.get(target)
            if prior is None or augment(prior, seen):
                owner[target] = source
                return True
        return False

    for source in sorted(edges, key=lambda item: (len(edges[item]), -source_mass[item], item)):
        augment(source, set())
    return {source: target for target, source in owner.items()}


def main():
    all_rows = read_csv(EXACT)
    rows = [row for row in all_rows if int(row["q"]) == Q]
    q4_negative = {(row["x0"], row["sq"].strip("[]")) for row in all_rows
                   if int(row["q"]) == 4 and row["sign"] == "negative"}
    q4_positive = {(row["x0"], row["sq"].strip("[]")) for row in all_rows
                   if int(row["q"]) == 4 and row["sign"] == "positive"}
    negatives = {(row["x0"], row["sq"].strip("[]")): abs(number(row["weight"]))
                 for row in rows if row["sign"] == "negative"}
    positives = {(row["x0"], row["sq"].strip("[]")): number(row["weight"])
                 for row in rows if row["sign"] == "positive"}
    trace_by_source = {(row["x0"], row["sq"].strip("[]")): re.findall(r"z\d+=([01]+)", row["state_trace"])
                       for row in rows if row["sign"] == "negative"}
    factorized = defaultdict(set)
    regular = defaultdict(set)
    anti = defaultdict(set)
    valid_rows, rejected_rows = [], []
    anti_eligible_halves = 0
    anti_pair_tests = 0

    def check(source, family, cut, rotated, half_name, half, base_word, anti_info=""):
        for shift in range(Q):
            candidate = base_word[shift:] + base_word[:shift]
            target = (source[0], candidate)
            info = {"x0": source[0], "negative_sq": source[1], "negative_abs_weight": negatives[source],
                    "family": family, "source_cut": cut, "rotated_source": rotated,
                    "half": half_name, "half_word": half, "base_mirror": base_word,
                    "output_shift": shift, "candidate_positive_word": candidate, "anti_detail": anti_info}
            if target not in positives:
                rejected_rows.append({**info, "reason": "not_in_exact_positive_inventory", "positive_weight": ""})
            elif abs(positives[target] - negatives[source]) > 1e-8 * max(1.0, negatives[source]):
                rejected_rows.append({**info, "reason": "positive_weight_mismatch", "positive_weight": positives[target]})
            else:
                graph = {"factorized_q4": factorized, "regular_midpoint": regular,
                         "anti_midpoint": anti}[family]
                graph[source].add(target)
                valid_rows.append({**info, "positive_weight": positives[target]})

    for source in negatives:
        word = source[1]
        states = trace_by_source[source]
        for cut in range(Q):
            rotated = word[cut:] + word[:cut]
            rotated_states = [states[(cut + i) % Q] for i in range(Q)] + [states[cut]]

            # Replace any cyclic four-operator negative meron core with its
            # state-valid q=4 mirrors, preserve the remaining path context, and
            # then test all output cuts at the original x0.
            core = rotated[:4]
            entry_state = rotated_states[0]
            if rotated_states[4] == entry_state and (entry_state, core) in q4_negative:
                a, b, c, d = core
                channels = [(a + b + b + a), (d + c + c + d)]
                if a + b in NONLOCAL:
                    channels.extend((a + b + a + b, b + a + b + a))
                if c + d in NONLOCAL:
                    channels.extend((c + d + c + d, d + c + d + c))
                for mirror in dict.fromkeys(channels):
                    if (entry_state, mirror) not in q4_positive:
                        continue
                    check(source, "factorized_q4", cut, rotated, "core", core,
                          mirror + rotated[4:], f"q4_mirror={mirror}; entry={entry_state}")

            halves = (("P", rotated[:H]), ("Q", rotated[H:]))
            p, qhalf = halves[0][1], halves[1][1]
            check(source, "regular_midpoint", cut, rotated, "P", p, p + p[::-1])
            check(source, "regular_midpoint", cut, rotated, "Q", qhalf, qhalf[::-1] + qhalf)

            for half_name, half in halves:
                if len(set(half)) < ANTI_MIN_UNIQUE:
                    continue
                anti_eligible_halves += 1
                for i in range(H):
                    for j in range(i + 1, H):
                        a, b = half[i], half[j]
                        if a + b not in NONLOCAL:
                            continue
                        anti_pair_tests += 1
                        remainder = "".join(symbol for index, symbol in enumerate(half) if index not in (i, j))
                        for orientation, pair in (("ab", a + b), ("ba", b + a)):
                            # Anti-mirror the nonlocal pair; reflect the rest of the half regularly.
                            base_word = pair + pair + remainder + remainder[::-1]
                            check(source, "anti_midpoint", cut, rotated, half_name, half, base_word,
                                  f"pair={a+b}; orientation={orientation}; remainder={remainder}")

    def merge(*groups):
        result = defaultdict(set)
        for source in negatives:
            for group in groups:
                result[source].update(group.get(source, set()))
        return result

    graphs = {"factorized_q4_only": factorized,
              "regular_midpoint_only": regular,
              "factorized_plus_regular_midpoint": merge(factorized, regular),
              "factorized_regular_plus_gated_anti": merge(factorized, regular, anti),
              "gated_anti_only": anti}
    matches = {name: max_matching(graph, negatives) for name, graph in graphs.items()}
    assignments = []
    for mode, mapping in matches.items():
        for source, target in sorted(mapping.items()):
            assignments.append({"mode": mode, "x0": source[0], "negative_sq": source[1],
                                "positive_sq": target[1], "negative_abs_weight": negatives[source],
                                "positive_weight": positives[target]})

    final_graph = graphs["factorized_regular_plus_gated_anti"]
    unmatched = []
    for source in sorted(set(negatives) - set(matches["factorized_regular_plus_gated_anti"])):
        targets = sorted(final_graph.get(source, set()))
        unmatched.append({"x0": source[0], "negative_sq": source[1], "negative_abs_weight": negatives[source],
                          "factorized_candidate_count": len(factorized[source]),
                          "regular_candidate_count": len(regular[source]), "anti_candidate_count": len(anti[source]),
                          "union_candidate_count": len(targets), "positive_candidates": "|".join(t[1] for t in targets)})

    write_csv(EDGES, valid_rows)
    write_csv(REJECTED, rejected_rows)
    write_csv(ASSIGNMENTS, assignments)
    write_csv(UNMATCHED, unmatched)

    factorized_positive = {target for targets in factorized.values() for target in targets}
    regular_positive = {target for targets in regular.values() for target in targets}
    anti_positive = {target for targets in anti.values() for target in targets}
    union_positive = factorized_positive | regular_positive | anti_positive
    report = [
        "# q=8 Factorized and Midpoint Mirror Endpoint-Orbit Exact Enumeration",
        "",
        "The q4 factorized mode scans all cyclic q8 windows for a state-closed negative q4 core, replaces that core with each state-valid q4 regular/anti mirror, preserves the remaining four-operator context, and tests all cyclic shifts of the resulting q8 word.",
        f"Midpoint anti-mirrors are enabled only when a half contains at least {ANTI_MIN_UNIQUE} distinct operator labels. For eligible halves, each nonlocal pair (`02`, `20`, `13`, `31`) is anti-mirrored as `abab`; the remaining half symbols are reflected regularly, then the full q8 word is cyclically shifted through all eight endpoints.",
        "Regular midpoint mirrors are generated for every cyclic source cut and output-shifted independently. The source `x0` remains fixed. Candidates count only when exact inventory contains a same-state positive q8 word with equal absolute weight.",
        "",
        "## Results",
        f"- Negative state configurations: {len(negatives)}",
        f"- Positive state configurations: {len(positives)}",
        f"- State-valid q4-core factorized mirror output orbits: {len(matches['factorized_q4_only'])}/{len(negatives)}",
        f"- Regular midpoint output orbits alone: {len(matches['regular_midpoint_only'])}/{len(negatives)}",
        f"- Factorized q4 mirrors plus regular midpoint output orbits: {len(matches['factorized_plus_regular_midpoint'])}/{len(negatives)}",
        f"- Plus gated anti-mirrors from either half: {len(matches['factorized_regular_plus_gated_anti'])}/{len(negatives)}",
        f"- Increment from gated anti-mirrors: {len(matches['factorized_regular_plus_gated_anti'])-len(matches['factorized_plus_regular_midpoint']):+d}",
        f"- Gated anti-midpoint alone: {len(matches['gated_anti_only'])}/{len(negatives)}",
        f"- Distinct positive configurations reachable: factorized={len(factorized_positive)}, regular={len(regular_positive)}, anti={len(anti_positive)}, union={len(union_positive)}",
        f"- Anti-eligible half instances: {anti_eligible_halves}; qualifying nonlocal-pair tests: {anti_pair_tests}",
        f"- Valid candidate records: {len(valid_rows)}; rejected shifts: {len(rejected_rows)}",
        f"- Unmatched negatives after combined pairing: {len(unmatched)}",
        "",
        "## Outputs",
        f"- `{EDGES.name}`: valid same-state positive candidates",
        f"- `{REJECTED.name}`: absent or wrong-weight candidates",
        f"- `{ASSIGNMENTS.name}`: maximum one-to-one assignments by mode",
        f"- `{UNMATCHED.name}`: remaining unmatched negatives",
    ]
    REPORT.write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()
