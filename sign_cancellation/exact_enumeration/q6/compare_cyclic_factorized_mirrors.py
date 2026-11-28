#!/usr/bin/env python3
"""Test cyclic rotations of exact factorized q=6 meron mirror outputs."""

import csv
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXACT = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
MERON_CANDIDATES = HERE / "q6_dressed_meron_mirror_candidates.csv"
MIDPOINT_EDGES = HERE / "q6_cyclic_midpoint_mirror_edges.csv"
REPORT = HERE / "q6_factorized_cyclic_mirror_report.md"
EDGES_OUT = HERE / "q6_factorized_cyclic_mirror_edges.csv"
ASSIGNMENTS_OUT = HERE / "q6_factorized_cyclic_mirror_assignments.csv"
UNMATCHED_OUT = HERE / "q6_factorized_cyclic_mirror_unmatched.csv"
REJECTED_OUT = HERE / "q6_factorized_cyclic_mirror_rejected.csv"


def number(value):
    return float(str(value).strip().replace(",", "."))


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


def max_matching(edges, source_mass):
    owner = {}

    def augment(source, seen):
        for target in sorted(edges.get(source, set())):
            if target in seen:
                continue
            seen.add(target)
            old = owner.get(target)
            if old is None or augment(old, seen):
                owner[target] = source
                return True
        return False

    for source in sorted(edges, key=lambda key: (len(edges[key]), -source_mass[key], key)):
        augment(source, set())
    return {source: target for target, source in owner.items()}


def main():
    exact = [row for row in read_csv(EXACT) if int(row["q"]) == 6]
    negative_mass = {
        (row["x0"], row["sq"].strip("[]")): abs(number(row["weight"]))
        for row in exact if row["sign"] == "negative"
    }
    positive_mass = {
        (row["x0"], row["sq"].strip("[]")): number(row["weight"])
        for row in exact if row["sign"] == "positive"
    }

    base_edges = defaultdict(set)
    cyclic_edges = defaultdict(set)
    midpoint_edges = defaultdict(set)
    rotated_rows, rejected_rows = [], []

    for row in read_csv(MERON_CANDIDATES):
        source = (row["x0"], row["negative_sq"])
        if source not in negative_mass:
            continue
        base_word = row["positive_q6_candidate"]
        base_key = (source[0], base_word)
        if row["exact_positive_inventory_hit"] == "True" and row["weight_matches_source_magnitude"] == "True":
            base_edges[source].add(base_key)

        # Rotate each generated, factorized mirror output as a whole. Keep x0
        # fixed and accept only exact same-state positive inventory entries.
        for k in range(6):
            rotated = base_word[k:] + base_word[:k]
            target = (source[0], rotated)
            if target not in positive_mass:
                rejected_rows.append({
                    "x0": source[0], "negative_sq": source[1], "base_mirror": base_word,
                    "rotation_k": k, "rotated_mirror": rotated,
                    "reason": "not_in_exact_positive_inventory", "inventory_weight": "",
                })
            elif abs(positive_mass[target] - negative_mass[source]) > 1e-8 * max(1.0, negative_mass[source]):
                rejected_rows.append({
                    "x0": source[0], "negative_sq": source[1], "base_mirror": base_word,
                    "rotation_k": k, "rotated_mirror": rotated,
                    "reason": "positive_weight_mismatch", "inventory_weight": positive_mass[target],
                })
            else:
                cyclic_edges[source].add(target)
                rotated_rows.append({
                    "x0": source[0], "negative_sq": source[1], "negative_mass": negative_mass[source],
                    "base_mirror": base_word, "rotation_k": k, "rotated_mirror": rotated,
                    "positive_weight": positive_mass[target],
                    "was_unshifted_candidate": rotated == base_word,
                })

    for row in read_csv(MIDPOINT_EDGES):
        source, target = (row["x0"], row["negative_sq"]), (row["x0"], row["mirror_word"])
        if source in negative_mass and target in positive_mass:
            midpoint_edges[source].add(target)

    variants = {
        "factorized_only": base_edges,
        "factorized_plus_cyclic_shifts": cyclic_edges,
        "factorized_plus_midpoint_mirrors": defaultdict(set),
        "factorized_plus_cyclic_shifts_plus_midpoint": defaultdict(set),
    }
    for source in negative_mass:
        variants["factorized_plus_midpoint_mirrors"][source].update(base_edges.get(source, set()))
        variants["factorized_plus_midpoint_mirrors"][source].update(midpoint_edges.get(source, set()))
        variants["factorized_plus_cyclic_shifts_plus_midpoint"][source].update(cyclic_edges.get(source, set()))
        variants["factorized_plus_cyclic_shifts_plus_midpoint"][source].update(midpoint_edges.get(source, set()))

    matches = {name: max_matching(edges, negative_mass) for name, edges in variants.items()}
    assignment_rows = []
    for name, assigned in matches.items():
        for source, target in sorted(assigned.items()):
            assignment_rows.append({
                "mode": name, "x0": source[0], "negative_sq": source[1],
                "positive_sq": target[1], "negative_abs_weight": negative_mass[source],
                "positive_weight": positive_mass[target],
            })

    unmatched_rows = []
    all_edges = variants["factorized_plus_cyclic_shifts_plus_midpoint"]
    for source in sorted(set(negative_mass) - set(matches["factorized_plus_cyclic_shifts_plus_midpoint"])):
        targets = sorted(all_edges.get(source, set()))
        unmatched_rows.append({
            "x0": source[0], "negative_sq": source[1], "negative_abs_weight": negative_mass[source],
            "factorized_candidates": len(base_edges.get(source, set())),
            "rotated_factorized_candidates": len(cyclic_edges.get(source, set())),
            "midpoint_candidates": len(midpoint_edges.get(source, set())),
            "union_candidates": len(targets), "positive_candidates": "|".join(target[1] for target in targets),
        })

    write_csv(EDGES_OUT, rotated_rows)
    write_csv(ASSIGNMENTS_OUT, assignment_rows)
    write_csv(UNMATCHED_OUT, unmatched_rows)
    write_csv(REJECTED_OUT, rejected_rows)

    base_reachable = {target for targets in base_edges.values() for target in targets}
    cyclic_reachable = {target for targets in cyclic_edges.values() for target in targets}
    mid_reachable = {target for targets in midpoint_edges.values() for target in targets}
    union_reachable = {target for targets in all_edges.values() for target in targets}
    lines = [
        "# q=6 Factorized Mirrors with Cyclic Shifts",
        "",
        "The test starts from the existing state-valid meron/anti-meron factorization candidates. Each full q=6 output word is rotated through all six cyclic shifts; the source `x0` is held fixed. A shifted output is accepted only when exact q=6 enumeration contains it as a positive closed walk with matching absolute weight.",
        "",
        "## One-to-one matching",
        f"- Factorized meron/anti-meron only: {len(matches['factorized_only'])}/384",
        f"- Factorized mirrors plus all cyclic output shifts: {len(matches['factorized_plus_cyclic_shifts'])}/384 (change {len(matches['factorized_plus_cyclic_shifts'])-len(matches['factorized_only']):+d})",
        f"- Factorized mirrors plus midpoint mirrors: {len(matches['factorized_plus_midpoint_mirrors'])}/384",
        f"- Both extensions together: {len(matches['factorized_plus_cyclic_shifts_plus_midpoint'])}/384",
        f"- Additional matches from cyclic shifts on top of midpoint+factorized: {len(matches['factorized_plus_cyclic_shifts_plus_midpoint'])-len(matches['factorized_plus_midpoint_mirrors']):+d}",
        "",
        "## Candidate coverage",
        f"- Distinct positive configs reachable before shifts: {len(base_reachable)}",
        f"- Distinct positive configs reachable from shifted factorized mirrors: {len(cyclic_reachable)}",
        f"- New positive configs opened by factorized output shifts: {len(cyclic_reachable-base_reachable)}",
        f"- Distinct positive configs reachable from midpoint mirrors: {len(mid_reachable)}",
        f"- Distinct positive configs reachable by the combined graph: {len(union_reachable)}",
        f"- Unmatched negatives after both extensions: {len(unmatched_rows)}",
        f"- Unmatched negatives with no valid candidate: {sum(not row['positive_candidates'] for row in unmatched_rows)}",
        "",
        "## Interpretation",
        "Cyclic output shifts test the factorized-mirror endpoint symmetry directly; they do not rotate/re-root the source before factorization. Invalid, zero, nonclosed, wrong-sign, or wrong-weight rotations are excluded by exact same-state positive inventory lookup.",
        "",
        "## Outputs",
        f"- `{EDGES_OUT.name}`: valid shifted factorized mirror candidates",
        f"- `{REJECTED_OUT.name}`: rejected rotations",
        f"- `{ASSIGNMENTS_OUT.name}`: maximum one-to-one assignments for each variant",
        f"- `{UNMATCHED_OUT.name}`: residual negative sources and their valid alternatives",
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
