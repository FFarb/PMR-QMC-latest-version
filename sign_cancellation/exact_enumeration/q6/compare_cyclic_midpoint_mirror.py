#!/usr/bin/env python3
"""Compare exact q=6 meron candidates with cyclic-midpoint mirror words."""

import csv
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXACT = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
MERON_CANDIDATES = HERE / "q6_dressed_meron_mirror_candidates.csv"
MIDPOINT_CHOICES = HERE / "q6_cyclic_midpoint_negative_choices.csv"
OUT_SUMMARY = HERE / "q6_cyclic_midpoint_mirror_comparison.md"
OUT_EDGES = HERE / "q6_cyclic_midpoint_mirror_edges.csv"
OUT_ASSIGNMENTS = HERE / "q6_cyclic_midpoint_mirror_assignments.csv"
OUT_REJECTIONS = HERE / "q6_cyclic_midpoint_mirror_rejected_candidates.csv"
OUT_UNMATCHED = HERE / "q6_cyclic_midpoint_mirror_unmatched_negatives.csv"


def num(value):
    return float(str(value).strip().replace(",", "."))


def load_csv(path):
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


def maximum_matching(edges, source_mass):
    ordered_sources = sorted(edges, key=lambda src: (len(edges[src]), -source_mass[src], src))
    owner = {}

    def augment(source, seen):
        for target in sorted(edges[source]):
            if target in seen:
                continue
            seen.add(target)
            previous = owner.get(target)
            if previous is None or augment(previous, seen):
                owner[target] = source
                return True
        return False

    for source in ordered_sources:
        augment(source, set())
    return {source: target for target, source in owner.items()}


def main():
    raw = [row for row in load_csv(EXACT) if int(row["q"]) == 6]
    negatives = {(row["x0"], row["sq"].strip("[]")): abs(num(row["weight"]))
                 for row in raw if row["sign"] == "negative"}
    positives = {(row["x0"], row["sq"].strip("[]")): num(row["weight"])
                 for row in raw if row["sign"] == "positive"}

    baseline_edges = defaultdict(set)
    for row in load_csv(MERON_CANDIDATES):
        if row["exact_positive_inventory_hit"] != "True" or row["weight_matches_source_magnitude"] != "True":
            continue
        src = (row["x0"], row["negative_sq"])
        target = (row["x0"], row["positive_q6_candidate"])
        if src in negatives and target in positives:
            baseline_edges[src].add(target)

    cyclic_edges = defaultdict(set)
    candidate_rows = []
    rejected_rows = []
    midpoint_words_by_source = defaultdict(set)
    for (x0, word), mass in negatives.items():
        for cut in range(6):
            rotated = word[cut:] + word[:cut]
            p, qhalf = rotated[:3], rotated[3:]
            mirrors = (("left", p + p[::-1]), ("right", qhalf[::-1] + qhalf))
            for side, mirror in mirrors:
                midpoint_words_by_source[(x0, word)].add(mirror)
                target = (x0, mirror)
                reason = ""
                if target not in positives:
                    reason = "not_in_exact_positive_inventory"
                elif abs(positives[target] - mass) > 1e-8 * max(1.0, mass):
                    reason = "positive_weight_mismatch"
                else:
                    cyclic_edges[(x0, word)].add(target)
                    candidate_rows.append({
                        "x0": x0, "negative_sq": word, "negative_mass": mass,
                        "cut": cut, "rotated_sq": rotated, "P": p, "Q": qhalf,
                        "mirror_side": side, "mirror_word": mirror,
                        "positive_weight": positives[target],
                        "baseline_meron_candidate": target in baseline_edges[(x0, word)],
                    })
                if reason:
                    rejected_rows.append({
                        "x0": x0, "negative_sq": word, "negative_mass": mass,
                        "cut": cut, "rotated_sq": rotated, "P": p, "Q": qhalf,
                        "mirror_side": side, "mirror_word": mirror,
                        "rejection_reason": reason,
                        "inventory_weight": positives.get(target, ""),
                    })

    union_edges = defaultdict(set)
    for source in negatives:
        union_edges[source].update(baseline_edges.get(source, set()))
        union_edges[source].update(cyclic_edges.get(source, set()))

    base_match = maximum_matching(baseline_edges, negatives)
    cyclic_match = maximum_matching(cyclic_edges, negatives)
    union_match = maximum_matching(union_edges, negatives)
    match_rows = []
    for mode, assignments in (("meron_only", base_match), ("midpoint_mirror_only", cyclic_match), ("union", union_match)):
        for source, target in sorted(assignments.items()):
            match_rows.append({
                "mode": mode, "x0": source[0], "negative_sq": source[1],
                "positive_sq": target[1], "negative_weight_abs": negatives[source],
                "positive_weight": positives[target],
            })

    baseline_positive = {target for targets in baseline_edges.values() for target in targets}
    cyclic_positive = {target for targets in cyclic_edges.values() for target in targets}
    midpoint_metrics = load_csv(MIDPOINT_CHOICES)
    fully_paired_midpoint = sum(row["status"] == "paired" for row in midpoint_metrics)
    unpaired_midpoint = sum(row["status"] == "unpaired" for row in midpoint_metrics)
    distinct_cyclic_edges = sum(len(targets) for targets in cyclic_edges.values())
    new_edges = {(src, dst) for src, dsts in cyclic_edges.items() for dst in dsts if dst not in baseline_edges.get(src, set())}

    write_csv(OUT_EDGES, candidate_rows)
    write_csv(OUT_ASSIGNMENTS, match_rows)
    write_csv(OUT_REJECTIONS, rejected_rows)
    unmatched_rows = []
    for source in sorted(set(negatives) - set(union_match)):
        targets = sorted(union_edges.get(source, set()))
        unmatched_rows.append({
            "x0": source[0], "negative_sq": source[1],
            "negative_weight_abs": negatives[source],
            "meron_candidate_count": len(baseline_edges.get(source, set())),
            "midpoint_candidate_count": len(cyclic_edges.get(source, set())),
            "union_candidate_count": len(targets),
            "positive_candidates": "|".join(target[1] for target in targets),
        })
    write_csv(OUT_UNMATCHED, unmatched_rows)

    baseline_001221 = next((src for src, target in base_match.items() if target == ("0101", "001221")), None)
    union_001221 = next((src for src, target in union_match.items() if target == ("0101", "001221")), None)

    lines = [
        "# q=6 Cyclic-Midpoint Mirrors vs Meron Pairing",
        "",
        "## Method",
        "For every negative q=6 `(x0, sq)`, rotate `sq` through all six cuts, split each rotation 3+3 as `P|Q`, then try exact mirror words `P+reverse(P)` and `reverse(Q)+Q`. A candidate counts only if the exact inventory contains a positive word at the same `x0` with the same absolute weight. The comparison uses maximum-cardinality one-to-one matching.",
        "",
        "This differs from cyclic-midpoint signature inventory: here each candidate is an explicit q=6 word, not a pooled count family.",
        "",
        "## Results",
        f"- Negative state configurations: {len(negatives)}",
        f"- Positive state configurations: {len(positives)}",
        f"- Existing meron candidate edges: {sum(map(len, baseline_edges.values()))}",
        f"- Valid cyclic-midpoint mirror edges: {distinct_cyclic_edges}",
        f"- New source-to-positive edges added by midpoint mirrors: {len(new_edges)}",
        f"- Positive words reachable by meron candidates: {len(baseline_positive)}",
        f"- Positive words reachable by midpoint mirrors: {len(cyclic_positive)}",
        f"- Overlap of reachable positive words: {len(baseline_positive & cyclic_positive)}",
        f"- Distinct positive words reachable by the union: {len(baseline_positive | cyclic_positive)}",
        f"- Maximum one-to-one matches, meron only: {len(base_match)}/{len(negatives)}",
        f"- Maximum one-to-one matches, midpoint mirrors only: {len(cyclic_match)}/{len(negatives)}",
        f"- Maximum one-to-one matches, union: {len(union_match)}/{len(negatives)}",
        f"- Increment from adding midpoint mirror edges to meron graph: {len(union_match)-len(base_match)}",
        f"- Negatives left unmatched by union: {len(unmatched_rows)}; unmatched sources with no candidate edge: {sum(not row['positive_candidates'] for row in unmatched_rows)}",
        f"- At x0=0101, exact positive 001221 assignment changes from `{baseline_001221[1] if baseline_001221 else 'unmatched'}` to `{union_001221[1] if union_001221 else 'unmatched'}` after adding midpoint mirrors",
        f"- Cyclic-midpoint family-inventory fully paired rows: {fully_paired_midpoint}/{len(midpoint_metrics)}; unpaired rows: {unpaired_midpoint}",
        "",
        "## Interpretation",
        "The family-inventory fully-paired row count is mass-capacity based and must not be read as a one-to-one path matching count. The direct-word matching counts above are comparable to the exact meron one-to-one matching. Any midpoint mirror candidate absent from the exact positive inventory is listed as rejected; absent means it is zero, not closed, or not present as a positive same-state word under this exact enumeration.",
        "",
        "## Files",
        f"- `{OUT_EDGES.name}`: valid exact midpoint mirror edges and cuts",
        f"- `{OUT_REJECTIONS.name}`: generated mirrors missing from exact positive inventory",
        f"- `{OUT_ASSIGNMENTS.name}`: selected maximum one-to-one assignments for each mode",
        f"- `{OUT_UNMATCHED.name}`: sources still unmatched after combining both candidate families",
    ]
    OUT_SUMMARY.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
