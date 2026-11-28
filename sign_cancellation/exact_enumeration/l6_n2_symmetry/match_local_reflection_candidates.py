#!/usr/bin/env python3
"""Exact bipartite matching audit for generated local-reflection partners."""

import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

sys.setrecursionlimit(100000)


def csv_rows(path):
    with path.open("r", newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def gzip_rows(path):
    with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def hopcroft_karp(adjacency):
    pair_left = {}
    pair_right = {}
    distance = {}

    def bfs():
        queue = deque()
        for left in adjacency:
            if left not in pair_left:
                distance[left] = 0
                queue.append(left)
            else:
                distance[left] = -1
        found = False
        while queue:
            left = queue.popleft()
            for right in adjacency[left]:
                mate = pair_right.get(right)
                if mate is None:
                    found = True
                elif distance[mate] < 0:
                    distance[mate] = distance[left] + 1
                    queue.append(mate)
        return found

    def dfs(left):
        for right in adjacency[left]:
            mate = pair_right.get(right)
            if mate is None or (distance.get(mate) == distance[left] + 1 and dfs(mate)):
                pair_left[left] = right
                pair_right[right] = left
                return True
        distance[left] = -1
        return False

    matched = 0
    while bfs():
        for left in adjacency:
            if left not in pair_left and dfs(left):
                matched += 1
    return pair_left, pair_right, matched


def run(data_dir):
    path_file = data_dir / "exact_closed_paths_L6_Nf2_q_le_10.csv.gz"
    candidate_file = data_dir / "local_reflection_all_candidates.csv.gz"
    positive_inventory = defaultdict(set)
    negative_inventory = defaultdict(set)
    for row in gzip_rows(path_file):
        q = int(row["q"])
        if q not in (6, 8, 10):
            continue
        key = (row["x0"], q)
        word = row["operator_word"]
        if int(row["fermion_sign"]) > 0:
            positive_inventory[key].add(word)
        else:
            negative_inventory[key].add(word)

    neighborhoods = defaultdict(lambda: defaultdict(set))
    edge_witness = defaultdict(list)
    invalid_candidate_targets = 0
    for row in gzip_rows(candidate_file):
        key = (row["x0"], int(row["q"]))
        left, right = row["source_word"], row["partner_word"]
        if right not in positive_inventory[key]:
            invalid_candidate_targets += 1
            continue
        neighborhoods[key][left].add(right)
        edge_witness[(key, left, right)].append((row["axis"], row["start"], row["end"], row["P_subword"], row["mirror_P_subword"]))

    summary = []
    matched_rows = []
    unmatched_rows = []
    for key in sorted(negative_inventory):
        x0, q = key
        adjacency_sets = neighborhoods[key]
        # Include negative rows with no candidate edge.
        adjacency = {left: sorted(adjacency_sets.get(left, set())) for left in sorted(negative_inventory[key])}
        pair_left, pair_right, matched = hopcroft_karp(adjacency)
        negatives = negative_inventory[key]
        positives = positive_inventory[key]
        total_edges = sum(len(v) for v in adjacency.values())
        signed_before = len(positives) - len(negatives)
        signed_after = len(positives) - matched
        summary.append({"x0": x0, "q": q, "negative_paths": len(negatives), "positive_paths": len(positives),
                        "candidate_edges": total_edges, "reachable_positive_targets": len(set().union(*adjacency.values())) if adjacency else 0,
                        "maximum_matching": matched, "unmatched_negative_paths": len(negatives) - matched,
                        "unmatched_positive_paths": len(positives) - matched,
                        "signed_sum_before": signed_before, "signed_sum_after": signed_after,
                        "signed_sum_preserved": int(signed_before == signed_after),
                        "all_negative_paths_match": int(matched == len(negatives)),
                        "matching_is_global_inventory_dependent": 1})
        for left, right in pair_left.items():
            witnesses = sorted(edge_witness[(key, left, right)])
            axis, start, end, psub, msub = witnesses[0]
            matched_rows.append({"x0": x0, "q": q, "negative_word": left, "positive_word": right,
                                "selected_reflection": axis, "start": start, "end": end,
                                "P_subword": psub, "mirror_P_subword": msub,
                                "alternative_witnesses": len(witnesses) - 1})
        for left in sorted(negatives - set(pair_left)):
            unmatched_rows.append({"x0": x0, "q": q, "unmatched_negative_word": left,
                                   "candidate_count": len(adjacency[left]),
                                   "candidate_positive_words": ";".join(adjacency[left][:20])})

    def write(path, rows):
        with path.open("w", newline="", encoding="utf-8") as f:
            fields = list(rows[0]) if rows else ["x0", "q", "unmatched_negative_word", "candidate_count", "candidate_positive_words"]
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    write(data_dir / "local_reflection_max_matching_by_sector.csv", summary)
    write(data_dir / "local_reflection_max_matching_edges.csv", matched_rows)
    write(data_dir / "local_reflection_max_matching_unmatched_negatives.csv", unmatched_rows)
    report_path = data_dir / "local_reflection_report.md"
    base_report = report_path.read_text(encoding="utf-8").split("\n## Maximum-Matching Existence Test\n", 1)[0]
    section = ["", "## Maximum-Matching Existence Test", "",
               "This is an offline exact diagnostic, not an O(1) sampler rule. It builds the bipartite graph from every valid local reflection candidate and computes maximum matching independently in each `(x0,q)` sector. A perfect left matching proves every negative has a distinct reachable positive within this candidate family; it does not prove that a local canonical selector can find that assignment incrementally.",
               "", "| q | negative paths | matched negatives | unmatched negatives | signed-sum sectors preserved / total | full negative matching / total |",
               "|---:|---:|---:|---:|---:|---:|"]
    for q in (6, 8, 10):
        rows = [r for r in summary if r["q"] == q]
        section.append(f"| {q} | {sum(r['negative_paths'] for r in rows)} | {sum(r['maximum_matching'] for r in rows)} | {sum(r['unmatched_negative_paths'] for r in rows)} | {sum(r['signed_sum_preserved'] for r in rows)}/{len(rows)} | {sum(r['all_negative_paths_match'] for r in rows)}/{len(rows)} |")
    section.extend(["", "The matching partitions its selected edges into three disjoint axis-labelled classes. Their positive endpoints are globally distinct by construction:", "",
                    "| q | R0 class | R1 class | R2 class | total pairs |", "|---:|---:|---:|---:|---:|"])
    for q in (6, 8, 10):
        counts = Counter(r["selected_reflection"] for r in matched_rows if int(r["q"]) == q)
        section.append(f"| {q} | {counts['R0']} | {counts['R1']} | {counts['R2']} | {sum(counts.values())} |")
    section.extend(["", f"Candidate windows targeting a non-positive or absent path: {invalid_candidate_targets}.", "",
                    "A shortest-window canonical rule fails already at q=8 in sector `x0=110000`: negative `L5 L4 L0 L5 L3 R5 L2 L1` selects positive `L5 L4 R1 R2 R4 R5 L2 L1` by R1 on slots [2,5), while negative `L5 L4 R1 L3 L1 L0 L2 L1` selects the same positive by R0 on [3,6). Both sources have alternatives, and the global matching routes them to distinct positives. Thus candidate existence and axis mask are insufficient; selection must resolve overlapping candidate-to-positive neighborhoods.",
                    "The minimum additional path-only information needed to resolve these overlaps has not been identified. Evidence through q=10 rules out candidate existence, the three-bit axis mask, and the tested shortest-window/axis-priority selectors as sufficient summaries; the exact matching currently uses full-sector inventory.",
                    "", "Matching edges and any unmatched negative counterexamples are in the corresponding CSV files. The maximum matching is inventory-global and is not itself an O(1), path-only sampler invariant.", ""])
    report_path.write_text(base_report + "\n".join(section), encoding="utf-8")
    print(f"[matching] sectors={len(summary)}; matched pairs={len(matched_rows):,}; unmatched negatives={len(unmatched_rows):,}; invalid candidate targets={invalid_candidate_targets}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    run(args.data_dir.resolve())


if __name__ == "__main__":
    main()
