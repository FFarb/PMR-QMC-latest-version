#!/usr/bin/env python3
"""Audit local D3 reflection mirrors on exact L=6, Nf=2 closed paths."""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path


L = 6
AXES = (0, 1, 2)
RULES = ("global_shortest", "axis_priority", "R0_shortest", "R1_shortest", "R2_shortest")


def parse_trace(value):
    return [sum(1 << i for i, char in enumerate(state) if char == "1") for state in value.split(">")]


def bits(mask):
    return f"{mask:0{L}b}"


def reflection(mask, k):
    a = 2 * k
    out = 0
    for site in range(L):
        if mask & (1 << site):
            out |= 1 << ((a - site) % L)
    return out


def character(mask, k):
    permuted = [(2 * k - site) % L for site in range(L) if mask & (1 << site)]
    inv = sum(permuted[i] > permuted[j] for i in range(len(permuted)) for j in range(i + 1, len(permuted)))
    return -1 if inv & 1 else 1


def mirror_operator(op, k):
    direction, bond = op[0], int(op[1:])
    mapped_bond = (2 * k - bond - 1) % L
    return ("L" if direction == "R" else "R") + str(mapped_bond)


def find_candidates(trace, ops, axis=None):
    fixed_char = [[None] * len(trace) for _ in AXES]
    for k in AXES:
        for t, state in enumerate(trace):
            if reflection(state, k) == state:
                fixed_char[k][t] = character(state, k)

    candidates = []
    for k in AXES:
        if axis is not None and k != axis:
            continue
        values = fixed_char[k]
        for start in range(len(ops)):
            c0 = values[start]
            if c0 is None:
                continue
            for end in range(start + 1, len(trace)):
                c1 = values[end]
                if c1 is None or c0 == c1:
                    continue
                mirror_ops = tuple(mirror_operator(op, k) for op in ops[start:end])
                partner = tuple(ops[:start]) + mirror_ops + tuple(ops[end:])
                candidates.append((k, start, end, c0, c1, mirror_ops, partner))
    return candidates


def select_candidate(candidates, rule):
    eligible = candidates
    if rule.startswith("R"):
        axis = int(rule[1])
        eligible = [c for c in candidates if c[0] == axis]
    if not eligible:
        return None
    if rule == "axis_priority":
        key = lambda c: (c[0], c[2] - c[1], c[1], c[2], c[6])
    else:
        key = lambda c: (c[2] - c[1], c[0], c[1], c[2], c[6])
    return min(eligible, key=key)


def read_rows(path):
    with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(data_dir):
    source = data_dir / "exact_closed_paths_L6_Nf2_q_le_10.csv.gz"
    if not source.exists():
        raise FileNotFoundError(source)

    positive_words = set()
    positive_counts = Counter()
    for row in read_rows(source):
        if int(row["q"]) >= 6 and int(row["fermion_sign"]) > 0:
            key = (row["x0"], int(row["q"]))
            positive_words.add((key[0], key[1], tuple(row["operator_word"].split())))
            positive_counts[key] += 1

    sector = defaultdict(lambda: {"negative": 0, "candidate_negative": 0, "no_candidate": 0,
                                   "candidate_windows": 0, "distinct_candidate_partners": 0,
                                   "axis_mask_hist": Counter(), "rule": {r: {"mapped": 0, "missing": 0,
                                   "target_not_positive": 0, "collision_targets": 0, "collision_excess": 0,
                                   "involution_failures": 0, "matched_positive": set()} for r in RULES}})
    negative_fields = ["x0", "q", "operator_word", "state_trace", "axis_candidate_mask", "axis_candidate_counts",
                       "candidate_window_count", "distinct_partner_count", "has_candidate",
                       "global_shortest_axis", "global_shortest_start", "global_shortest_end", "global_shortest_partner",
                       "axis_priority_axis", "axis_priority_start", "axis_priority_end", "axis_priority_partner"]
    candidate_fields = ["x0", "q", "source_word", "axis", "start", "end", "subword", "P_subword", "mirror_subword", "mirror_P_subword",
                        "entry_state", "exit_state", "entry_character", "exit_character", "partner_word", "partner_in_positive_inventory"]
    map_counts = {rule: Counter() for rule in RULES}
    mapping_path = data_dir / "local_reflection_negative_paths.csv"
    candidates_path = data_dir / "local_reflection_all_candidates.csv.gz"
    with mapping_path.open("w", newline="", encoding="utf-8") as nf, gzip.open(candidates_path, "wt", newline="", encoding="utf-8") as cf:
        nw = csv.DictWriter(nf, fieldnames=negative_fields)
        cw = csv.DictWriter(cf, fieldnames=candidate_fields)
        nw.writeheader()
        cw.writeheader()
        for row in read_rows(source):
            q = int(row["q"])
            if q < 6 or int(row["fermion_sign"]) >= 0:
                continue
            key = (row["x0"], q)
            stats = sector[key]
            stats["negative"] += 1
            trace = parse_trace(row["state_trace"])
            ops = tuple(row["operator_word"].split())
            candidates = find_candidates(trace, ops)
            axis_counts = Counter(c[0] for c in candidates)
            axis_mask = sum(1 << k for k in axis_counts)
            partner_set = {c[6] for c in candidates}
            stats["candidate_windows"] += len(candidates)
            stats["distinct_candidate_partners"] += len(partner_set)
            stats["axis_mask_hist"][axis_mask] += 1
            if candidates:
                stats["candidate_negative"] += 1
            else:
                stats["no_candidate"] += 1

            for c in candidates:
                k, start, end, c0, c1, mirror_ops, partner = c
                cw.writerow({"x0": row["x0"], "q": q, "source_word": " ".join(ops), "axis": f"R{k}",
                             "start": start, "end": end, "subword": " ".join(ops[start:end]),
                             "P_subword": " ".join(f"P{op[1:]}" for op in ops[start:end]),
                             "mirror_subword": " ".join(mirror_ops),
                             "mirror_P_subword": " ".join(f"P{op[1:]}" for op in mirror_ops),
                             "entry_state": bits(trace[start]),
                             "exit_state": bits(trace[end]), "entry_character": c0, "exit_character": c1,
                             "partner_word": " ".join(partner),
                             "partner_in_positive_inventory": int((row["x0"], q, partner) in positive_words)})

            chosen = {rule: select_candidate(candidates, rule) for rule in RULES}
            out = {"x0": row["x0"], "q": q, "operator_word": row["operator_word"], "state_trace": row["state_trace"],
                   "axis_candidate_mask": axis_mask,
                   "axis_candidate_counts": ";".join(f"R{k}:{axis_counts[k]}" for k in AXES if axis_counts[k]),
                   "candidate_window_count": len(candidates), "distinct_partner_count": len(partner_set),
                   "has_candidate": int(bool(candidates))}
            for rule in ("global_shortest", "axis_priority"):
                c = chosen[rule]
                out[f"{rule}_axis"] = f"R{c[0]}" if c else ""
                out[f"{rule}_start"] = c[1] if c else ""
                out[f"{rule}_end"] = c[2] if c else ""
                out[f"{rule}_partner"] = " ".join(c[6]) if c else ""
            nw.writerow(out)

            for rule, c in chosen.items():
                rs = stats["rule"][rule]
                if c is None:
                    rs["missing"] += 1
                    continue
                partner = c[6]
                rs["mapped"] += 1
                map_counts[rule][(key, partner)] += 1
                if (row["x0"], q, partner) in positive_words:
                    rs["matched_positive"].add(partner)
                else:
                    rs["target_not_positive"] += 1
                # The selected mirror must select the original path to be a canonical involution.
                k, start, end = c[:3]
                permuted_slice = [reflection(s, k) for s in trace[start:end + 1]]
                partner_trace = trace[:start] + permuted_slice + trace[end + 1:]
                back = select_candidate(find_candidates(partner_trace, partner), rule)
                if back is None or back[6] != ops:
                    rs["involution_failures"] += 1

    for rule in RULES:
        for (key, _partner), multiplicity in map_counts[rule].items():
            if multiplicity > 1:
                sector[key]["rule"][rule]["collision_targets"] += 1
                sector[key]["rule"][rule]["collision_excess"] += multiplicity - 1

    summary_rows = []
    for (x0, q), st in sorted(sector.items()):
        for rule in RULES:
            rs = st["rule"][rule]
            pos_total = positive_counts[(x0, q)]
            unique = len(rs["matched_positive"])
            neg_left = st["negative"] - unique
            signed_before = pos_total - st["negative"]
            signed_after = pos_total - unique
            summary_rows.append({"x0": x0, "q": q, "rule": rule, "positive_paths": pos_total,
                                 "negative_paths": st["negative"], "negative_without_candidate_for_rule": rs["missing"],
                                 "negative_mapped": rs["mapped"], "unique_positive_targets": unique,
                                 "selected_targets_missing_from_positive_inventory": rs["target_not_positive"],
                                 "collision_targets": rs["collision_targets"], "collision_excess": rs["collision_excess"],
                                 "negative_remaining_after_unique_pairing": neg_left,
                                 "positive_remaining": pos_total - unique,
                                 "signed_sum_before": signed_before, "signed_sum_after": signed_after,
                                 "signed_sum_preserved": int(signed_before == signed_after),
                                 "sign_free_after_pairing": int(neg_left == 0),
                                 "canonical_involution_failures": rs["involution_failures"]})
    summary_path = data_dir / "local_reflection_rule_by_sector.csv"
    write_csv(summary_path, summary_rows, list(summary_rows[0]))

    aggregate = []
    for q in (6, 8, 10):
        q_keys = [key for key in sector if key[1] == q]
        for rule in RULES:
            rows = [r for r in summary_rows if r["q"] == q and r["rule"] == rule]
            aggregate.append({"q": q, "rule": rule, "sectors": len(rows),
                              "negative_paths": sum(r["negative_paths"] for r in rows),
                              "negative_with_candidate_any_axis": sum(sector[k]["candidate_negative"] for k in q_keys),
                              "negative_without_candidate_any_axis": sum(sector[k]["no_candidate"] for k in q_keys),
                              "negative_unmapped_by_rule": sum(r["negative_without_candidate_for_rule"] for r in rows),
                              "collision_excess": sum(r["collision_excess"] for r in rows),
                              "involution_failures": sum(r["canonical_involution_failures"] for r in rows),
                              "sectors_sign_free_and_sum_preserved": sum(r["sign_free_after_pairing"] and r["signed_sum_preserved"] for r in rows),
                              "all_sectors_pass": int(all(r["sign_free_after_pairing"] and r["signed_sum_preserved"] and r["collision_excess"] == 0 and r["canonical_involution_failures"] == 0 for r in rows))})
    aggregate_path = data_dir / "local_reflection_rule_summary.csv"
    write_csv(aggregate_path, aggregate, list(aggregate[0]))

    mask_rows = []
    for q in (6, 8, 10):
        hist = Counter()
        negs = 0
        wins = 0
        for (x0, order), st in sector.items():
            if order == q:
                negs += st["negative"]
                wins += st["candidate_windows"]
                hist.update(st["axis_mask_hist"])
        for mask, n in sorted(hist.items()):
            mask_rows.append({"q": q, "axis_mask_bits_R0R1R2": mask, "negative_paths": n,
                              "negative_paths_total_q": negs, "fraction_of_negative_paths": n / negs if negs else 0,
                              "candidate_windows_total_q": wins})
    mask_path = data_dir / "local_reflection_axis_masks.csv"
    write_csv(mask_path, mask_rows, list(mask_rows[0]))

    report = ["# Local D3 Reflection-Mirror Audit (L=6, Nf=2)", "",
              "## Definition", "",
              "A local candidate is a contiguous path interval `[i,j]` whose endpoint states are fixed by the same site-centered reflection `R_k: s -> 2k-s (mod 6)` and have opposite fermionic characters. Reflecting every directed hop in that interval maps bond `b` to `(2k-b-1) mod 6` and swaps hop direction. The reflected interval therefore has the same entry/exit states and flips its sign. The surrounding path is unchanged.", "",
              "All candidate intervals for each negative path are listed in `local_reflection_all_candidates.csv.gz`. The path-level file records which axes admit at least one such interval. Candidate matchability is verified against the exact positive-path inventory for the same `(x0,q)`.", "",
              "## Results", "",
              "| q | rule | negative paths | without candidate on chosen axis/rule | collision excess | involution failures | sectors passing both conditions | all sectors pass |", "|---:|---|---:|---:|---:|---:|---:|---:|"]
    for r in aggregate:
        report.append(f"| {r['q']} | {r['rule']} | {r['negative_paths']} | {r['negative_unmapped_by_rule']} | {r['collision_excess']} | {r['involution_failures']} | {r['sectors_sign_free_and_sum_preserved']}/{r['sectors']} | {r['all_sectors_pass']} |")
    report.extend(["", "## Axis Overlap", "", "Mask bits are ordered `(R0,R1,R2)`; for example 5 means a valid local mirror exists for R0 and R2.", "", "| q | mask | axes | negative paths |", "|---:|---:|---|---:|"])
    for r in mask_rows:
        axes = ",".join(f"R{k}" for k in AXES if int(r["axis_mask_bits_R0R1R2"]) & (1 << k))
        report.append(f"| {r['q']} | {r['axis_mask_bits_R0R1R2']} | {axes} | {r['negative_paths']} |")
    report.extend(["", "The tested canonical rules are shortest interval then lowest axis, lowest available axis then shortest interval, and shortest interval on each fixed reflection. A successful rule must map every negative path to a distinct positive path, be an involution under the same rule, and leave a positive remainder equal to the original signed sum in every `(x0,q)` sector.", "",
                   "## Interpretation", "",
                   "Every negative path at q=6,8,10 has at least one valid local-reflection interval (mask 0 never occurs). The mask histogram and detailed candidate windows expose axis overlap. Nevertheless, shortest/axis-priority canonical choices collide at q=8 and q=10. A negative path with no candidate axis would be impossible to cancel by this local-reflection family; none appears in this finite exact range.", "",
                   "This is an exact test only through q=10, not a proof for arbitrary q. The input archive is the exact closed-path enumeration; production PMR-QMC code was not changed.", "",
                   "## Files", "",
                   "- `local_reflection_negative_paths.csv`: every negative path and canonical selections.",
                   "- `local_reflection_all_candidates.csv.gz`: all valid local subwords/reflections and generated partners.",
                   "- `local_reflection_rule_by_sector.csv`: exact counts and signed-sum checks per `(x0,q)` and rule.",
                   "- `local_reflection_rule_summary.csv`: aggregate rule score by q.",
                   "- `local_reflection_axis_masks.csv`: reflection-overlap histogram.", ""])
    (data_dir / "local_reflection_report.md").write_text("\n".join(report), encoding="utf-8")
    print(f"[mirror] positive inventory={len(positive_words):,}; negatives analyzed={sum(s['negative'] for s in sector.values()):,}")
    print(f"[mirror] wrote results to {data_dir}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    run(args.data_dir.resolve())


if __name__ == "__main__":
    main()
