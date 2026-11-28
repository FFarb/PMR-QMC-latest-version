import csv
import re
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
DETAILS = HERE / "q6_dressed_meron_mirror_candidates.csv"
SUMMARY = HERE / "q6_dressed_meron_mirror_summary.txt"
GREEDY_PAIRS = HERE / "q6_dressed_meron_greedy_pairs.csv"
GREEDY_UNUSED = HERE / "q6_dressed_meron_greedy_positive_unused.csv"
NONLOCAL_PAIRS = {"02", "20", "13", "31"}


def physical(word):
    return word


def state_trace(row):
    return re.findall(r"z\d+=([01]+)", row["state_trace"])


def mirror_cores(word):
    a, b, c, d = word
    result = [("regular_left", a + b + b + a), ("regular_right", d + c + c + d)]
    if a + b in NONLOCAL_PAIRS:
        result.extend((("anti_left_1", a + b + a + b), ("anti_left_2", b + a + b + a)))
    if c + d in NONLOCAL_PAIRS:
        result.extend((("anti_right_1", c + d + c + d), ("anti_right_2", d + c + d + c)))
    return list(dict.fromkeys(result))


def factorizations(row, q4_negative):
    word = row["sq"].strip("[]")
    trace = state_trace(row)
    found = []
    for slot in range(5):
        if word[slot] != word[slot + 1] or trace[slot] != trace[slot + 2]:
            continue
        core = word[:slot] + word[slot + 2 :]
        if (row["x0"], core) in q4_negative:
            found.append(("internal", core, word[slot], slot, row["x0"], trace[slot]))
    if word[0] == word[5] and trace[1] == trace[5]:
        core = word[1:5]
        entry = trace[1]
        if (entry, core) in q4_negative:
            found.append(("cyclic_boundary", core, word[0], "boundary", entry, entry))
    return found


def read_rows():
    with SOURCE.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def main():
    rows = read_rows()
    q4 = [row for row in rows if int(row["q"]) == 4]
    q6 = [row for row in rows if int(row["q"]) == 6]
    q4_negative = {
        (row["x0"], row["sq"].strip("[]"))
        for row in q4
        if row["sign"] == "negative"
    }
    q4_positive = {}
    q6_positive = {}
    for row in q4:
        if row["sign"] == "positive":
            q4_positive[(row["x0"], row["sq"].strip("[]"))] = row
    for row in q6:
        if row["sign"] == "positive":
            q6_positive[(row["x0"], row["sq"].strip("[]"))] = row

    negative_sources = [row for row in q6 if row["sign"] == "negative"]
    candidate_rows = []
    source_weights = {}
    factorization_counts = defaultdict(int)
    for source in negative_sources:
        source_word_code = source["sq"].strip("[]")
        source_word = source_word_code
        source_key = (source["x0"], source_word)
        source_weights[source_key] = abs(float(source["weight"]))
        decomps = factorizations(source, q4_negative)
        factorization_counts["sources_with_decomposition"] += bool(decomps)
        factorization_counts["decomposition_instances"] += len(decomps)
        factorization_counts["sources_with_multiple_decompositions"] += len(decomps) > 1
        factorization_counts["sources_with_multiple_cores"] += len({item[1] for item in decomps}) > 1
        for decomposition_id, (kind, core_code, pair_code, slot, core_entry, anchor) in enumerate(decomps):
            core = core_code
            pair = pair_code
            for channel, mirror in mirror_cores(core):
                q4_row = q4_positive.get((core_entry, mirror))
                if q4_row is None:
                    continue
                mirror_trace = state_trace(q4_row)
                if kind == "cyclic_boundary":
                    if mirror_trace[0] != anchor:
                        continue
                    placements = [("anchor_preserving", "boundary", True)]
                else:
                    compatible_slots = [i for i, state in enumerate(mirror_trace) if state == anchor]
                    placements = []
                    if compatible_slots:
                        chosen_slot = slot if isinstance(slot, int) and slot in compatible_slots else compatible_slots[0]
                        placements.append(("anchor_preserving", chosen_slot, True))
                    placements.extend(("any_valid_slot", candidate_slot, candidate_slot in compatible_slots) for candidate_slot in range(5))
                for placement_mode, placement_slot, anchor_compatible in placements:
                    if kind == "cyclic_boundary":
                        target = pair + mirror + pair
                    else:
                        target = mirror[:placement_slot] + pair * 2 + mirror[placement_slot:]
                    target_key = (source["x0"], target)
                    positive_row = q6_positive.get(target_key)
                    pos_weight = float(positive_row["weight"]) if positive_row else None
                    source_abs = abs(float(source["weight"]))
                    weight_match = positive_row is not None and abs(pos_weight - source_abs) <= 1e-8 * max(1.0, source_abs)
                    candidate_rows.append(
                        {
                            "x0": source["x0"],
                            "negative_sq": source_word,
                            "negative_weight": source["weight"],
                            "decomposition_id": decomposition_id,
                            "primary_decomposition": decomposition_id == 0,
                            "factorization": kind,
                            "q4_meron_core": core,
                            "inserted_pi": pair,
                            "source_slot": slot,
                            "anchor_state": anchor,
                            "mirror_channel": channel,
                            "positive_q4_mirror": mirror,
                            "placement_mode": placement_mode,
                            "placement_slot": placement_slot,
                            "anchor_compatible": anchor_compatible,
                            "positive_q6_candidate": target,
                            "exact_positive_inventory_hit": positive_row is not None,
                            "positive_weight": "" if pos_weight is None else pos_weight,
                            "weight_matches_source_magnitude": weight_match,
                        }
                    )

    # Maximum-cardinality one-to-one allocation using only exact-word candidates
    # whose sampled/exact q=6 weights match the source magnitude.
    def matching_for(details, placement_mode, primary_only=False):
        edges = defaultdict(list)
        for detail in details:
            if primary_only and not detail["primary_decomposition"]:
                continue
            if not detail["exact_positive_inventory_hit"] or not detail["weight_matches_source_magnitude"]:
                continue
            if placement_mode == "anchor_preserving" and detail["placement_mode"] != "anchor_preserving":
                continue
            source_key = (detail["x0"], detail["negative_sq"])
            target_key = (detail["x0"], detail["positive_q6_candidate"])
            if target_key not in edges[source_key]:
                edges[source_key].append(target_key)

        assigned_source_by_target = {}

        def augment(source_key, seen):
            for target_key in edges.get(source_key, []):
                if target_key in seen:
                    continue
                seen.add(target_key)
                previous = assigned_source_by_target.get(target_key)
                if previous is None or augment(previous, seen):
                    assigned_source_by_target[target_key] = source_key
                    return True
            return False

        matched = sum(augment((row["x0"], physical(row["sq"].strip("[]"))), set()) for row in negative_sources)
        return matched, assigned_source_by_target

    primary_anchor_match, primary_anchor_assignments = matching_for(candidate_rows, "anchor_preserving", True)
    all_anchor_match, all_anchor_assignments = matching_for(candidate_rows, "anchor_preserving")
    primary_any_match, primary_any_assignments = matching_for(candidate_rows, "any_valid_slot", True)
    all_any_match, all_any_assignments = matching_for(candidate_rows, "any_valid_slot")
    with DETAILS.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(candidate_rows[0]) if candidate_rows else [])
        if candidate_rows:
            writer.writeheader()
            writer.writerows(candidate_rows)

    any_hit = len({(detail["x0"], detail["negative_sq"]) for detail in candidate_rows if detail["exact_positive_inventory_hit"]})
    any_equal_weight = len({(detail["x0"], detail["negative_sq"]) for detail in candidate_rows if detail["exact_positive_inventory_hit"] and detail["weight_matches_source_magnitude"]})
    reachable_positive_keys = {
        (detail["x0"], detail["positive_q6_candidate"])
        for detail in candidate_rows
        if detail["exact_positive_inventory_hit"]
    }
    reachable_positive_weight = sum(float(q6_positive[key]["weight"]) for key in reachable_positive_keys)
    negative_absolute_weight = sum(abs(float(row["weight"])) for row in negative_sources)
    exact_candidate_hits = [detail for detail in candidate_rows if detail["exact_positive_inventory_hit"]]
    equal_weight_candidate_hits = [detail for detail in exact_candidate_hits if detail["weight_matches_source_magnitude"]]
    distinct_outputs_by_source = defaultdict(set)
    for detail in candidate_rows:
        if detail["exact_positive_inventory_hit"]:
            distinct_outputs_by_source[(detail["x0"], detail["negative_sq"])].add(detail["positive_q6_candidate"])
    output_count_histogram = defaultdict(int)
    for outputs in distinct_outputs_by_source.values():
        output_count_histogram[len(outputs)] += 1
    primary_rows = [detail for detail in candidate_rows if detail["primary_decomposition"]]
    primary_hit_sources = len({(detail["x0"], detail["negative_sq"]) for detail in primary_rows if detail["exact_positive_inventory_hit"]})
    primary_reachable = {
        (detail["x0"], detail["positive_q6_candidate"])
        for detail in primary_rows
        if detail["exact_positive_inventory_hit"]
    }
    primary_reachable_weight = sum(float(q6_positive[key]["weight"]) for key in primary_reachable)

    positive_inventory = {
        (row["x0"], row["sq"].strip("[]")): row
        for row in q6
        if row["sign"] == "positive"
    }
    source_mass = {
        (row["x0"], row["sq"].strip("[]")): abs(float(row["weight"]))
        for row in negative_sources
    }

    def greedy_pairs(primary_only):
        edges = defaultdict(set)
        for detail in candidate_rows:
            if primary_only and not detail["primary_decomposition"]:
                continue
            if not detail["exact_positive_inventory_hit"] or not detail["weight_matches_source_magnitude"]:
                continue
            edges[(detail["x0"], detail["negative_sq"])].add(
                (detail["x0"], detail["positive_q6_candidate"])
            )
        target_degree = defaultdict(int)
        for targets in edges.values():
            for target in targets:
                target_degree[target] += 1
        source_order = sorted(
            source_mass,
            key=lambda key: (len(edges.get(key, set())), -source_mass[key], key[0], key[1]),
        )
        used_targets = set()
        assignments = []
        for source_key in source_order:
            options = sorted(
                (target for target in edges.get(source_key, set()) if target not in used_targets),
                key=lambda target: (target_degree[target], target[0], target[1]),
            )
            if not options:
                continue
            target_key = options[0]
            used_targets.add(target_key)
            assignments.append((source_key, target_key, len(edges[source_key])))
        return edges, assignments, used_targets

    greedy_results = {}
    pair_rows = []
    unused_rows = []
    for mode, primary_only in (("primary_factorization", True), ("all_factorizations", False)):
        edges, assignments, used_targets = greedy_pairs(primary_only)
        reachable = set().union(*edges.values()) if edges else set()
        greedy_results[mode] = {
            "edges": edges,
            "assignments": assignments,
            "used": used_targets,
            "reachable": reachable,
        }
        for source_key, target_key, option_count in assignments:
            pair_rows.append(
                {
                    "mode": mode,
                    "x0": source_key[0],
                    "negative_sq": source_key[1],
                    "negative_abs_weight": source_mass[source_key],
                    "chosen_positive_sq": target_key[1],
                    "positive_weight": float(positive_inventory[target_key]["weight"]),
                    "candidate_count": option_count,
                }
            )
        for target_key, positive_row in positive_inventory.items():
            if target_key in used_targets:
                continue
            candidate_sources = sorted(
                source_key[1]
                for source_key, targets in edges.items()
                if target_key in targets
            )
            unused_rows.append(
                {
                    "mode": mode,
                    "x0": target_key[0],
                    "positive_sq": target_key[1],
                    "positive_weight": positive_row["weight"],
                    "status": "reachable_but_not_chosen" if target_key in reachable else "no_generated_mirror_candidate",
                    "candidate_negative_words": "|".join(candidate_sources),
                }
            )

    with GREEDY_PAIRS.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(pair_rows[0]))
        writer.writeheader()
        writer.writerows(pair_rows)
    with GREEDY_UNUSED.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(unused_rows[0]))
        writer.writeheader()
        writer.writerows(unused_rows)

    summary = [
        "Exact q=6 dressed-meron mirror check",
        f"Negative state configurations: {len(negative_sources)}",
        f"Sources with q4-meron + Pi^2 factorization: {factorization_counts['sources_with_decomposition']}",
        f"Factorization instances (alternate slots counted): {factorization_counts['decomposition_instances']}",
        f"Sources with multiple valid factorizations: {factorization_counts['sources_with_multiple_decompositions']}",
        f"Sources with multiple distinct meron cores: {factorization_counts['sources_with_multiple_cores']}",
        f"Generated mirror candidates: {len(candidate_rows)}",
        f"Candidate words present in exact positive q6 inventory: {len(exact_candidate_hits)}",
        f"Inventory hits with weight equal to source magnitude: {len(equal_weight_candidate_hits)}",
        f"Sources with at least one exact same-x0 positive q6 hit: {any_hit}",
        f"Sources with at least one equal-weight positive hit: {any_equal_weight}",
        f"Distinct reachable positive state configurations (deduplicated): {len(reachable_positive_keys)}",
        f"Reachable positive weight: {reachable_positive_weight:.12f}",
        f"Primary-factorization reachable positive configurations: {len(primary_reachable)}",
        f"Primary-factorization reachable positive weight: {primary_reachable_weight:.12f}",
        f"Primary-factorization sources with a positive hit: {primary_hit_sources}",
        f"Total negative absolute weight: {negative_absolute_weight:.12f}",
        f"Distinct exact positive outputs per source: {dict(sorted(output_count_histogram.items()))}",
        f"Primary-only anchor-preserving one-to-one equal-weight matching: {primary_anchor_match}/{len(negative_sources)}",
        f"All-factorization anchor-preserving one-to-one equal-weight matching: {all_anchor_match}/{len(negative_sources)}",
        f"Primary-only any-slot one-to-one equal-weight matching: {primary_any_match}/{len(negative_sources)}",
        f"All-factorization any-slot one-to-one equal-weight matching: {all_any_match}/{len(negative_sources)}",
        f"Distinct positives used by all-factorization anchor match: {len(all_anchor_assignments)}",
        f"Distinct positives used by all-factorization any-slot match: {len(all_any_assignments)}",
        f"Greedy primary-factorization 1:1 assignments: {len(greedy_results['primary_factorization']['assignments'])}/{len(negative_sources)}",
        f"Greedy all-factorization 1:1 assignments: {len(greedy_results['all_factorizations']['assignments'])}/{len(negative_sources)}",
        f"Positive q6 state configurations total: {len(positive_inventory)}",
        f"All-factorization positives reachable by mirror candidates: {len(greedy_results['all_factorizations']['reachable'])}",
        f"All-factorization positive configurations left unused: {len(positive_inventory) - len(greedy_results['all_factorizations']['used'])}",
        f"Unused with a candidate but not selected: {sum(row['mode'] == 'all_factorizations' and row['status'] == 'reachable_but_not_chosen' for row in unused_rows)}",
        f"Unused with no generated mirror candidate: {sum(row['mode'] == 'all_factorizations' and row['status'] == 'no_generated_mirror_candidate' for row in unused_rows)}",
        "Mirror rule: code-label convention; abcd -> abba and dccd; add abab/baba for nonlocal pairs 02,20,13,31 in either half.",
        "Dressing policies: anchor-preserving reattachment uses a mirror-trace slot with the original anchor state; any-slot diagnostic allows every insertion slot. Cyclic-boundary insertions remain at the boundary.",
        "",
    ]
    SUMMARY.write_text("\n".join(summary), encoding="utf-8")
    print("\n".join(summary))
    print(f"Details: {DETAILS}")
    print(f"Greedy pairs: {GREEDY_PAIRS}")
    print(f"Unused positives: {GREEDY_UNUSED}")


if __name__ == "__main__":
    main()
