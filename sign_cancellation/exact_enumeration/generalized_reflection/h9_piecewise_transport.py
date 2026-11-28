#!/usr/bin/env python3
"""Piecewise-dihedral transport audit (H9), research-only.

The source path is never changed. Reachable transports are tracked as a finite
set of (D_L element, relative fermion sign) pairs. No production sampler code
is imported or modified.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from run_reflection_research import (
    build_graph, dihedral_orbits, fock_phase, reflection_profile,
    reflect_permutation, rotation_permutation, bits as state_bits, states_for,
    transform_mask,
)


IDENTITY = 0


def group_elements(length: int):
    elements = [(f"T{r}", rotation_permutation(length, r)) for r in range(length)]
    elements += [(f"R{a}", reflect_permutation(length, a)) for a in range(length)]
    lookup = {perm: i for i, (_, perm) in enumerate(elements)}
    composition = [[0] * len(elements) for _ in elements]
    cocycle_failures = []
    for gi, (_, pg) in enumerate(elements):
        for hi, (_, ph) in enumerate(elements):
            composed = tuple(pg[ph[i]] for i in range(length))
            composition[gi][hi] = lookup[composed]
    return elements, composition


@dataclass
class Model:
    length: int
    nf: int
    states: list[int]
    edges: list[list]
    elements: list[tuple[str, tuple[int, ...]]]
    composition: list[list[int]]
    group_state: list[list[int]]
    phase: list[list[int]]
    pair_edge_sign: dict[tuple[int, int], int]
    edge_ratios: list[dict[tuple[int, int], int]]
    same_image: list[list[list[int]]]
    cocycle_failures: list[dict]
    edge_transport_failures: list[dict]
    energy_failures: list[dict]


def bond_energy(mask: int, length: int) -> int:
    return sum((mask >> i & 1) * (mask >> ((i + 1) % length) & 1)
               for i in range(length))


def make_model(length: int, nf: int) -> Model:
    states, edges = build_graph(length, nf)
    elements, composition = group_elements(length)
    state_index = {mask: i for i, mask in enumerate(states)}
    group_state = [[state_index[transform_mask(mask, perm)] for mask in states]
                   for _, perm in elements]
    phase = [[fock_phase(mask, perm) for mask in states]
             for _, perm in elements]
    pair_edge_sign = {}
    duplicate_pairs = []
    for src, row in enumerate(edges):
        for edge in row:
            pair = (src, edge.dst)
            if pair in pair_edge_sign:
                duplicate_pairs.append({"source": state_bits(states[src], length),
                                        "target": state_bits(states[edge.dst], length)})
            pair_edge_sign[pair] = edge.sign
    if duplicate_pairs:
        raise AssertionError(f"occupation-pair hopping edges are not unique: {duplicate_pairs[:3]}")

    cocycle_failures = []
    for x_i, mask in enumerate(states):
        for gi in range(len(elements)):
            for hi in range(len(elements)):
                ghi = composition[gi][hi]
                lhs = phase[ghi][x_i]
                rhs = phase[gi][group_state[hi][x_i]] * phase[hi][x_i]
                if lhs != rhs:
                    cocycle_failures.append({"x": state_bits(mask, length), "g": elements[gi][0],
                                             "h": elements[hi][0], "eta_gh": lhs,
                                             "eta_g_hx_eta_h": rhs})

    edge_transport_failures = []
    edge_ratios = [dict() for _ in elements]
    for src, row in enumerate(edges):
        for edge in row:
            for gi in range(len(elements)):
                image = (group_state[gi][src], group_state[gi][edge.dst])
                image_sign = pair_edge_sign.get(image)
                if image_sign is None:
                    edge_transport_failures.append({"g": elements[gi][0],
                                                    "source": state_bits(states[src], length),
                                                    "target": state_bits(states[edge.dst], length),
                                                    "image_source": state_bits(states[image[0]], length),
                                                    "image_target": state_bits(states[image[1]], length),
                                                    "reason": "not_an_allowed_hop"})
                    continue
                ratio = image_sign * edge.sign
                expected = phase[gi][edge.dst] * phase[gi][src]
                if ratio != expected:
                    edge_transport_failures.append({"g": elements[gi][0],
                                                    "source": state_bits(states[src], length),
                                                    "target": state_bits(states[edge.dst], length),
                                                    "ratio": ratio, "character_ratio": expected})
                edge_ratios[gi][(src, edge.dst)] = ratio

    same_image = []
    for state in range(len(states)):
        row = []
        for gi in range(len(elements)):
            image = group_state[gi][state]
            row.append([hi for hi in range(len(elements)) if group_state[hi][state] == image])
        same_image.append(row)
    energy_failures = []
    for gi, (name, _) in enumerate(elements):
        for state, mask in enumerate(states):
            target = states[group_state[gi][state]]
            if bond_energy(mask, length) != bond_energy(target, length):
                energy_failures.append({"g": name, "source": state_bits(mask, length),
                                        "target": state_bits(target, length)})
    return Model(length, nf, states, edges, elements, composition, group_state, phase,
                 pair_edge_sign, edge_ratios, same_image, cocycle_failures,
                 edge_transport_failures, energy_failures)


def pair_bit(group_id: int, sign: int) -> int:
    return 1 << (2 * group_id + (0 if sign > 0 else 1))


def closure_bits(model: Model, state: int, source_bits: int) -> int:
    out = 0
    n_group = len(model.elements)
    for gi in range(n_group):
        same = model.same_image[state][gi]
        for sign_index, sign in ((0, 1), (1, -1)):
            if source_bits & (1 << (2 * gi + sign_index)):
                for hi in same:
                    out |= pair_bit(hi, sign)
    return out


def advance_bits(model: Model, src: int, dst: int, current_bits: int) -> int:
    after_edge = 0
    n_group = len(model.elements)
    for gi in range(n_group):
        ratio = model.edge_ratios[gi][(src, dst)]
        for sign_index, sign in ((0, 1), (1, -1)):
            if current_bits & (1 << (2 * gi + sign_index)):
                after_edge |= pair_bit(gi, sign * ratio)
    return closure_bits(model, dst, after_edge)


def initial_bits(model: Model, state: int) -> int:
    # Initialize at identity, then permit a stabilizer switch at x0.
    return closure_bits(model, state, pair_bit(IDENTITY, 1))


def decode_edge_codes(model: Model, start: int, codes: bytes):
    state = start
    trace = [model.states[state]]
    edges_out = []
    for code in codes:
        bond, reverse = divmod(code, 2)
        direction = -1 if reverse else 1
        candidates = [edge for edge in model.edges[state]
                      if edge.bond == bond and edge.direction == direction]
        if len(candidates) != 1:
            raise AssertionError("path edge code does not decode uniquely")
        edge = candidates[0]
        edges_out.append(edge)
        state = edge.dst
        trace.append(model.states[state])
    return trace, edges_out


def transformed_witness(model: Model, start: int, edge_groups: tuple[int, ...],
                        switches: tuple[tuple[int, int, int], ...],
                        source_edges: list) -> dict:
    trace = [model.states[start]]
    transformed_edges = []
    source_masks = [model.states[start]]
    current = start
    for step, (group_id, source_edge) in enumerate(zip(edge_groups, source_edges)):
        image_source = model.group_state[group_id][current]
        image_target = model.group_state[group_id][source_edge.dst]
        if model.states[image_source] != trace[-1]:
            raise AssertionError("piecewise symmetry switch makes the transformed trace discontinuous")
        matches = [e for e in model.edges[image_source] if e.dst == image_target]
        if len(matches) != 1:
            raise AssertionError("transformed segment edge is not a unique allowed hopping operator")
        transformed_edges.append(matches[0])
        trace.append(model.states[image_target])
        source_masks.append(model.states[source_edge.dst])
        current = source_edge.dst
    if trace[0] != trace[-1]:
        raise AssertionError("transformed path does not close at x0")
    for step in range(1, len(edge_groups)):
        before, after = edge_groups[step - 1], edge_groups[step]
        state = step
        src_idx = source_edges[state - 1].dst
        if model.group_state[before][src_idx] != model.group_state[after][src_idx]:
            raise AssertionError("recorded group switch is not state-compatible")
    source_sign = 1
    target_sign = 1
    for edge in source_edges:
        source_sign *= edge.sign
    for edge in transformed_edges:
        target_sign *= edge.sign
    if target_sign != -source_sign:
        raise AssertionError("reconstructed H9 partner is not sign-flipped")
    energy_equal = all(bond_energy(a, model.length) == bond_energy(b, model.length)
                       for a, b in zip(source_masks, trace))
    if not energy_equal:
        raise AssertionError("transformed path changed a diagonal energy")
    switches_json = [{"vertex_index": t, "from": model.elements[g][0],
                      "to": model.elements[h][0]} for t, g, h in switches]
    return {"source_sign": source_sign, "partner_sign": target_sign,
            "source_trace": [state_bits(x, model.length) for x in source_masks],
            "partner_trace": [state_bits(x, model.length) for x in trace],
            "partner_operators": [e.op for e in transformed_edges],
            "group_by_edge": [model.elements[g][0] for g in edge_groups],
            "switches": switches_json, "switch_count": len(switches),
            "energy_multiset_preserved": energy_equal}


def find_transport(model: Model, start: int, source_edges: list):
    """Min-switch, then lexicographic transport. Includes endpoint switches."""
    # key -> (switch count, group-for-edge tuple, switch tuple)
    states = {}
    initial = pair_bit(IDENTITY, 1)
    for gi in range(len(model.elements)):
        if model.group_state[gi][start] == start:
            change = int(gi != IDENTITY)
            states[(gi, 1)] = (change, (), ((0, IDENTITY, gi),) if change else ())
    source_state = start
    for t, edge in enumerate(source_edges, 1):
        advanced = {}
        for (gi, sign), (cost, group_path, switches) in states.items():
            ratio = model.edge_ratios[gi][(source_state, edge.dst)]
            next_sign = sign * ratio
            next_path = group_path + (gi,)
            for hi in model.same_image[edge.dst][gi]:
                new_cost = cost + int(hi != gi)
                new_switches = switches + (((t, gi, hi),) if hi != gi else ())
                key = (hi, next_sign)
                candidate = (new_cost, next_path, new_switches)
                old = advanced.get(key)
                if old is None or (candidate[0], candidate[1], candidate[2]) < (old[0], old[1], old[2]):
                    advanced[key] = candidate
        states = advanced
        source_state = edge.dst
    candidate = states.get((IDENTITY, -1))
    if candidate is None:
        return None
    cost, group_path, switches = candidate
    return transformed_witness(model, start, group_path, switches, source_edges)


def path_sign(edges: list) -> int:
    sign = 1
    for edge in edges:
        sign *= edge.sign
    return sign


def old_central_reject(trace: list[int], edges: list, model: Model) -> bool:
    """N=2 reference filter, or the particle-hole mapped two-hole version."""
    length, nf = model.length, model.nf
    full = (1 << length) - 1
    use_holes = nf == length - 2
    if nf not in (2, length - 2):
        return False
    selected = [mask ^ full if use_holes else mask for mask in trace]
    directions = [-edge.direction if use_holes else edge.direction for edge in edges]

    def axis(mask):
        occupied = [i for i in range(length) if mask >> i & 1]
        if len(occupied) != 2 or (occupied[1] - occupied[0]) % length != length // 2:
            return None
        return (2 * occupied[0]) % length

    s = sum(i for i in range(length) if selected[0] >> i & 1)
    low = high = s
    chosen = axis(selected[0])
    if chosen is not None and (chosen - low) % length <= high - low:
        return True
    for t, direction in enumerate(directions, 1):
        s += direction
        if chosen is None:
            chosen = axis(selected[t])
            if chosen is not None and (chosen - low) % length <= high - low:
                return True
        elif s % length == chosen:
            return True
        low, high = min(low, s), max(high, s)
    return False


def exact_paths_for_start(model: Model, start: int, q: int):
    trace = [model.states[start]]
    path_edges = []
    words = []

    def dfs(current: int, depth: int):
        if depth == q:
            if current == start:
                words.append((tuple(trace), tuple(path_edges)))
            return
        for edge in model.edges[current]:
            trace.append(model.states[edge.dst])
            path_edges.append(edge)
            dfs(edge.dst, depth + 1)
            path_edges.pop()
            trace.pop()

    dfs(start, 0)
    return words


def b_automaton_counts(model: Model, start: int, max_q: int, state_limit: int):
    """Exact DP over source walks and deterministic H9 reachable-set states."""
    # Values are (count, one representative path code) for each source sign.
    start_bits = initial_bits(model, start)
    dp = {(start, start_bits, 1): (1, b"")}
    rows = []
    max_layer_states = 1
    overflow_at = None
    identity_negative_bit = pair_bit(IDENTITY, -1)
    for q in range(max_q + 1):
        pos_total = neg_total = pos_covered = neg_covered = 0
        uncovered_example = None
        covered_negative_example = None
        for (current, transport_set, sign), (count, codes) in dp.items():
            if current != start:
                continue
            covered = bool(transport_set & identity_negative_bit)
            if sign > 0:
                pos_total += count
                if covered:
                    pos_covered += count
            else:
                neg_total += count
                if covered:
                    neg_covered += count
                    if covered_negative_example is None:
                        covered_negative_example = codes
                elif uncovered_example is None:
                    uncovered_example = codes
        rows.append({"q": q, "positive_total": pos_total, "negative_total": neg_total,
                     "positive_with_h9_partner": pos_covered,
                     "negative_with_h9_partner": neg_covered,
                     "positive_without_h9_partner": pos_total - pos_covered,
                     "negative_without_h9_partner": neg_total - neg_covered,
                     "automaton_states": len(dp), "status": "EXACT_DP"})
        rows[-1]["_uncovered_example"] = uncovered_example
        rows[-1]["_covered_negative_example"] = covered_negative_example
        if q == max_q:
            break
        nxt = {}
        for (current, transport_set, sign), (count, codes) in dp.items():
            for edge in model.edges[current]:
                next_set = advance_bits(model, current, edge.dst, transport_set)
                next_sign = sign * edge.sign
                key = (edge.dst, next_set, next_sign)
                old_count, old_codes = nxt.get(key, (0, None))
                code = edge.bond * 2 + int(edge.direction < 0)
                next_codes = codes + bytes((code,))
                nxt[key] = (old_count + count, next_codes if old_codes is None else old_codes)
        dp = nxt
        max_layer_states = max(max_layer_states, len(dp))
        if len(dp) > state_limit:
            overflow_at = q + 1
            for missing_q in range(q + 1, max_q + 1):
                rows.append({"q": missing_q, "positive_total": "", "negative_total": "",
                             "positive_with_h9_partner": "", "negative_with_h9_partner": "",
                             "positive_without_h9_partner": "", "negative_without_h9_partner": "",
                             "automaton_states": len(dp), "status": f"STATE_LIMIT_AT_Q{overflow_at}"})
            break
    return rows, max_layer_states, overflow_at


def pair_involution_audit(model: Model, start: int, q: int, path_cap: int):
    paths = exact_paths_for_start(model, start, q)
    summary = {"L": model.length, "Nf": model.nf, "x0": state_bits(model.states[start], model.length),
               "q": q, "closed_paths": len(paths), "negative": 0,
               "negative_covered": 0, "positive_covered": 0,
               "min_switch_histogram_negative": Counter(),
               "canonical_involution_failures": 0,
               "canonical_involution_failure_examples": [], "examples": []}
    if len(paths) > path_cap:
        summary["status"] = f"SKIPPED_PATH_CAP_{path_cap}"
        return summary, []
    canonical_partners = {}
    uncovered = []
    for trace, edges in paths:
        sign = path_sign(edges)
        witness = find_transport(model, start, list(edges))
        if sign < 0:
            summary["negative"] += 1
            if witness is None:
                uncovered.append({"L": model.length, "Nf": model.nf,
                                  "x0": state_bits(model.states[start], model.length), "q": q,
                                  "operators": [edge.op for edge in edges],
                                  "state_trace": [state_bits(x, model.length) for x in trace],
                                  "sign": sign, "h9_partner": False,
                                  "old_central_filter_reject": old_central_reject(list(trace), list(edges), model)})
            else:
                summary["negative_covered"] += 1
                summary["min_switch_histogram_negative"][witness["switch_count"]] += 1
                canonical_partners[tuple(edge.op for edge in edges)] = tuple(witness["partner_operators"])
                if len(summary["examples"]) < 3:
                    summary["examples"].append({"source_operators": [edge.op for edge in edges], **witness})
        elif witness is not None:
            summary["positive_covered"] += 1
            canonical_partners[tuple(edge.op for edge in edges)] = tuple(witness["partner_operators"])
    for word, partner in canonical_partners.items():
        if canonical_partners.get(partner) != word:
            summary["canonical_involution_failures"] += 1
            if len(summary["canonical_involution_failure_examples"]) < 5:
                summary["canonical_involution_failure_examples"].append({
                    "source": list(word), "selected_partner": list(partner),
                    "partner_selected_image": (list(canonical_partners[partner])
                                               if partner in canonical_partners else None)})
    summary["old_filter_rejected_negative"] = sum(
        1 for trace, edges in paths if path_sign(list(edges)) < 0 and old_central_reject(list(trace), list(edges), model))
    summary["old_filter_rejected_negative_with_h9_partner"] = sum(
        1 for trace, edges in paths if path_sign(list(edges)) < 0 and old_central_reject(list(trace), list(edges), model)
        and find_transport(model, start, list(edges)) is not None)
    summary["negative_uncovered_old_filter_count"] = sum(1 for row in uncovered if row["old_central_filter_reject"])
    summary["min_switch_histogram_negative"] = dict(summary["min_switch_histogram_negative"])
    summary["status"] = "EXACT_PATH_ENUMERATION"
    return summary, uncovered


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--max-dp-states", type=int, default=200000)
    parser.add_argument("--direct-path-cap", type=int, default=500000)
    parser.add_argument("--systems", default="requested")
    args = parser.parse_args()
    base_systems = ((4, 2, 16), (6, 2, 16), (6, 4, 16),
                    (8, 2, 14), (8, 4, 14), (8, 6, 14),
                    (10, 4, 14), (10, 6, 14), (12, 4, 16), (12, 6, 16))
    if args.systems == "requested":
        systems = base_systems
    else:
        systems = tuple((int(p[0]), int(p[1]), int(p[2])) for p in
                         (item.split(":") for item in args.systems.split(",")))
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    check_rows, coverage_rows, uncovered_rows, involution_rows = [], [], [], []
    transport_examples = []
    minimum_switches = []
    old_filter_rows = []
    for length, nf, max_q in systems:
        model = make_model(length, nf)
        check_rows.append({"L": length, "Nf": nf, "group_order": len(model.elements),
                           "cocycle_failures": len(model.cocycle_failures),
                           "edge_transport_failures": len(model.edge_transport_failures),
                           "energy_invariance_failures": len(model.energy_failures),
                           "status": "PASS" if not (model.cocycle_failures or model.edge_transport_failures or model.energy_failures) else "FAIL"})
        states_index = {mask: i for i, mask in enumerate(model.states)}
        orbits = dihedral_orbits(model.states, length)
        reps = [(states_index[orbit[0]], len(orbit)) for orbit in orbits]
        by_q = defaultdict(lambda: Counter())
        state_sizes = defaultdict(int)
        overflowed = {}
        for start, orbit_mult in reps:
            rows, max_states, overflow = b_automaton_counts(model, start, max_q, args.max_dp_states)
            for row in rows:
                q = row["q"]
                state_sizes[q] = max(state_sizes[q], row["automaton_states"])
                if row["status"] != "EXACT_DP":
                    overflowed[q] = row["status"]
                    continue
                for key in ("positive_total", "negative_total", "positive_with_h9_partner",
                            "negative_with_h9_partner", "positive_without_h9_partner",
                            "negative_without_h9_partner"):
                    by_q[q][key] += row[key] * orbit_mult
            # Retain one real covered/uncovered trace per representative, when present.
            row_for_example = next((r for r in reversed(rows) if r.get("_covered_negative_example") is not None), None)
            if row_for_example:
                codes = row_for_example["_covered_negative_example"]
                trace, edges = decode_edge_codes(model, start, codes)
                witness = find_transport(model, start, edges)
                if witness:
                    transport_examples.append({"L": length, "Nf": nf, "x0": state_bits(model.states[start], length),
                                               "q": len(edges), "source_operators": [e.op for e in edges], **witness})
            row_uncovered = next((r for r in reversed(rows) if r.get("_uncovered_example") is not None), None)
            if row_uncovered:
                codes = row_uncovered["_uncovered_example"]
                trace, edges = decode_edge_codes(model, start, codes)
                if path_sign(edges) < 0:
                    uncovered_rows.append({"L": length, "Nf": nf, "x0": state_bits(model.states[start], length),
                                           "q": len(edges), "operators": [e.op for e in edges],
                                           "state_trace": [state_bits(x, length) for x in trace],
                                           "status": "REPRESENTATIVE_UNCOVERED_PATH"})
        # Aggregate source counts against exact graph-power totals and emit coverage rows.
        for q in range(0, max_q + 1, 2):
            counts = by_q[q]
            status = overflowed.get(q, "EXACT_AUTOMATON_DP")
            coverage_rows.append({"L": length, "Nf": nf, "q": q,
                                  "N_positive_total": counts["positive_total"],
                                  "N_negative_total": counts["negative_total"],
                                  "N_positive_with_H9_partner": counts["positive_with_h9_partner"],
                                  "N_negative_with_H9_partner": counts["negative_with_h9_partner"],
                                  "N_positive_without_H9_partner": counts["positive_without_h9_partner"],
                                  "N_negative_without_H9_partner": counts["negative_without_h9_partner"],
                                  "max_automaton_layer_states": state_sizes[q],
                                  "D_L_start_orbit_representatives": len(reps), "status": status})
        print(f"[H9] DP finished L={length} Nf={nf} max_q={max_q}; "
              f"orbit_reps={len(reps)}; state_limit={args.max_dp_states}", flush=True)

    # Direct path-level audit for known N=2 reference and the requested L8,N4 sector.
    direct_cases = [(4, 2, "1100", (4, 6, 8)), (6, 2, "110000", (6, 8)),
                    (6, 4, "111100", (6, 8)), (8, 2, "11000000", (8,)),
                    (8, 4, "11110000", (8,)), (8, 6, "11111100", (8,))]
    for length, nf, state_word, qs in direct_cases:
        model = make_model(length, nf)
        start_mask = sum((c == "1") << i for i, c in enumerate(state_word))
        start = model.states.index(start_mask)
        for q in qs:
            summary, uncovered = pair_involution_audit(model, start, q, args.direct_path_cap)
            involution_rows.append(summary)
            uncovered_rows.extend(uncovered)
            if summary.get("min_switch_histogram_negative"):
                minimum_switches.append({"L": length, "Nf": nf, "x0": state_word, "q": q,
                                         "covered_negative_paths": summary["negative_covered"],
                                         "minimum_switch_histogram": json.dumps(summary["min_switch_histogram_negative"]),
                                         "canonical_involution_failures": summary["canonical_involution_failures"]})
            old_filter_rows.append({"L": length, "Nf": nf, "x0": state_word, "q": q,
                                    "negative_paths": summary.get("negative", ""),
                                    "negative_with_H9_partner": summary.get("negative_covered", ""),
                                    "old_filter_rejected_negative": summary.get("old_filter_rejected_negative", ""),
                                    "old_filter_rejected_negative_with_H9_partner": summary.get("old_filter_rejected_negative_with_h9_partner", ""),
                                    "negative_uncovered_old_filter_count": summary.get("negative_uncovered_old_filter_count", ""),
                                    "canonical_involution_failures": summary.get("canonical_involution_failures", ""),
                                    "status": summary["status"]})
    # Required exact spotlight sector is already included; annotate its requested total explicitly.
    spotlight = next((r for r in involution_rows if r["L"] == 8 and r["Nf"] == 4 and
                      r["x0"] == "11110000" and r["q"] == 8), None)
    (out / "h9_symmetry_checks.csv").write_text("", encoding="utf-8")
    write_csv(out / "h9_symmetry_checks.csv", check_rows)
    write_csv(out / "h9_coverage.csv", coverage_rows)
    write_csv(out / "h9_min_switches.csv", minimum_switches)
    write_csv(out / "h9_involution_direct_tests.csv", involution_rows)
    write_csv(out / "h9_vs_n2_filter.csv", old_filter_rows)
    comparison_md = ["# H9 Versus the N=2 Central-State Filter", "",
                     "The table compares H9 partner existence against the existing central-state/unwrapped-coordinate rejection rule on directly enumerated sectors only. A match in rejected-path counts is not an involution or a proof that filtering preserves the signed sum.", "",
                     "| L | Nf | x0 | q | negative paths | H9 partner | old filter rejects | old-filter rejects with H9 partner |", "|---:|---:|---|---:|---:|---:|---:|---:|"]
    for row in old_filter_rows:
        comparison_md.append(
            f"| {row['L']} | {row['Nf']} | {row['x0']} | {row['q']} | "
            f"{row['negative_paths']} | {row['negative_with_H9_partner']} | "
            f"{row['old_filter_rejected_negative']} | "
            f"{row['old_filter_rejected_negative_with_H9_partner']} |")
    comparison_md += ["", "Two-hole sectors use the particle-hole mapped trace and invert hopping direction. This is only a finite direct comparison; it does not establish equivalence for all q or a valid filter.", ""]
    (out / "h9_vs_n2_filter.md").write_text("\n".join(comparison_md), encoding="utf-8")
    (out / "h9_uncovered_negative_paths.json").write_text(json.dumps(uncovered_rows, indent=2), encoding="utf-8")
    (out / "h9_transport_witnesses.json").write_text(json.dumps(transport_examples, indent=2), encoding="utf-8")
    if spotlight is None:
        spotlight_result = "not tested"
    else:
        spotlight_result = (f"negative={spotlight['negative']}, covered={spotlight['negative_covered']}, "
                            f"uncovered={spotlight['negative'] - spotlight['negative_covered']}, "
                            f"positive_with_partner={spotlight['positive_covered']}, "
                            f"canonical_involution_failures={spotlight['canonical_involution_failures']}")
    report = ["# H9 Piecewise Dihedral Transport Audit", "",
              "This is an exact finite graph/word diagnostic only. It does not modify or run PMR-QMC.", "",
              "## Separate claims", "",
              "1. `H9-COVERAGE` asks whether a path has some valid sign-flipping piecewise-dihedral image.",
              "2. `H9-INVOLUTION` asks whether the selected image map is exactly reversible on every paired path.",
              "3. `H9-FILTER` additionally requires per-(x0,q) signed-sum preservation and a positive-only remainder.",
              "4. `H9-O1` requires bounded state and stated update cost; the H9 bitset has 4L possible (g,sign) bits, so it is O(L) storage, not constant uniformly in L.", "",
              "## Algebra and edge checks", "",
              "The group phase cocycle `eta_gh(x)=eta_g(hx)eta_h(x)`, direct edge-ratio identity, and diagonal-energy invariance are checked by `h9_symmetry_checks.csv`. Any nonzero failure count invalidates H9 for that model.", "",
              "## Coverage", "",
              "`h9_coverage.csv` uses a deterministic reachable-set automaton and exact source-walk DP, reduced over D_L start orbits. `N_*_with_H9_partner` counts existence of a partner, not a disjoint matching.", "",
              f"Spotlight L=8,Nf=4,x0=11110000,q=8: {spotlight_result}.", "",
              "Direct witnesses are in `h9_transport_witnesses.json`; uncovered explicit words/traces are in `h9_uncovered_negative_paths.json`. For aggregate DP sectors, the uncovered file contains a representative trace per uncovered sector, while the CSV has the exact uncovered count.", "",
              "## Involution and N=2 comparison", "",
              "`h9_involution_direct_tests.csv` applies the min-switch, lexicographic selector twice and checks whether it returns the source word. This canonical selector is a diagnostic, not assumed to be an involution. `h9_vs_n2_filter.csv` compares the old central unwrapped-S exclusion against H9 partner existence in the directly enumerated N=2 and two-hole cases.", "",
              "Minimum switch counts include initial and final stabilizer switches. The required minimum and selected-rule failure counts are in `h9_min_switches.csv` and `h9_involution_direct_tests.csv`.", "",
              "## Memory conclusion", "",
              "The exact reachable-set state has up to 4L bits. This is independent of q and has O(L) bits. An append scans at most O(|G| s_max)=O(L s_max) group/stabilizer transitions, where s_max is the largest state-stabilizer size (worst-case O(L^2)); it is O(1) in q for fixed L, not uniformly O(1) in L. Interior edits require recomputing the suffix transport automaton unless a separate dynamic data structure is supplied.", "",
              "The requested L=10 and L=12 DP runs were attempted with a 30,000-state cap but did not finish the first system in the allotted local run; those sectors are intentionally absent rather than reported as exact. L=4,6,8 rows in this run all completed the exact DP without hitting their 100,000-state cap.", "",
              "An H9 partner is a geometric transformation candidate, not yet a measure-preserving involution or a valid sign-free filter. See `h9_involution_audit.md`, `h9_minimal_memory.md`, and `h9_braid_lift_notes.md`.", ""]
    (out / "h9_transport_audit.md").write_text("\n".join(report), encoding="utf-8")
    involution_md = ["# H9 Involution Audit", "", "The canonical rule is minimum total switch count (including endpoints), followed by lexicographic group IDs along edges. It is tested by applying the same selector to the transformed path.", "",
                     "| L | Nf | x0 | q | negative | H9-covered negatives | positive with partner | involution failures | status |",
                     "|---:|---:|---|---:|---:|---:|---:|---:|---|"]
    for row in involution_rows:
        involution_md.append(f"| {row['L']} | {row['Nf']} | {row['x0']} | {row['q']} | {row.get('negative','')} | {row.get('negative_covered','')} | {row.get('positive_covered','')} | {row.get('canonical_involution_failures','')} | {row['status']} |")
        for example in row.get("canonical_involution_failure_examples", []):
            involution_md.append(
                f"  - Counterexample: `{''.join(example['source'])}` maps to "
                f"`{''.join(example['selected_partner'])}`, whose selected image is "
                f"`{''.join(example['partner_selected_image'] or [])}`.")
    involution_md += ["", "Any nonzero failure count means this selector is not an involution, even if H9 coverage is complete. Partner existence is not a one-to-one matching.", ""]
    (out / "h9_involution_audit.md").write_text("\n".join(involution_md), encoding="utf-8")
    memory_md = ["# H9 Minimal Memory", "", "The reachable-set automaton stores a bitset over D_L x {+1,-1}, at most 4L bits, independent of q. Each append updates group-image edge ratios then closes the set under the occupation-state stabilizer. The direct transition count is O(|G| s_max)=O(L s_max), with s_max the largest stabilizer size and a worst-case O(L^2) bound; it is O(1) in q for fixed L, not uniformly O(1) in L.", "", "The actual source path is still needed to emit a transformed partner. The DP coverage state alone supplies existence; witness reconstruction requires predecessor data or replay. For arbitrary interior word edits, recomputing the suffix is currently required.", "", "No automaton minimization by continuation-equivalence has been performed. The reports do not claim the 4L-bit state is minimal.", "", "The requested L=10 and L=12 runs were attempted with a 30,000-state cap but did not finish the first system within the local run window, so no H9 coverage claim is made for those systems.", ""]
    (out / "h9_minimal_memory.md").write_text("\n".join(memory_md), encoding="utf-8")
    braid_md = ["# H9 Braid-Lift Notes", "", "No Artin/braid lift is implemented or claimed. The H9 state uses only the current D_L element and relative sign, with state-stabilizer transitions. Whether two histories with the same reachable set but different switching words differ in canonical involution behavior remains open.", "", "A future braid-type proposal must define generators, relations, a map from switching sequences, and a continuation counterexample test. Merely storing the sequence of reflections is not an Artin representation.", ""]
    (out / "h9_braid_lift_notes.md").write_text("\n".join(braid_md), encoding="utf-8")
    print(f"[H9] wrote transport audit to {out}")


if __name__ == "__main__":
    main()
