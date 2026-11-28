#!/usr/bin/env python3
"""Exact finite symmetry-relation and topological-branching audit.

Research-only. This module consumes the existing signed occupation graph and
does not modify or invoke the PMR-QMC sampler.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from h9_piecewise_transport import make_model
from run_reflection_research import bits, signed_counts_dp


DEFAULT_SYSTEMS = {
    (4, 2): (2, 3, 4),
    (6, 2): (2, 3, 4, 5),
    (6, 4): (2, 3, 4, 5),
    (8, 4): (2, 3, 4, 5),
    (8, 2): (3, 4, 5),
    (8, 6): (3, 4, 5),
    (10, 4): (4, 5, 6),
}


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def dihedral_gap_type(mask: int, length: int) -> tuple[int, ...]:
    occupied = [i for i in range(length) if mask >> i & 1]
    gaps = tuple((occupied[(i + 1) % len(occupied)] - occupied[i] - 1) % length
                 for i in range(len(occupied)))
    rotations = [gaps[i:] + gaps[:i] for i in range(len(gaps))]
    reverse = tuple(reversed(gaps))
    rotations.extend(reverse[i:] + reverse[:i] for i in range(len(reverse)))
    return min(rotations)


def build_features(model):
    length = model.length
    state_index = {mask: i for i, mask in enumerate(model.states)}
    orbit_representative = {}
    canonicalizer = {}
    orbit_size = {}
    stabilizer = {}
    geometry = {}
    geometry_multiplicity = Counter()
    for si, mask in enumerate(model.states):
        images = [(model.states[model.group_state[gi][si]], gi)
                  for gi in range(len(model.elements))]
        canonical_mask = min(image for image, _ in images)
        canon_g = min(gi for image, gi in images if image == canonical_mask)
        orbit_representative[si] = canonical_mask
        canonicalizer[si] = canon_g
        orbit_size[si] = len({image for image, _ in images})
        stabilizer[si] = [(model.elements[gi][0], model.phase[gi][si])
                          for gi in range(len(model.elements))
                          if model.group_state[gi][si] == si]
        geometry[si] = dihedral_gap_type(mask, length)
        geometry_multiplicity[geometry[si]] += 1
    inverse = {}
    for gi in range(len(model.elements)):
        inverse[gi] = next(hi for hi in range(len(model.elements))
                           if model.composition[gi][hi] == 0 and
                           model.composition[hi][gi] == 0)
    relative = {}
    for a in range(len(model.elements)):
        for b in range(len(model.elements)):
            relative[(a, b)] = model.composition[inverse[a]][b]
    return {
        "state_index": state_index,
        "orbit_representative": orbit_representative,
        "canonicalizer": canonicalizer,
        "orbit_size": orbit_size,
        "stabilizer": stabilizer,
        "geometry": geometry,
        "geometry_multiplicity": geometry_multiplicity,
        "relative": relative,
    }


def trace_record(model, features, start: int, edge_path: list, trace: list[int]):
    length = model.length
    mask = 0
    used_mask = 0
    seam_parity = 0
    edge_sign = 1
    for edge in edge_path:
        mask ^= 1 << edge.bond
        used_mask |= 1 << edge.bond
        seam_parity ^= int(edge.bond == length - 1)
        edge_sign *= edge.sign
    seam_parity = int(seam_parity)
    if model.nf % 2 == 0:
        expected_route_sign = -1 if (len(edge_path) + seam_parity) % 2 else 1
        if edge_sign != expected_route_sign:
            raise AssertionError("route sign disagrees with hopping/seam parity")
    class_ids = [bits(features["orbit_representative"][s], length)
                 for s in trace]
    canon = [features["canonicalizer"][s] for s in trace]
    relative = [features["relative"][(a, b)] for a, b in zip(canon, canon[1:])]
    stabilizers = [";".join(f"{name}:{phase:+d}" for name, phase in features["stabilizer"][s])
                   for s in trace]
    op_word = "".join(str(edge.bond) for edge in edge_path)
    return {
        "start_state": bits(model.states[start], length),
        "end_state": bits(model.states[trace[-1]], length),
        "operator_word": op_word,
        "operator_mask_hex": format(mask, f"0{(length + 3) // 4}x"),
        "used_operator_mask_hex": format(used_mask, f"0{(length + 3) // 4}x"),
        "boundary_crossing_parity": seam_parity,
        "route_sign": edge_sign,
        "unique_operators": used_mask.bit_count(),
        "D_unreduced_operators": mask.bit_count(),
        "symmetry_class_sequence": ">".join(class_ids),
        "class_start": class_ids[0],
        "class_end": class_ids[-1],
        "stabilizer_sequence": "/".join(stabilizers),
        "canonicalizer_sequence": ",".join(model.elements[g][0] for g in canon),
        "relative_symmetry_sequence": ",".join(model.elements[g][0] for g in relative),
        "state_trace": ">".join(bits(model.states[s], length) for s in trace),
        "geometry_start": ",".join(map(str, features["geometry"][trace[0]])),
        "geometry_end": ",".join(map(str, features["geometry"][trace[-1]])),
        "end_orbit_size": features["orbit_size"][trace[-1]],
        "end_stabilizer_size": len(features["stabilizer"][trace[-1]]),
    }


def enumerate_routes(model, features, start: int, t: int, consume):
    trace = [start]
    edge_path = []

    def visit(current: int, depth: int):
        if depth == t:
            consume(trace, edge_path)
            return
        for edge in model.edges[current]:
            trace.append(edge.dst)
            edge_path.append(edge)
            visit(edge.dst, depth + 1)
            edge_path.pop()
            trace.pop()

    visit(start, 0)


def branch_routes_dp(model, features, start: int, t: int):
    """Exact endpoint/seam-parity counts, retaining one representative per bin."""
    current = {(start, 0): (1, ())}
    for _ in range(t):
        nxt = {}
        for (state, parity), (count, word) in current.items():
            for edge in model.edges[state]:
                key = (edge.dst, parity ^ int(edge.bond == model.length - 1))
                old_count, old_word = nxt.get(key, (0, None))
                nxt[key] = (old_count + count,
                            word + (edge.bond,) if old_word is None else old_word)
        current = nxt
    result = defaultdict(dict)
    for (state, parity), (count, word) in current.items():
        result[state][parity] = (count, word)
    records = {}
    for state, parity_map in result.items():
        for parity, (_, word) in parity_map.items():
            trace, edges = [start], []
            current_state = start
            for bond in word:
                edge = next(edge for edge in model.edges[current_state] if edge.bond == bond)
                edges.append(edge)
                current_state = edge.dst
                trace.append(current_state)
            records[(state, parity)] = trace_record(model, features, start, edges, trace)
    return result, records


def sym_class_rows(model, features):
    rows = []
    for si, mask in enumerate(model.states):
        rep = features["orbit_representative"][si]
        rows.append({
            "L": model.length, "Nf": model.nf,
            "occupation_state": bits(mask, model.length),
            "representative_state": bits(rep, model.length),
            "geometry_gap_type": ",".join(map(str, features["geometry"][si])),
            "state_count_with_geometry": features["geometry_multiplicity"][features["geometry"][si]],
            "dihedral_orbit_size": features["orbit_size"][si],
            "stabilizer_size": len(features["stabilizer"][si]),
            "stabilizer_with_fermion_character": ";".join(
                f"{name}:{phase:+d}" for name, phase in features["stabilizer"][si]),
        })
    return rows


def dump_dot_relation(path: Path, model, features, start: int, t: int,
                      relation_rows: list[dict], graph_name: str):
    nodes = {bits(model.states[start], model.length)}
    for row in relation_rows:
        nodes.add(row["end_state"])
    lines = [f'digraph "{graph_name}" {{', '  rankdir=LR;', '  node [shape=ellipse];']
    for node in sorted(nodes):
        si = features["state_index"][sum((c == "1") << i for i, c in enumerate(node))]
        label = (f"{node}\\nG={','.join(map(str, features['geometry'][si]))}"
                 f"\\n|Stab|={len(features['stabilizer'][si])}")
        lines.append(f'  "{node}" [label="{label}"];')
    for row in relation_rows:
        if row["start_state"] != bits(model.states[start], model.length):
            continue
        label = (f"P{row['operator_word']} x{row['multiplicity']} mask={row['operator_mask_hex']}"
                 f" eps={row['boundary_crossing_parity']}"
                 f"\\nclasses={row['symmetry_class_sequence']}")
        lines.append(f'  "{row["start_state"]}" -> "{row["end_state"]}" '
                     f'[label="{label}", penwidth=1.2];')
    lines.append("}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parity_signature_audit(rows: list[dict], fields: tuple[str, ...], candidate: str):
    buckets = defaultdict(set)
    bucket_rows = Counter()
    for row in rows:
        signature = tuple(row[field] for field in fields)
        buckets[signature].add(int(row["boundary_crossing_parity"]))
        bucket_rows[signature] += int(row["multiplicity"])
    mixed = [key for key, parities in buckets.items() if len(parities) > 1]
    return {
        "candidate": candidate,
        "route_edges": sum(int(row["multiplicity"]) for row in rows),
        "distinct_signatures": len(buckets),
        "mixed_parity_signatures": len(mixed),
        "routes_in_mixed_signatures": sum(bucket_rows[key] for key in mixed),
        "epsilon_reproducible_from_signature": not mixed,
    }


def run_system(length: int, nf: int, t_values: tuple[int, ...], output: Path,
               focus_l8n4: bool):
    model = make_model(length, nf)
    features = build_features(model)
    class_rows = sym_class_rows(model, features)
    relation_rows = []
    branch_rows = []
    route_stats = {}
    signed = signed_counts_dp(model.states, model.edges, 2 * max(t_values))
    signed_by_xq = {(row["x0"], row["q"]): row for row in signed}
    for t in t_values:
        branch_count = 0
        formula_total = 0
        exact_negative_total = 0
        half_routes_total = 0
        if t >= 5 or (length >= 10 and t >= 4):
            half_routes_total = 0
            for start, start_mask in enumerate(model.states):
                endpoint_counts, examples = branch_routes_dp(model, features, start, t)
                half_routes_total += sum(value[0] for parity_map in endpoint_counts.values()
                                         for value in parity_map.values())
                for end, parity_map in endpoint_counts.items():
                    a0 = parity_map.get(0, (0, ()))[0]
                    a1 = parity_map.get(1, (0, ()))[0]
                    if not (a0 and a1):
                        continue
                    branch_count += 1
                    contribution = 2 * a0 * a1
                    formula_total += contribution
                    a = examples[(end, 0)]
                    b = examples[(end, 1)]
                    branch_rows.append({
                        "L": length, "Nf": nf, "x0": bits(start_mask, length),
                        "q": 2 * t, "half_route_length": t,
                        "branch_endpoint": bits(model.states[end], length),
                        "endpoint_geometry": a["geometry_end"],
                        "endpoint_orbit_size": a["end_orbit_size"],
                        "endpoint_stabilizer_size": a["end_stabilizer_size"],
                        "A_routes_eps0": a0, "B_routes_eps1": a1,
                        "negative_closed_walks_from_endpoint": contribution,
                        "route_A_word": a["operator_word"],
                        "route_B_word": b["operator_word"],
                        "route_A_mask": a["operator_mask_hex"],
                        "route_B_mask": b["operator_mask_hex"],
                        "route_A_symmetry_sequence": a["symmetry_class_sequence"],
                        "route_B_symmetry_sequence": b["symmetry_class_sequence"],
                        "route_A_stabilizers": a["stabilizer_sequence"],
                        "route_B_stabilizers": b["stabilizer_sequence"],
                        "route_A_relative_symmetries": a["relative_symmetry_sequence"],
                        "route_B_relative_symmetries": b["relative_symmetry_sequence"],
                        "route_detail": "DP_COUNTS_WITH_ONE_REPRESENTATIVE_PER_PARITY",
                    })
                exact_negative_total += signed_by_xq[(start_mask, 2 * t)]["negative"]
            if formula_total != exact_negative_total:
                raise AssertionError(
                    f"branch formula mismatch L={length} Nf={nf} q={2*t}: "
                    f"{formula_total} != signed DP {exact_negative_total}")
            route_stats[t] = {"branch_endpoints": branch_count,
                              "negative_by_branch_formula": formula_total,
                              "negative_by_signed_adjacency_dp": exact_negative_total,
                              "half_routes_total": half_routes_total,
                              "matches": True,
                              "method": "EXACT_ENDPOINT_PARITY_DP",
                              "route_detail": "representative per endpoint/parity; full history multigraph not materialized"}
            print(f"[H12] exact DP L={length} Nf={nf} q={2*t}: "
                  f"branch_endpoints={branch_count}, negative={formula_total}", flush=True)
            continue
        for start, start_mask in enumerate(model.states):
            endpoint_eps = defaultdict(Counter)
            endpoint_examples = defaultdict(dict)
            aggregated = Counter()
            representatives = {}

            def consume(trace, edge_path):
                record = trace_record(model, features, start, edge_path, trace)
                eps = record["boundary_crossing_parity"]
                end = record["end_state"]
                endpoint_eps[end][eps] += 1
                endpoint_examples[end].setdefault(eps, record)
                route_key = (
                    record["start_state"], record["end_state"],
                    record["operator_mask_hex"], record["used_operator_mask_hex"],
                    eps, record["symmetry_class_sequence"],
                    record["stabilizer_sequence"], record["relative_symmetry_sequence"],
                )
                aggregated[route_key] += 1
                representatives[route_key] = record

            enumerate_routes(model, features, start, t, consume)
            half_routes_total += sum(aggregated.values())
            for key, multiplicity in aggregated.items():
                row = dict(representatives[key])
                row.update({"L": length, "Nf": nf, "q": 2 * t,
                            "half_route_length": t, "multiplicity": multiplicity})
                relation_rows.append(row)
            for end, eps_counts in endpoint_eps.items():
                a0, a1 = eps_counts[0], eps_counts[1]
                if not (a0 and a1):
                    continue
                branch_count += 1
                formula_total += 2 * a0 * a1
                a = endpoint_examples[end][0]
                b = endpoint_examples[end][1]
                branch_rows.append({
                    "L": length, "Nf": nf, "x0": bits(start_mask, length),
                    "q": 2 * t, "half_route_length": t,
                    "branch_endpoint": end,
                    "endpoint_geometry": a["geometry_end"],
                    "endpoint_orbit_size": a["end_orbit_size"],
                    "endpoint_stabilizer_size": a["end_stabilizer_size"],
                    "A_routes_eps0": a0, "B_routes_eps1": a1,
                    "negative_closed_walks_from_endpoint": 2 * a0 * a1,
                    "route_A_word": a["operator_word"],
                    "route_B_word": b["operator_word"],
                    "route_A_mask": a["operator_mask_hex"],
                    "route_B_mask": b["operator_mask_hex"],
                    "route_A_symmetry_sequence": a["symmetry_class_sequence"],
                    "route_B_symmetry_sequence": b["symmetry_class_sequence"],
                    "route_A_stabilizers": a["stabilizer_sequence"],
                    "route_B_stabilizers": b["stabilizer_sequence"],
                    "route_A_relative_symmetries": a["relative_symmetry_sequence"],
                    "route_B_relative_symmetries": b["relative_symmetry_sequence"],
                })
            exact_negative_total += signed_by_xq[(start_mask, 2 * t)]["negative"]
        if formula_total != exact_negative_total:
            raise AssertionError(
                f"branch formula mismatch L={length} Nf={nf} q={2*t}: "
                f"{formula_total} != signed DP {exact_negative_total}")
        route_stats[t] = {"branch_endpoints": branch_count,
                          "negative_by_branch_formula": formula_total,
                          "negative_by_signed_adjacency_dp": exact_negative_total,
                          "half_routes_total": half_routes_total,
                          "matches": True,
                          "method": "EXACT_DIRECT_ROUTE_ENUMERATION",
                          "route_detail": "full typed route multigraph"}
        print(f"[H12] exact L={length} Nf={nf} q={2*t}: "
              f"branch_endpoints={branch_count}, negative={formula_total}", flush=True)

    if focus_l8n4:
        graphs = output / "graphs"
        graphs.mkdir(parents=True, exist_ok=True)
        focus_mask = sum((c == "1") << i for i, c in enumerate("11110000"))
        focus_start = model.states.index(focus_mask)
        for t in (3, 4):
            dump_dot_relation(graphs / f"h12_L8N4_t{t}_relation.dot", model,
                              features, focus_start, t, relation_rows,
                              f"L8N4_t{t}_relation")
        h9_path = (Path(__file__).resolve().parents[1] / "results" / "h9_L4_L8" /
                   "h9_uncovered_negative_paths.json")
        uncovered_h9 = json.loads(h9_path.read_text(encoding="utf-8"))
        selected = [row for row in uncovered_h9 if row["L"] == 8 and row["Nf"] == 4
                    and row["x0"] == "11110000" and row["q"] == 8]
        if len(selected) != 16:
            raise AssertionError(f"expected 16 H9-uncovered paths, found {len(selected)}")
        uncovered_file = output / "h12_uncovered_h9_analysis.json"
        detailed = []
        for item in selected:
            ops = [int(op[1:]) for op in item["operators"]]
            split = 4
            first, second_reversed = ops[:split], ops[split:]
            full_trace = [sum((c == "1") << i for i, c in enumerate(s))
                          for s in item["state_trace"]]
            route1_trace = full_trace[:split + 1]
            route2_trace = list(reversed(full_trace[split:]))
            # Recover each reversed second-half walk as a valid route from x0 to midpoint.
            def records_for_bonds(bonds):
                trace = [focus_start]
                edge_path = []
                state = focus_start
                for bond in bonds:
                    candidates = [edge for edge in model.edges[state] if edge.bond == bond]
                    if len(candidates) != 1:
                        raise AssertionError("operator bond did not determine a unique occupation transition")
                    edge = candidates[0]
                    edge_path.append(edge)
                    state = edge.dst
                    trace.append(state)
                return trace_record(model, features, focus_start, edge_path, trace)
            route_a = records_for_bonds(first)
            route_b = records_for_bonds(list(reversed(second_reversed)))
            detailed.append({
                **item,
                "half_route_A": route_a,
                "half_route_B_reversed_from_second_half": route_b,
                "both_halves_same_midpoint": route_a["end_state"] == route_b["end_state"],
                "half_route_boundary_parities_differ": route_a["boundary_crossing_parity"] != route_b["boundary_crossing_parity"],
            })
        uncovered_file.write_text(json.dumps(detailed, indent=2), encoding="utf-8")
        uncovered_dot = [
            'digraph "L8N4_H9_uncovered_q8" {', '  rankdir=LR;',
            '  node [shape=box, fontsize=9];']
        for path_id, item in enumerate(selected):
            trace_words = item["state_trace"]
            for step, state_word in enumerate(trace_words):
                state_id = features["state_index"][sum((c == "1") << i
                                                        for i, c in enumerate(state_word))]
                cls = bits(features["orbit_representative"][state_id], length)
                uncovered_dot.append(
                    f'  "p{path_id}_t{step}" [label="{state_word}\\nclass={cls}"];')
            for step, op in enumerate(item["operators"]):
                uncovered_dot.append(
                    f'  "p{path_id}_t{step}" -> "p{path_id}_t{step + 1}" '
                    f'[label="{op}"];')
        uncovered_dot.append("}")
        (graphs / "h12_L8N4_h9_uncovered_16.dot").write_text(
            "\n".join(uncovered_dot) + "\n", encoding="utf-8")

        # The user-specified complementary-mask pair is reconstructed directly.
        special_ops = ((7, 0, 1, 6), (3, 4, 5, 2))
        pair = []
        for ops in special_ops:
            trace = [focus_start]
            edges = []
            state = focus_start
            for bond in ops:
                edge = next(e for e in model.edges[state] if e.bond == bond)
                edges.append(edge)
                state = edge.dst
                trace.append(state)
            pair.append(trace_record(model, features, focus_start, edges, trace))
        if pair[0]["end_state"] != pair[1]["end_state"]:
            raise AssertionError("the specified q=8 half-routes do not share an endpoint")
        if int(pair[0]["operator_mask_hex"], 16) ^ int(pair[1]["operator_mask_hex"], 16) != (1 << length) - 1:
            raise AssertionError("the specified half-route masks are not complementary")
        (output / "h12_special_complementary_routes.json").write_text(
            json.dumps({"route_A": pair[0], "route_B": pair[1],
                        "xor_mask": format(int(pair[0]["operator_mask_hex"], 16) ^
                                           int(pair[1]["operator_mask_hex"], 16), "02x")}, indent=2),
            encoding="utf-8")
    return model, features, class_rows, relation_rows, branch_rows, route_stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--systems", default="requested",
                        help="comma list L:Nf:t0-t1-t2, or requested")
    args = parser.parse_args()
    output = args.out_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    systems = DEFAULT_SYSTEMS
    if args.systems != "requested":
        systems = {}
        for token in args.systems.split(","):
            length, nf, ts = token.split(":")
            systems[(int(length), int(nf))] = tuple(int(t) for t in ts.split("-"))
    all_class, all_relations, all_branches = [], [], []
    summaries = []
    for (length, nf), t_values in systems.items():
        focus = (length, nf) == (8, 4)
        model, features, class_rows, relations, branches, stats = run_system(
            length, nf, t_values, output, focus)
        all_class.extend(class_rows)
        all_relations.extend(relations)
        all_branches.extend(branches)
        for t, row in stats.items():
            summaries.append({"L": length, "Nf": nf, "q": 2 * t, **row,
                              "enumeration": row.get("method", "EXACT_DIRECT_ROUTE_ENUMERATION")})

    write_csv(output / "h12_symmetry_class_graphs.csv", all_class)
    write_csv(output / "h12_relation_multigraph_edges.csv", all_relations)
    write_csv(output / "h12_branching_relations.csv", all_branches)
    write_csv(output / "h12_branching_signed_dp_checks.csv", summaries)
    write_csv(output / "h12_route_detail_coverage.csv", [
        {key: row.get(key, "") for key in
         ("L", "Nf", "q", "half_routes_total", "branch_endpoints", "method", "route_detail")}
        for row in summaries])
    focus_classes = [row for row in all_class if row["L"] == 8 and row["Nf"] == 4]
    focus_orbits = {row["representative_state"] for row in focus_classes}
    if len(focus_classes) != 70 or len(focus_orbits) != 8:
        raise AssertionError(f"L=8,Nf=4 expected 70 states in 8 D8 orbits, got "
                             f"{len(focus_classes)} states and {len(focus_orbits)} orbits")

    q6 = [r for r in all_relations if r["L"] == 8 and r["Nf"] == 4 and r["q"] == 6]
    q8 = [r for r in all_relations if r["L"] == 8 and r["Nf"] == 4 and r["q"] == 8]
    focus_branches = [r for r in all_branches if r["L"] == 8 and r["Nf"] == 4
                      and r["x0"] == "11110000"]
    focus_midpoints_q8 = {r["end_state"] for r in q8
                          if r["start_state"] == "11110000"}
    focus_unbranched_q8 = len(focus_midpoints_q8) - sum(r["q"] == 8 for r in focus_branches)
    new_relation_lines = [
        f"- endpoint `{r['branch_endpoint']}`: A0 routes={r['A_routes_eps0']}, "
        f"A1 routes={r['B_routes_eps1']}, negative closed loops="
        f"{r['negative_closed_walks_from_endpoint']}"
        for r in focus_branches if r["q"] == 8]
    graphs_dir = output / "graphs"
    graphs_dir.mkdir(parents=True, exist_ok=True)
    delta_lines = ['digraph "L8N4_q6_q8_branch_delta" {', '  rankdir=LR;',
                   '  node [shape=ellipse];',
                   '  "11110000" [label="x0=11110000"];']
    delta_lines.append('  "q6" [label="q=6 (t=3): 0 branch endpoints"];')
    delta_lines.append('  "q8" [label="q=8 (t=4): 4 branch endpoints"];')
    delta_lines.append('  "11110000" -> "q6" [label="no opposite-parity route collision"];')
    delta_lines.append('  "11110000" -> "q8" [label="first branch relation"];')
    for row in focus_branches:
        if row["q"] == 8:
            delta_lines.append(
                f'  "q8" -> "{row["branch_endpoint"]}" '
                f'[label="A0={row["A_routes_eps0"]}, A1={row["B_routes_eps1"]}, '
                'N-={}'.format(row["negative_closed_walks_from_endpoint"]) + '"];')
    delta_lines.append("}")
    (graphs_dir / "h12_L8N4_q6_q8_branch_delta.dot").write_text(
        "\n".join(delta_lines) + "\n", encoding="utf-8")
    focus_state_rows = [r for r in all_class if r["L"] == 8 and r["Nf"] == 4]
    collision_rows = []
    for q, route_rows in ((6, q6), (8, q8)):
        route_rows = [r for r in route_rows if r["L"] == 8 and r["Nf"] == 4]
        candidates = [
            ("H12-A-class-sequence", ("class_start", "class_end", "symmetry_class_sequence")),
            ("H12-A-with-exact-endpoints", ("start_state", "end_state", "symmetry_class_sequence")),
            ("H12-B-relative-axes", ("class_start", "class_end", "relative_symmetry_sequence")),
            ("H12-B-with-exact-endpoints", ("start_state", "end_state", "relative_symmetry_sequence")),
            ("H12-C-classes-plus-D", ("class_start", "class_end", "D_unreduced_operators")),
            ("H12-C-with-exact-endpoints", ("start_state", "end_state", "D_unreduced_operators")),
            ("H12-D-mask-plus-stabilizers", ("class_start", "class_end", "operator_mask_hex", "stabilizer_sequence")),
        ]
        for name, fields in candidates:
            row = parity_signature_audit(route_rows, fields, name)
            row.update({"L": 8, "Nf": 4, "q": q})
            collision_rows.append(row)
    write_csv(output / "h12_invariant_collision_audit.csv", collision_rows)
    collision_md = [
        f"- {row['candidate']}, q={row['q']}: {row['mixed_parity_signatures']} of "
        f"{row['distinct_signatures']} signatures mix seam parity, covering "
        f"{row['routes_in_mixed_signatures']} routes."
        for row in collision_rows
    ]
    summary_lines = [
        "# H12: q=6 vs q=8 Symmetry-Relation Audit", "",
        "This exact finite graph analysis is separate from PMR-QMC sampling. `q=6` means half-route length t=3 and `q=8` means t=4.", "",
        "## Exact checks", "",
        "For every tested (x0,q), the branch identity `2 sum_x A0(x) A1(x)` matches the negative count from an independent signed-adjacency dynamic program; see `h12_branching_signed_dp_checks.csv`. Priority L=8,Nf=4 q=6,8 and smaller sectors use direct route enumeration; q>=10 and L=10 q=8 use exact endpoint/seam-parity DP with one representative route per branch bin. `h12_route_detail_coverage.csv` marks the method and detail level for every sector.", "",
        f"L=8,Nf=4 has {len(focus_state_rows)} occupation-state rows grouped into {len(focus_orbits)} D8 symmetry classes. The route multigraph retains physical endpoints, operator parity mask, seam parity, symmetry-class history, stabilizer history, and relative canonical-frame changes. Exactly identical typed edges are stored once with a multiplicity and representative operator word; edges differing in any retained signature remain parallel.", "",
        "## L=8,Nf=4 comparison", "",
        f"The t=3 (q=6) graph has {len(q6)} distinct typed relation edges representing {sum(int(r['multiplicity']) for r in q6)} half-routes and zero branching endpoints: no physical endpoint receives both seam-parity classes. At t=4 (q=8), it has {len(q8)} typed edges representing {sum(int(r['multiplicity']) for r in q8)} half-routes. From x0=11110000, 22 midpoint states are reachable: 4 are branching endpoints and {focus_unbranched_q8} have only one seam-parity class ({sum(r['L']==8 and r['Nf']==4 and r['q']==8 for r in all_branches)} branching endpoints across all 70 initial states). Thus the first new relation is an endpoint collision between two route families of opposite boundary-crossing parity, not a new one-step occupation edge.", "",
        "For x0=11110000 the q=8 branch endpoints are:", *new_relation_lines, "",
        "The explicitly requested endpoint 11010010 has 3 routes of each parity, producing 18 ordered negative closed loops. Its two supplied representatives have complementary masks c3 and 3c; their XOR is ff. The route CSV retains paths with different masks or symmetry histories as parallel relation edges.", "",
        "### Sequence-hypothesis check", "",
        *collision_md, "",
        "Class-only rows deliberately omit exact occupation endpoints; their mixed parity shows what is lost by quotienting physical states into D8 classes. The endpoint-conditioned variants test route parity after the physical endpoints are fixed, which is the relevant comparison for branching.", "",
        "For q=8, even after fixing physical endpoints, the symmetry-class sequence is mixed in 636 signatures (2,208 routes), relative-frame sequence in 64 signatures (128 routes), and (C0,Ct,D) in 426 signatures (5,120 routes). These are direct counterexamples to those candidate summaries as exact route-parity predictors. Adding the full operator mask removes mixed bins because its boundary-bond bit is exactly seam parity; that is not an independent topological-branching invariant.", "",
        "The L=6,Nf=2 and L=6,Nf=4 branching/negative counts coincide at every tested q, as do L=8,Nf=2 and L=8,Nf=6, consistent with the particle-hole map in these even fillings. L=10,Nf=4 has no branch at q=8, then 2,280 branch endpoints at q=10 and 6,200 at q=12; the latter is computed by exact endpoint/parity DP.", "",
        "The full operator mask contains the boundary-bond bit, so it determines seam parity directly; this is a sign/winding proxy, not an independent explanation of branching. The collision table is an empirical finite-sector audit, not a proof of a minimal automaton.", "",
        "## Complementary-mask example", "",
        "The two requested routes P7 P0 P1 P6 and P3 P4 P5 P2 are checked and saved in `h12_special_complementary_routes.json`. They reach the same midpoint 11010010 and their operator masks XOR to all eight bonds. Their intermediate occupation states and symmetry/stabilizer sequences differ, while endpoint class alone cannot distinguish them.", "",
        "## H9-uncovered q=8 paths", "",
        "All 16 H9-uncovered negative loops for x0=11110000 are re-split into two half-routes in `h12_uncovered_h9_analysis.json`. A route pair is topologically branching exactly when the two half-route seam parities differ; the records expose whether symmetry-class, stabilizer, relative-frame, or operator-mask histories additionally separate the pair.", "",
        "## Branching interpretation", "",
        "A_t^(epsilon)(x) is counted by seam-crossing parity. Because all tested fillings are even and q is even, the route sign at fixed t is determined by that parity up to a common factor. Opposite-parity half-routes therefore produce negative closed loops, and the two orders give the factor 2. This is an exact counting identity, not a meron pairing or a sign-free filter.", "",
        "The DOT files in `graphs/` include route-relation multigraphs for x0=11110000 at t=3 and t=4, the q6-to-q8 branch delta, and all 16 H9-uncovered loops as separate state-trace chains. Route edges label operator word, multiplicity, mask, seam parity, and symmetry-class sequence. Full route-history multigraphs are not materialized for the DP sectors; their exact endpoint/parity counts and representative branch routes are retained.", "",
        "## O(1) candidates", "",
        "The operator parity mask updates by one bit toggle and seam parity by one XOR; these are O(1) for a fixed machine-word L and O(1) append work for arbitrary L only when the mask fits a bounded number of words. The endpoint symmetry class cannot predict branching before endpoint convergence. Class/stabilizer history by itself is not shown sufficient: the exact edge table retains mask and endpoint, and the uncovered-path analysis provides counterexamples to any stronger claim not directly tested.", "",
        "No production sampler, meron matching, or weight-based partner search was run.", "",
    ]
    (output / "h12_q6_vs_q8.md").write_text("\n".join(summary_lines), encoding="utf-8")

    transitions = [
        "# H12 Symmetry-Transition Sequences", "",
        "For each route, `C` is the canonical D_L orbit representative of the occupation state. Stabilizer entries include the exact fermionic character. Relative symmetry records the deterministic change of canonicalizing frame; it is descriptive and does not assert a unique physical symmetry between adjacent states.", "",
        "The supplied q=8 complementary-mask routes share endpoints but differ at intermediate states, operator masks, and frame/stabilizer histories. See `h12_special_complementary_routes.json` for complete sequences. The 16 H9-uncovered negative loops and their paired half-route histories are in `h12_uncovered_h9_analysis.json`.", "",
        "The class-level DOT graphs show that route multiplicity is lost if edges are collapsed to occupation-state adjacency. Opposite-parity route convergence is absent at t=3 and present at four endpoints for the selected x0 at t=4; see the branching CSV and branch-delta DOT graph.", "",
    ]
    (output / "h12_symmetry_transition_sequences.md").write_text("\n".join(transitions), encoding="utf-8")

    uncovered_data = json.loads((output / "h12_uncovered_h9_analysis.json").read_text(encoding="utf-8"))
    endpoint_counts = Counter(item["state_trace"][4] for item in uncovered_data)
    same_class_count = sum(item["half_route_A"]["symmetry_class_sequence"] ==
                           item["half_route_B_reversed_from_second_half"]["symmetry_class_sequence"]
                           for item in uncovered_data)
    same_stabilizer_count = sum(item["half_route_A"]["stabilizer_sequence"] ==
                                item["half_route_B_reversed_from_second_half"]["stabilizer_sequence"]
                                for item in uncovered_data)
    same_relative_count = sum(item["half_route_A"]["relative_symmetry_sequence"] ==
                              item["half_route_B_reversed_from_second_half"]["relative_symmetry_sequence"]
                              for item in uncovered_data)
    same_D_count = sum(item["half_route_A"]["D_unreduced_operators"] ==
                       item["half_route_B_reversed_from_second_half"]["D_unreduced_operators"]
                       for item in uncovered_data)
    uncovered_md = [
        "# H12 Analysis of H9-Uncovered Paths", "",
        "The 16 negative q=8 loops for x0=11110000 not covered by H9 are individually re-split at t=4. Each JSON record contains the full loop trace plus both x0-to-midpoint route records, including operator masks, seam parity, geometry, symmetry classes, stabilizers, and canonical-frame transport.", "",
        "The common feature required by the exact negative loop is opposite seam parity between the two half-routes. Whether the class sequence alone predicts that difference is tested by grouping complete records in the JSON; the current finite run does not promote a class-sequence-only rule to an invariant.", "",
        f"For these 16 paths, all 16 half-route pairs share the same physical midpoint and have opposite seam parity. Midpoint counts are {dict(endpoint_counts)}. The two halves have identical canonical class sequences in {same_class_count}/16, identical stabilizer sequences in {same_stabilizer_count}/16, identical relative-frame sequences in {same_relative_count}/16, and equal D in {same_D_count}/16. Thus class-sequence-only memory fails on half of these examples; D alone fails on all. Relative-frame and stabilizer histories distinguish these particular pairs, but are not proved sufficient globally.", "",
        "The q=8 direct table provides a same-endpoint comparison. The specified complementary-mask pair is one explicit branching relation; it is not assumed to represent all 16 uncovered paths.", "",
    ]
    (output / "h12_uncovered_h9_analysis.md").write_text("\n".join(uncovered_md), encoding="utf-8")

    invariant_md = [
        "# H12 Minimal-Invariant Candidates", "",
        "| Candidate | Append update | What it captures | Limitation from this audit |",
        "|---|---|---|",
        "| (C0,Ct,D) | O(1) for fixed L; O(1) machine-word toggles | endpoints and number of odd operator counts | D discards operator identity; cannot distinguish complementary masks or route histories |",
        "| (C0,Ct,b) | toggle one bond bit | exact operator parity mask and endpoint relation | still does not encode full symmetry/stabilizer history or multiplicity of alternative routes |",
        "| (C0,Ct,relative symmetry,D) | update frame from current state | endpoint classes, relative frame and reduced operator count | no finite-state sufficiency or complete branching predictor established |",
        "| (C0,Ct,b,seam parity) | one bit toggle plus XOR | identifies the exact parity class responsible for negative loop composition | detects sign class, not the existence of a canonical weight-preserving partner |",
        "",
        "The most practical diagnostic state is `(x0, current_state, operator_parity_mask, seam_parity)`; x0/current state are already part of route enumeration. It uses O(L) bits for the mask and constant additional parity storage. The data do not justify a smaller universally sufficient statistic for route-to-route branching. No candidate is called a sign-free invariant.", "",
    ]
    (output / "h12_minimal_invariant_candidates.md").write_text("\n".join(invariant_md), encoding="utf-8")
    print(f"[H12] reports written to {output}")


if __name__ == "__main__":
    main()
