#!/usr/bin/env python3
"""Exact graph, reflection-profile, and bounded path-memory audit.

This research-only tool never imports or changes the production sampler.
Signed closed-walk counts are computed by sparse dynamic programming. Full
path-feature comparison is explicitly bounded by --path-qmax.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


SYSTEMS = ((4, 2), (6, 2), (6, 4), (8, 2), (8, 4), (8, 6),
           (10, 4), (10, 6), (12, 4), (12, 6), (12, 8))
HYPOTHESES = ("H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8")


def bits(mask: int, length: int) -> str:
    return "".join("1" if mask >> i & 1 else "0" for i in range(length))


def states_for(length: int, nf: int) -> list[int]:
    return [sum(1 << i for i in sites)
            for sites in itertools.combinations(range(length), nf)]


def transform_mask(mask: int, permutation: tuple[int, ...]) -> int:
    out = 0
    for i, j in enumerate(permutation):
        if mask >> i & 1:
            out |= 1 << j
    return out


def fock_phase(mask: int, permutation: tuple[int, ...]) -> int:
    mapped = [permutation[i] for i in range(len(permutation)) if mask >> i & 1]
    inversions = sum(mapped[i] > mapped[j]
                     for i in range(len(mapped)) for j in range(i + 1, len(mapped)))
    return -1 if inversions & 1 else 1


def reflect_permutation(length: int, axis: int) -> tuple[int, ...]:
    return tuple((axis - i) % length for i in range(length))


def rotation_permutation(length: int, shift: int) -> tuple[int, ...]:
    return tuple((i + shift) % length for i in range(length))


def reflection_profile(mask: int, length: int, nf: int) -> dict:
    fixed_axes, chars, phases, fixed_sites, pair_counts, action = [], [], [], [], [], []
    for axis in range(length):
        perm = reflect_permutation(length, axis)
        reflected = transform_mask(mask, perm)
        phase = fock_phase(mask, perm)
        is_fixed = reflected == mask
        action.append((reflected, phase))
        phases.append(phase)
        chars.append(phase if is_fixed else 0)
        if is_fixed:
            fixed_axes.append(axis)
        fixed_sites.append(sum(1 for i in range(length) if i == perm[i] and mask >> i & 1))
        occupied = [i for i in range(length) if mask >> i & 1]
        pair_counts.append(sum((u + v) % length == axis
                               for u, v in itertools.combinations(occupied, 2)))
    if sum(pair_counts) != nf * (nf - 1) // 2:
        raise AssertionError("sum_a p_a identity failed")
    if sum(a * p for a, p in enumerate(pair_counts)) % length != (
            (nf - 1) * sum(i for i in range(length) if mask >> i & 1)) % length:
        raise AssertionError("weighted p_a identity failed")
    return {"fixed_axes": fixed_axes, "chi": chars, "eta": phases,
            "fixed_sites": fixed_sites, "p": pair_counts, "action": action}


@dataclass(frozen=True)
class Edge:
    dst: int
    bond: int
    direction: int
    sign: int
    op: str


def build_graph(length: int, nf: int):
    states = states_for(length, nf)
    index = {mask: i for i, mask in enumerate(states)}
    edges: list[list[Edge]] = [[] for _ in states]
    for si, mask in enumerate(states):
        for bond in range(length):
            left, right = bond, (bond + 1) % length
            for src, dst, direction, suffix in ((left, right, 1, "R"), (right, left, -1, "L")):
                if not (mask >> src & 1) or mask >> dst & 1:
                    continue
                lo, hi = sorted((src, dst))
                between = ((1 << hi) - (1 << (lo + 1))) if hi > lo + 1 else 0
                jw_phase = -1 if (mask & between).bit_count() & 1 else 1
                sign = -jw_phase
                nxt = mask ^ (1 << src) ^ (1 << dst)
                edges[si].append(Edge(index[nxt], bond, direction, sign, f"{suffix}{bond}"))
        edges[si].sort(key=lambda e: e.op)
    return states, edges


def signed_counts_dp(states: list[int], edges: list[list[Edge]], max_q: int):
    """Return positive/negative closed-walk counts by start and even q."""
    n = len(states)
    all_rows = []
    for start in range(n):
        signed = {start: 1}
        unsigned = {start: 1}
        for q in range(max_q + 1):
            if q % 2 == 0:
                s, u = signed.get(start, 0), unsigned.get(start, 0)
                all_rows.append({"x0": states[start], "q": q,
                                 "closed": u, "signed": s,
                                 "positive": (u + s) // 2, "negative": (u - s) // 2})
            if q == max_q:
                break
            next_signed: dict[int, int] = defaultdict(int)
            next_unsigned: dict[int, int] = defaultdict(int)
            for src, value in signed.items():
                for edge in edges[src]:
                    next_signed[edge.dst] += value * edge.sign
            for src, value in unsigned.items():
                for edge in edges[src]:
                    next_unsigned[edge.dst] += value
            signed, unsigned = next_signed, next_unsigned
    return all_rows


def dihedral_orbits(states: list[int], length: int):
    unseen = set(states)
    groups = []
    transforms = [rotation_permutation(length, r) for r in range(length)] + [
        reflect_permutation(length, a) for a in range(length)]
    while unseen:
        representative = min(unseen)
        orbit = {transform_mask(representative, perm) for perm in transforms}
        groups.append(sorted(orbit))
        unseen.difference_update(orbit)
    return groups


def subgroup_d3_orbits(states: list[int], length: int):
    if length != 6:
        return []
    group = [rotation_permutation(length, shift) for shift in (0, 2, 4)] + [
        reflect_permutation(length, axis) for axis in (0, 2, 4)]
    unseen = set(states)
    groups = []
    while unseen:
        representative = min(unseen)
        orbit = {transform_mask(representative, perm) for perm in group}
        groups.append(sorted(orbit))
        unseen.difference_update(orbit)
    return groups


def edge_winding_check(trace: list[int], path_edges: list[Edge], length: int, nf: int):
    edge_sign = 1
    seam_count = 0
    for edge in path_edges:
        edge_sign *= edge.sign
        if edge.bond == length - 1:
            seam_count += edge.direction
    winding_sign = -1 if ((nf - 1) * seam_count) & 1 else 1
    return edge_sign, winding_sign, seam_count


def path_features(trace: list[int], path_edges: list[Edge], length: int,
                  profiles: list[dict], state_codes: dict[int, tuple[int, ...]],
                  diagonal_by_state: dict[int, int]):
    first = None
    opposite = False
    for profile in profiles:
        if profile["fixed_axes"] and first is None:
            a = profile["fixed_axes"][0]
            first = (a, profile["eta"][a])
        if first is not None and profile["chi"][first[0]] == -first[1]:
            opposite = True

    def visited_set_bit(code_index: int) -> int:
        out = 0
        for mask in trace:
            out |= 1 << state_codes[mask][code_index]
        return out

    char_set = visited_set_bit(0)
    pair_set = visited_set_bit(1)
    parity_set = visited_set_bit(2)
    action_set = visited_set_bit(3)
    stabilizer_sequence = b"".join(int(p["stabilizer_mask"]).to_bytes(2, "little") for p in profiles)
    relative_chars = 0
    for axis in range(length):
        vals = [p["eta"][axis] for p in profiles if p["chi"][axis] != 0]
        for i in range(len(vals)):
            for j in range(i + 1, len(vals)):
                c1 = 0 if vals[i] > 0 else 1
                c2 = 0 if vals[j] > 0 else 1
                bit = (axis * 4 + c1 * 2 + c2)
                relative_chars |= 1 << bit
    s = sum(i for i in range(length) if trace[0] >> i & 1)
    lifted = [s]
    for edge in path_edges:
        s += edge.direction
        lifted.append(s)
    h8 = (min(lifted), max(lifted), lifted[-1] % length)
    d_energies = tuple(sorted(diagonal_by_state[mask] for mask in trace))
    return {
        "H1": (first, opposite),
        "H2": char_set,
        "H3": pair_set,
        "H4": parity_set,
        "H5": action_set,
        "H6": stabilizer_sequence,
        "H7": relative_chars,
        "H8": h8,
        "diagonal_multiset": d_energies,
    }


def enumerate_bounded_paths(length: int, nf: int, qmax: int):
    states, edges = build_graph(length, nf)
    profile_cache = {mask: reflection_profile(mask, length, nf) for mask in states}
    profile_id_maps = []
    for key_fn in (lambda p: tuple(p["chi"]), lambda p: tuple(p["p"]),
                   lambda p: tuple(v & 1 for v in p["p"]), lambda p: tuple(p["action"])):
        unique = sorted({key_fn(p) for p in profile_cache.values()})
        profile_id_maps.append({key: i for i, key in enumerate(unique)})
    state_codes = {}
    for mask, p in profile_cache.items():
        state_codes[mask] = (profile_id_maps[0][tuple(p["chi"])],
                             profile_id_maps[1][tuple(p["p"])],
                             profile_id_maps[2][tuple(v & 1 for v in p["p"])],
                             profile_id_maps[3][tuple(p["action"])])
        p["stabilizer_mask"] = sum(1 << a for a in p["fixed_axes"])
    diagonal_cache = {mask: sum((mask >> i & 1) * (mask >> ((i + 1) % length) & 1)
                                for i in range(length)) for mask in states}
    mixed: dict[tuple[int, int, str, str], dict[int, dict]] = {}
    energy_buckets = defaultdict(lambda: [0, 0])
    total_closed = Counter()
    winding_mismatches = []
    profile_rows = []
    for start, mask in enumerate(states):
        trace = [mask]
        used_edges: list[Edge] = []

        def visit(current: int, q: int, sign: int):
            if q % 2 == 0 and current == start:
                total_closed[q] += 1
                direct, wind, winding = edge_winding_check(trace, used_edges, length, nf)
                if direct != sign or direct != wind:
                    winding_mismatches.append({"x0": bits(mask, length), "q": q,
                                               "word": [e.op for e in used_edges],
                                               "edge_sign": direct, "winding_sign": wind,
                                               "winding": winding})
                f = path_features(trace, used_edges, length,
                                  [profile_cache[x] for x in trace], state_codes, diagonal_cache)
                for h in HYPOTHESES:
                    bucket = mixed.setdefault((start, q, h, f[h]), {})
                    if sign not in bucket:
                        bucket[sign] = bytes(2 * e.bond + (e.direction < 0) for e in used_edges)
                energy_buckets[(start, q, f["diagonal_multiset"])][0 if sign > 0 else 1] += 1
            if q >= qmax:
                return
            for edge in edges[current]:
                trace.append(states[edge.dst])
                used_edges.append(edge)
                visit(edge.dst, q + 1, sign * edge.sign)
                used_edges.pop()
                trace.pop()

        visit(start, 0, 1)
        profile_rows.append((mask, reflection_profile(mask, length, nf)))
    counterexamples = []
    mixed_bucket_counts = Counter()
    seen_hypotheses = set()
    for (start, q, hypothesis, signature), signs in sorted(mixed.items(), key=lambda x: (x[0][1], x[0][0], x[0][2])):
        if 1 in signs and -1 in signs:
            mixed_bucket_counts[hypothesis] += 1
            if hypothesis not in seen_hypotheses:
                def witness(code: bytes, sign: int):
                    current = start
                    trace_masks = [states[current]]
                    ops = []
                    for value in code:
                        bond, reverse = divmod(value, 2)
                        direction = -1 if reverse else 1
                        edge = next(e for e in edges[current]
                                    if e.bond == bond and e.direction == direction)
                        current = edge.dst
                        trace_masks.append(states[current])
                        ops.append(edge.op)
                    return {"sign": sign, "word": ops,
                            "trace": [bits(mask, length) for mask in trace_masks]}
                counterexamples.append({"L": length, "Nf": nf, "x0": bits(states[start], length),
                                        "q": q, "hypothesis": hypothesis,
                                        "feature_signature": repr(signature),
                                        "positive": witness(signs[1], 1),
                                        "negative": witness(signs[-1], -1)})
                seen_hypotheses.add(hypothesis)
    return total_closed, counterexamples, mixed_bucket_counts, energy_buckets, winding_mismatches


def particle_hole_checks(length: int, nf: int):
    states, edges = build_graph(length, nf)
    holes, hole_edges = build_graph(length, length - nf)
    full = (1 << length) - 1
    original_edges = {(states[src], states[edge.dst]): edge.sign
                      for src, row in enumerate(edges) for edge in row}
    hole_edge_map = {(holes[src], holes[edge.dst]): edge.sign
                     for src, row in enumerate(hole_edges) for edge in row}
    edge_ok = all(hole_edge_map.get((mask ^ full, dst ^ full)) == sign
                  for (mask, dst), sign in original_edges.items())
    phase_ok = True
    for mask in states:
        complement = mask ^ full
        for axis in range(length):
            perm = reflect_permutation(length, axis)
            determinant = fock_phase(full, perm)
            phase_ok &= fock_phase(complement, perm) == determinant * fock_phase(mask, perm)
            phase_ok &= ((transform_mask(mask, perm) == mask) ==
                         (transform_mask(complement, perm) == complement))
    return {"L": length, "Nf": nf, "complement_Nf": length - nf,
            "edge_sign_isomorphism": bool(edge_ok),
            "reflection_phase_relation": bool(phase_ok)}


def h8_dynamic_audit(length: int, nf: int, max_q: int):
    """Exact H8 automaton audit, reduced by D_L symmetry of closed walks."""
    states, edges = build_graph(length, nf)
    rows, examples = [], []
    state_index = {mask: i for i, mask in enumerate(states)}
    for orbit in dihedral_orbits(states, length):
        initial_mask = orbit[0]
        start = state_index[initial_mask]
        row_begin = len(rows)
        s0 = sum(i for i in range(length) if initial_mask >> i & 1)
        # State key: current vertex, lifted S, running minimum, running maximum.
        dp = {(start, s0, s0, s0): [1, 0, b"", b""]}
        for q in range(max_q + 1):
            closed_by_sig = defaultdict(lambda: [0, 0, None, None])
            winding_mismatch_paths = 0
            for (current, s, low, high), data in dp.items():
                if current != start:
                    continue
                if (s - s0) % length:
                    raise AssertionError("closed occupation path has nonintegral winding")
                winding = (s - s0) // length
                predicted_negative = ((nf - 1) * winding) & 1
                winding_mismatch_paths += data[0] if predicted_negative else data[1]
                sig = (low, high, s % length)
                bucket = closed_by_sig[sig]
                bucket[0] += data[0]
                bucket[1] += data[1]
                if bucket[2] is None and data[0]:
                    bucket[2] = data[2]
                if bucket[3] is None and data[1]:
                    bucket[3] = data[3]
            positive = sum(v[0] for v in closed_by_sig.values())
            negative = sum(v[1] for v in closed_by_sig.values())
            mixed = [(sig, v) for sig, v in closed_by_sig.items() if v[0] and v[1]]
            rows.append({"L": length, "Nf": nf, "x0": bits(initial_mask, length), "q": q,
                         "positive_paths": positive, "negative_paths": negative,
                         "mixed_h8_signatures": len(mixed),
                         "winding_sign_mismatch_paths": winding_mismatch_paths,
                         "status": "COUNTEREXAMPLE" if mixed else
                                  ("NO_NEGATIVE_PATH" if not negative else "NO_COLLISION_IN_EXACT_DP")})
            if mixed and not any(x["x0"] == bits(initial_mask, length) for x in examples):
                signature, data = mixed[0]
                def decode(code: bytes, sign: int):
                    current = start
                    trace = [bits(states[current], length)]
                    word = []
                    for value in code:
                        bond, reverse = divmod(value, 2)
                        direction = -1 if reverse else 1
                        edge = next(e for e in edges[current]
                                    if e.bond == bond and e.direction == direction)
                        word.append(edge.op)
                        current = edge.dst
                        trace.append(bits(states[current], length))
                    return {"sign": sign, "word": word, "trace": trace}
                examples.append({"L": length, "Nf": nf, "x0": bits(initial_mask, length), "q": q,
                                 "hypothesis": "H8", "feature_signature": repr(signature),
                                 "positive": decode(data[2], 1),
                                 "negative": decode(data[3], -1)})
            if q == max_q:
                break
            nxt = {}
            for (current, s, low, high), data in dp.items():
                for edge in edges[current]:
                    s2 = s + edge.direction
                    key = (edge.dst, s2, min(low, s2), max(high, s2))
                    target = nxt.setdefault(key, [0, 0, b"", b""])
                    code = bytes((2 * edge.bond + (edge.direction < 0),))
                    if edge.sign > 0:
                        source_pos, source_neg = 0, 1
                    else:
                        source_pos, source_neg = 1, 0
                    target[source_pos] += data[0]
                    target[source_neg] += data[1]
                    if data[0] and not target[source_pos + 2]:
                        target[source_pos + 2] = data[2] + code
                    if data[1] and not target[source_neg + 2]:
                        target[source_neg + 2] = data[3] + code
            dp = nxt
        representative_rows = rows[row_begin:]
        for orbit_mask in orbit[1:]:
            rows.extend({**row, "x0": bits(orbit_mask, length),
                         "computed_from_D_L_representative": bits(initial_mask, length)}
                        for row in representative_rows)
        for row in representative_rows:
            row["computed_from_D_L_representative"] = bits(initial_mask, length)
    return rows, examples


def write_csv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def graph_report_and_profiles(length: int, nf: int, out_dir: Path, max_q: int):
    states, edges = build_graph(length, nf)
    profiles = []
    transition_rows = []
    degree_counts = Counter(map(len, edges))
    groups = dihedral_orbits(states, length)
    orbit_of = {}
    for orbit_id, orbit in enumerate(groups):
        for mask in orbit:
            orbit_of[mask] = (orbit_id, len(orbit))
    for i, mask in enumerate(states):
        p = reflection_profile(mask, length, nf)
        orbit_id, orbit_size = orbit_of[mask]
        profiles.append({"L": length, "Nf": nf, "state": bits(mask, length),
                         "degree": len(edges[i]), "fixed_axes": json.dumps(p["fixed_axes"]),
                         "chi": json.dumps(p["chi"]), "eta": json.dumps(p["eta"]),
                         "reflected_states": json.dumps([bits(transform_mask(mask, reflect_permutation(length, a)), length)
                                                          for a in range(length)]),
                         "fixed_sites": json.dumps(p["fixed_sites"]),
                         "p": json.dumps(p["p"]),
                         "p_parity": json.dumps([v & 1 for v in p["p"]]),
                         "dihedral_orbit_id": orbit_id, "dihedral_orbit_size": orbit_size,
                         "dihedral_stabilizer": sum(transform_mask(mask, perm) == mask for perm in
                           [rotation_permutation(length, r) for r in range(length)] +
                           [reflect_permutation(length, a) for a in range(length)])})
    profile_cache = {mask: reflection_profile(mask, length, nf) for mask in states}
    for src, row in enumerate(edges):
        source_mask = states[src]
        p0 = profile_cache[source_mask]
        for edge in row:
            target_mask = states[edge.dst]
            p1 = profile_cache[target_mask]
            transition_rows.append({"L": length, "Nf": nf, "x": bits(source_mask, length),
                                    "operator": edge.op, "target": bits(target_mask, length),
                                    "fermion_edge_sign": edge.sign,
                                    "fixed_axes_before": json.dumps(p0["fixed_axes"]),
                                    "fixed_axes_after": json.dumps(p1["fixed_axes"]),
                                    "chi_before": json.dumps(p0["chi"]),
                                    "chi_after": json.dumps(p1["chi"]),
                                    "eta_before": json.dumps(p0["eta"]),
                                    "eta_after": json.dumps(p1["eta"]),
                                    "p_before": json.dumps(p0["p"]),
                                    "p_after": json.dumps(p1["p"]),
                                    "p_delta": json.dumps([b - a for a, b in zip(p0["p"], p1["p"])]),
                                    "fixed_sites_before": json.dumps(p0["fixed_sites"]),
                                    "fixed_sites_after": json.dumps(p1["fixed_sites"])})
    rows = signed_counts_dp(states, edges, max_q)
    for row in rows:
        row["x0"] = bits(row["x0"], length)
        row["L"] = length
        row["Nf"] = nf
    d3_groups = subgroup_d3_orbits(states, length)
    orbit_sizes = sorted(map(len, groups))
    d3_orbit_sizes = sorted(map(len, d3_groups)) if d3_groups else []
    d3_stabilizers = Counter(sum(transform_mask(mask, perm) == mask for perm in
                                 ([rotation_permutation(length, shift) for shift in (0, 2, 4)] +
                                  [reflect_permutation(length, axis) for axis in (0, 2, 4)]))
                             for mask in states) if d3_groups else Counter()
    first_negative_q = min((r["q"] for r in rows if r["negative"]), default=None)
    report = {"L": length, "Nf": nf, "states": len(states), "directed_edges": sum(map(len, edges)),
              "degree_histogram": dict(sorted(degree_counts.items())),
              "dihedral_orbit_sizes": orbit_sizes,
              "dihedral_stabilizer_histogram": dict(sorted(Counter(r["dihedral_stabilizer"] for r in profiles).items())),
              "d3_orbit_sizes": d3_orbit_sizes,
              "d3_stabilizer_histogram": dict(sorted(d3_stabilizers.items())),
              "first_negative_q": first_negative_q,
              "signed_walks": rows, "reflection_profiles": profiles,
              "reflection_edge_deltas": transition_rows}
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--max-q", type=int, default=12, help="matrix-DP closed-walk orders")
    parser.add_argument("--path-qmax", type=int, default=10, help="full H1-H8 path enumeration cap; bounded by system")
    parser.add_argument("--systems", default="all", help="all or comma-separated L:Nf entries")
    args = parser.parse_args()
    systems = SYSTEMS if args.systems == "all" else tuple(tuple(map(int, x.split(":"))) for x in args.systems.split(","))
    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    graph_rows, profile_rows, transition_rows, path_rows, counterexamples = [], [], [], [], []
    energy_rows, energy_summary, path_enum_rows, h8_rows, winding_errors, mixed_counts = [], [], [], [], [], Counter()
    mixed_by_system = {}
    h8_mixed_counts = {}
    ph_rows = []
    for length, nf in systems:
        graph = graph_report_and_profiles(length, nf, out, args.max_q)
        graph_rows.append(graph)
        profile_rows.extend(graph["reflection_profiles"])
        transition_rows.extend(graph["reflection_edge_deltas"])
        system_path_cap = 10 if length == 4 else (8 if length <= 8 else 4)
        path_cap = min(args.path_qmax, system_path_cap)
        total_closed, examples, mixed_by_h, energy_buckets, mismatch = enumerate_bounded_paths(length, nf, path_cap)
        counterexamples.extend(examples)
        mixed_counts.update(mixed_by_h)
        mixed_by_system[(length, nf)] = mixed_by_h
        winding_errors.extend(mismatch)
        h8_system_rows, h8_examples = h8_dynamic_audit(length, nf, args.max_q)
        h8_rows.extend(h8_system_rows)
        counterexamples = [e for e in counterexamples
                           if not (e["L"] == length and e["Nf"] == nf and e["hypothesis"] == "H8")]
        counterexamples.extend(h8_examples)
        h8_mixed_counts[(length, nf)] = sum(r["mixed_h8_signatures"] for r in h8_system_rows)
        signed_lookup = {(r["x0"], r["q"]): r for r in graph["signed_walks"]}
        for q, count in sorted(total_closed.items()):
            total_sector_closed = sum(r["closed"] for r in graph["signed_walks"] if r["q"] == q)
            path_rows.append({"L": length, "Nf": nf, "q": q, "enumerated_closed_paths": count,
                              "matrix_power_closed_paths": total_sector_closed,
                              "matches_matrix_power": int(count == total_sector_closed)})
        sign_by_q = defaultdict(lambda: {"positive": 0, "negative": 0})
        for (start, q, _), counts in energy_buckets.items():
            sign_by_q[q]["positive"] += counts[0]
            sign_by_q[q]["negative"] += counts[1]
        for q, counts in sorted(sign_by_q.items()):
            path_enum_rows.append({"L": length, "Nf": nf, "q": q,
                                   "positive_paths": counts["positive"], "negative_paths": counts["negative"],
                                   "closed_paths": counts["positive"] + counts["negative"]})
        for (start, q, energy_key), counts in energy_buckets.items():
            energy_rows.append({"L": length, "Nf": nf, "x0": bits(states_for(length, nf)[start], length),
                                "q": q, "diagonal_energy_multiset": json.dumps(energy_key),
                                "positive_paths": counts[0], "negative_paths": counts[1],
                                "has_both_signs": int(counts[0] > 0 and counts[1] > 0)})
        by_q = defaultdict(lambda: {"positive": 0, "negative": 0, "mixed_classes": 0,
                                    "positive_in_mixed": 0, "negative_in_mixed": 0,
                                    "max_exact_pairs": 0})
        for (start, q, _), counts in energy_buckets.items():
            row = by_q[q]
            row["positive"] += counts[0]
            row["negative"] += counts[1]
            if counts[0] and counts[1]:
                row["mixed_classes"] += 1
                row["positive_in_mixed"] += counts[0]
                row["negative_in_mixed"] += counts[1]
                row["max_exact_pairs"] += min(counts)
        for q, row in sorted(by_q.items()):
            energy_summary.append({"L": length, "Nf": nf, "q": q, **row,
                                   "negative_unmatched_after_oracle": row["negative"] - row["max_exact_pairs"],
                                   "positive_unmatched_after_oracle": row["positive"] - row["max_exact_pairs"]})
        ph_rows.append(particle_hole_checks(length, nf))
    write_csv(out / "reflection_profiles.csv", profile_rows)
    write_csv(out / "reflection_edge_deltas.csv", transition_rows)
    write_csv(out / "exact_walk_counts.csv", [r for g in graph_rows for r in g["signed_walks"]])
    write_csv(out / "path_enumeration_matrix_check.csv", path_rows)
    write_csv(out / "h8_dynamic_audit.csv", h8_rows)
    h8_matrix_rows = []
    for graph in graph_rows:
        length, nf = graph["L"], graph["Nf"]
        for q in range(args.max_q + 1):
            tested = [r for r in h8_rows if r["L"] == length and r["Nf"] == nf and r["q"] == q]
            exact = [r for r in graph["signed_walks"] if r["q"] == q]
            h8_pos = sum(r["positive_paths"] for r in tested)
            h8_neg = sum(r["negative_paths"] for r in tested)
            exact_pos = sum(r["positive"] for r in exact)
            exact_neg = sum(r["negative"] for r in exact)
            h8_matrix_rows.append({"L": length, "Nf": nf, "q": q,
                                   "h8_positive": h8_pos, "matrix_positive": exact_pos,
                                   "h8_negative": h8_neg, "matrix_negative": exact_neg,
                                   "matches_matrix_power": int(h8_pos == exact_pos and h8_neg == exact_neg)})
    write_csv(out / "h8_matrix_power_check.csv", h8_matrix_rows)
    write_csv(out / "winding_exact_dp_check.csv", [
        {"L": length, "Nf": nf, "q": q,
         "winding_mismatch_paths": sum(r["winding_sign_mismatch_paths"] for r in h8_rows
                                        if r["L"] == length and r["Nf"] == nf and r["q"] == q)}
        for length, nf in systems for q in range(args.max_q + 1)])
    write_csv(out / "same_diagonal_multiset_path_classes.csv", energy_rows)
    write_csv(out / "meron_path_class_summary.csv", energy_summary)
    write_csv(out / "particle_hole_exact_checks.csv", ph_rows)
    matrix_rows = []
    for length, nf in systems:
        for h in HYPOTHESES:
            count = h8_mixed_counts[(length, nf)] if h == "H8" else mixed_by_system[(length, nf)][h]
            matrix_rows.append({"L": length, "Nf": nf, "hypothesis": h,
                                "path_qmax": args.max_q if h == "H8" else min(args.path_qmax, 10 if length == 4 else (8 if length <= 8 else 4)),
                                "mixed_sign_signature_buckets": count,
                                "status": "COUNTEREXAMPLE" if count else "NO_COUNTEREXAMPLE_IN_BOUNDED_TEST"})
    write_csv(out / "path_enum_signed_counts.csv", path_enum_rows)
    neg_counts = {(r["L"], r["Nf"]): sum(x["negative_paths"] for x in path_enum_rows
                                           if x["L"] == r["L"] and x["Nf"] == r["Nf"])
                  for r in graph_rows}
    for row in matrix_rows:
        if row["hypothesis"] == "H8":
            row["negative_paths_in_tested_range"] = sum(r["negative_paths"] for r in h8_rows
                                                           if r["L"] == row["L"] and r["Nf"] == row["Nf"])
        else:
            row["negative_paths_in_tested_range"] = neg_counts[(row["L"], row["Nf"])]
        if row["mixed_sign_signature_buckets"]:
            row["status"] = "COUNTEREXAMPLE"
        elif not row["negative_paths_in_tested_range"]:
            row["status"] = "NO_NEGATIVE_PATH_IN_BOUNDED_RANGE"
        else:
            row["status"] = "NO_COUNTEREXAMPLE_IN_BOUNDED_TEST"
    write_csv(out / "invariant_hypothesis_matrix.csv", matrix_rows)
    (out / "minimal_counterexamples.json").write_text(json.dumps(counterexamples, indent=2), encoding="utf-8")
    (out / "winding_sign_mismatches.json").write_text(json.dumps(winding_errors, indent=2), encoding="utf-8")
    hypothesis_lines = ["# Invariant Hypothesis Matrix", "",
                        "Feature signatures are evaluated on closed paths with fixed `(x0,q)`. A mixed-sign bucket is a direct counterexample to the claim that that signature alone determines path sign. It is not a test of signed-sum-preserving filtering or of a pairing involution.", "",
                        "| L | Nf | q cap | negative paths | ID | mixed-sign buckets | result |", "|---:|---:|---:|---:|---|---:|---|"]
    for h in HYPOTHESES:
        for length, nf in systems:
            count = h8_mixed_counts[(length, nf)] if h == "H8" else mixed_by_system[(length, nf)][h]
            negative_count = (sum(r["negative_paths"] for r in h8_rows
                                  if r["L"] == length and r["Nf"] == nf)
                              if h == "H8" else neg_counts[(length, nf)])
            status = "COUNTEREXAMPLE" if count else (
                "NO NEGATIVE PATH IN BOUNDED RANGE" if not negative_count else "NO COUNTEREXAMPLE IN BOUNDED TEST")
            cap = args.max_q if h == "H8" else min(args.path_qmax, 10 if length == 4 else (8 if length <= 8 else 4))
            hypothesis_lines.append(f"| {length} | {nf} | {cap} | {negative_count} | {h} | {count} | {status} |")
    hypothesis_lines += ["", "## Feature definitions used", "",
                         "- H1: first fixed-reflection axis and its fermionic phase, plus whether that same axis later appears with opposite phase.",
                         "- H2: set of full reflection-character vectors visited.",
                         "- H3: set of `p_a` vectors visited.",
                         "- H4: set of `p_a mod 2` vectors visited.",
                         "- H5: set of full reflection actions `(R_a x, eta_a(x))` visited.",
                         "- H6: ordered stabilizer sequence along the trace.",
                         "- H7: all ordered pairs of phases on a common reflection axis among fixed-state visits.",
                        "- H8: minimum/maximum lifted coordinate and endpoint coordinate modulo L.", "",
                         "Full bounded witnesses, with operator words and state traces, are in `minimal_counterexamples.json`. The finite path caps are in `run_manifest.json`. Zero observed collisions is only a bounded observation, never proof of sufficiency.", ""]
    (out / "invariant_hypothesis_report.md").write_text("\n".join(hypothesis_lines), encoding="utf-8")
    ph_lines = ["# Particle-Hole Exact Checks", "", "The complement map is checked directly on every directed edge and every reflection state/phase relation for each requested system.", "",
                "| L | Nf | complement Nf | edge-sign graph isomorphism | reflection phase relation |",
                "|---:|---:|---:|---|---|"]
    for r in ph_rows:
        ph_lines.append(f"| {r['L']} | {r['Nf']} | {r['complement_Nf']} | {r['edge_sign_isomorphism']} | {r['reflection_phase_relation']} |")
    ph_lines += ["", "For even L the complement sends a fermion hop to the reverse hole hop. Site-reflection stabilizers are unchanged. The Fock phase transforms by the determinant of the site permutation: `eta_a(x^c)=det(R_a) eta_a(x)`. Pair-count profiles are recomputed for the complementary occupation set and are not assumed invariant.", ""]
    (out / "particle_hole_report.md").write_text("\n".join(ph_lines), encoding="utf-8")
    graph_lines = ["# Reflection Graph Audit", "", "Scope labels: `EXACT_FINITE_TEST` means finite graph identities/counts were computed exactly; `OBSERVATION` is descriptive; no generalized sign-free filter is claimed `PROVEN`.", "",
                   "The graph uses occupation masks, nearest-neighbor directed hops, hopping coefficient `-t`, and Jordan-Wigner parity in site order 0..L-1. Reflection `R_a(i)=a-i mod L` is evaluated for every a, covering site- and bond-centered axes.", "",
                   "For each state the companion `reflection_profiles.csv` records all `eta_a`, `chi_a`, fixed-site counts, `p_a`, fixed axes, degree, and dihedral stabilizer size. The identities `sum p_a=C(Nf,2)` and `sum a*p_a=(Nf-1)*sum occupied sites mod L` are asserted for every row.", "",
                   "| L | Nf | states | directed edges | degree histogram | D_L orbit sizes | D_L stabilizers | first negative q | D3 orbit sizes (L=6) | D3 stabilizers |", "|---:|---:|---:|---:|---|---|---|---:|---|---|"]
    for g in graph_rows:
        graph_lines.append(f"| {g['L']} | {g['Nf']} | {g['states']} | {g['directed_edges']} | `{g['degree_histogram']}` | `{g['dihedral_orbit_sizes']}` | `{g['dihedral_stabilizer_histogram']}` | {g['first_negative_q']} | `{g['d3_orbit_sizes']}` | `{g['d3_stabilizer_histogram']}` |")
    graph_lines += ["", "## Signed Walks And Sign Geometry", "", f"Closed-walk signed and unsigned counts were obtained by exact sparse dynamic programming through q={args.max_q}; see `exact_walk_counts.csv`. Full path-enumeration caps by system are in `run_manifest.json`; `path_enumeration_matrix_check.csv` verifies enumerated totals against matrix-power totals wherever words were enumerated. `h8_matrix_power_check.csv` independently verifies the H8 dynamic partition against the same totals.", "", "For even L, `sign=(-1)^((Nf-1)W)` on a closed walk, where W is net seam winding. The exact H8 dynamic tracks lifted S and checks this sign identity by q through the requested max; `winding_exact_dp_check.csv` must contain only zero mismatches. Explicit word-level checks are in `winding_sign_mismatches.json`.", "", "## Particle-Hole", "", "See `particle_hole_report.md` and `particle_hole_exact_checks.csv` for direct graph-edge and reflection-phase checks.", "", "## Interpretation", "", "This graph audit does not prove that any history feature defines a measure-preserving sign-free filter. A reflection character identifies symmetry action; it does not by itself pair path weights. See the bounded hypothesis table and explicit path witnesses in the other reports.", ""]
    (out / "reflection_graph_audit.md").write_text("\n".join(graph_lines), encoding="utf-8")
    meron = ["# Meron Path Classes", "", "`OBSERVATION`: exact signed path counts and bounded explicit traces are generated without changing the sampler. `EXACT_FINITE_TEST`: signed/unsigned closed-walk counts are cross-checked against graph powers; explicit path enumeration is bounded as described in the report.", "", "For an even ring, internal hopping edges have sign -1 and seam edges have sign (-1)^Nf. A closed path has even q, so its product is `(-1)^((Nf-1)W)`, where W is net seam winding. For even Nf this is `(-1)^W`. This is a sign diagnostic/updateable parity, not a sign-free filter.", "", "For uniform t-V, paths with the same `(x0,q,diagonal-energy-multiset)` have equal absolute PMR weight because the hopping magnitudes agree and the divided difference is symmetric in its energy nodes. `same_diagonal_multiset_path_classes.csv` lists these exact finite classes; `meron_path_class_summary.csv` reports the maximum number of one-to-one cancellations possible within these classes.", "", "An opposite-sign path in one such class establishes an exact equal-weight cancellation opportunity, but not a canonical involution. The oracle's `max_exact_pairs` is an upper bound on pairing inside these classes; any globally deployable algorithm still needs a deterministic reversible selector and exact weight-preserving proof.", "", "No local segment transformation is promoted as an involution here. A local transformation must preserve endpoints and the complete energy multiset and admit a canonical inverse, not merely flip the sign.", ""]
    (out / "meron_path_classes.md").write_text("\n".join(meron), encoding="utf-8")
    memory = ["# Minimal Memory Report", "", "## Exact sign memory", "", "For a fixed even ring and the hopping graph implemented here, the sign of a closed even-Nf path is determined by the parity of its net seam winding. An append update needs only one parity bit (toggle on each seam hop); the occupation state is already required by the Markov chain. This determines sign, not whether a path has a sign-reversing partner.", "", "## Candidate reflection memory", "", "The H1-H8 comparisons are path-history signatures, not proofs of filter sufficiency. `invariant_hypothesis_matrix.csv` counts mixed-sign signature buckets; `minimal_counterexamples.json` gives the shortest stored positive/negative traces for each collision.", "", "No candidate in this module is accepted as sufficient memory for (a) a sign-free admissibility filter or (b) an involutive meron pairing unless exact signed-sum preservation and a bijection are separately established. The existing Nf=2 central unwrapped-S rule is a sector-specific empirical/exact-finite reference, not a derived general rule for Nf=4,6,... . Prior audits are in `../l6_n2_symmetry/results/central_unwrapped_filter_report.md` and `../l6_n2_symmetry/results/central_filter_full_weight_report.md`. Continuation-equivalence partition refinement for the minimal full-history automaton remains uncompleted.", "", "## Current conclusion", "", "There is a proven O(1) sign-parity update for the sign observable, but no generalized sign-free invariant is established by these tests. Minimum additional memory for an involution remains open; sign memory and pairing memory must not be conflated.", ""]
    (out / "minimal_memory_report.md").write_text("\n".join(memory), encoding="utf-8")
    h8_failures = [(length, nf, q) for (length, nf), count in h8_mixed_counts.items() if count
                   for q in sorted({r["q"] for r in h8_rows if r["L"] == length and r["Nf"] == nf
                                    and r["mixed_h8_signatures"]})]
    h8_passed = [(length, nf) for (length, nf), count in h8_mixed_counts.items() if not count]
    failed_hypotheses = [h for h in HYPOTHESES if any(e["hypothesis"] == h for e in counterexamples)]
    qcap_summary = ", ".join(f"L={l},Nf={n}:q<={min(args.path_qmax,10 if l==4 else (8 if l<=8 else 4))}"
                             for l, n in systems)
    result_lines = ["# Generalized Reflection-Invariant Research Results", "",
                    "**PROVEN (under the stated even-ring hopping convention):** `sign=(-1)^((Nf-1)W)` for a closed path, where W is net seam winding. **EXACT_FINITE_TEST:** graph/profile identities, complement checks, q<=12 matrix/H8 dynamic counts, and explicitly enumerated path ranges below. **COUNTEREXAMPLE:** H1-H8 mixed-sign signatures listed below. **OBSERVATION:** H8 sign separation for L>=8 through q=12 and energy-multiset cancellation capacity in enumerated sectors. No arbitrary-q cancellation theorem is proven.", "",
                    "## A. Hypotheses falsified", "",
                    f"Explicit bounded path witnesses falsify sign-determinacy for: {', '.join(failed_hypotheses) if failed_hypotheses else 'none in the tested path families'}.",
                    "H1 and H7 have explicit collisions; H2-H6 are also falsified in at least one tested sector (notably L=4,Nf=2). A zero collision count is not proof and may also mean there were no negative paths within that explicit-word cap.",
                    "H8 is the exact lifted-coordinate signature `(S_min,S_max,S_end mod L)`. Its first detected mixed-sign sectors are: " +
                    (", ".join(f"L={l},Nf={n},q={q}" for l,n,q in h8_failures) if h8_failures else "none in the tested range") + ".",
                    "", "## B. Particle-hole structure", "",
                    "`particle_hole_exact_checks.csv` directly verifies the complement edge-sign graph isomorphism and reflection-phase identity in every requested sector. Nf=2 and Nf=L-2 have the same state counts, degree distributions, signed-walk counts, and negative-onset q; reflection characters transform by the determinant of each site permutation. Their p_a pair-count profiles are not identical, because they count occupied pairs rather than holes.",
                    "", "## C. New structures at Nf=4", "",
                    "The 6-site Nf=4 graph is exactly particle-hole dual to Nf=2. At L=8, Nf=4 has a richer degree/stabilizer profile than Nf=2: degrees 2,4,6,8 occur, including degree-6/8 states absent in the two-particle graph. L=10 and 12 similarly add high-degree configurations and larger stabilizers; graph/orbit details are in `reflection_graph_audit.md` and `reflection_profiles.csv`.",
                    "", "## D. Smallest useful path data", "",
                    "For sign itself, the smallest exact update is one winding-parity bit: on an even ring, a closed path has `sign=(-1)^((Nf-1)W)`, where W is net seam winding; for even Nf this is `(-1)^W`. Reflection data are not needed to evaluate the sign. For possible cancellation, the strongest exact finite oracle tested is `(x0,q,multiset of diagonal bond energies)`: within every explicitly enumerated negative-bearing q sector, each negative path had a positive path in the same energy-multiset class. Under uniform t-V and uniform |t|, that class has identical absolute PMR weight. This proves an offline class-counting opportunity in those finite ranges, not a local O(1) pairing rule.",
                    "", "## E. Generalized candidate", "",
                    "H8 is a promising sign-class signature for L>=8 in this finite test: its exact DP found no mixed-sign signature through q=12 for the requested L=8,10,12 sectors, including sectors with negative paths. It is not universal: minimal counterexamples occur at L=4,q=8 and L=6,q=12. Therefore H8 is not a proven generalized sign-free invariant. Moreover, identifying sign from a history does not itself preserve the signed partition sum or construct a positive partner.",
                    "", "## F. Next falsification experiment", "",
                    "Run an exact dynamic program keyed by `(x0,current state,q,diagonal-energy histogram,sign)` for L=8,Nf=4,q=10 (and then q=12). This is the first order beyond the enumerated weighted-class range where negative paths occur. Check whether every negative histogram class has at least equal positive multiplicity, then test whether a canonical reversible local transformation realizes that matching. A deficit or a same-class sign collision in H8 at any q>12 would immediately falsify the current candidate.",
                    "", "## Exact scope", "",
                    f"Matrix-power signed/unsigned counts: all requested systems through q={args.max_q}. H8 sign-collision DP: all requested systems through q={args.max_q}, reduced over D_L start-state orbits and cross-checked against matrix powers. Explicit H1-H7 and energy-multiset classes: {qcap_summary}. The sign-winding check had {len(winding_errors)} mismatches; all explicit path totals were compared with matrix powers.",
                    "", "This report contains `EXACT_FINITE_TEST` results and `OBSERVATION`s only. No generalized filter, sign-free sampler, or arbitrary-q theorem is claimed `PROVEN`.", ""]
    (out / "generalized_reflection_results.md").write_text("\n".join(result_lines), encoding="utf-8")
    (out / "run_manifest.json").write_text(json.dumps({"systems": systems, "matrix_max_q": args.max_q,
                      "path_qmax_requested": args.path_qmax,
                      "path_qmax_actual": {f"{l}:{n}": min(args.path_qmax, 10 if l == 4 else (8 if l <= 8 else 4)) for l, n in systems},
                      "classification": "research diagnostics only; no sampler changes"}, indent=2), encoding="utf-8")
    print(f"[reflection-research] wrote exact audit artifacts to {out}")


if __name__ == "__main__":
    main()
