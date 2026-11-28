#!/usr/bin/env python3
"""Exact signed-walk and symmetry audit for periodic spinless fermions."""

import argparse
import csv
import gzip
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path


QS = (0, 2, 4, 6, 8, 10)


def state_bits(mask, length):
    return "".join("1" if mask & (1 << i) else "0" for i in range(length))


def transform_mask(mask, perm):
    out = 0
    for i, j in enumerate(perm):
        if mask & (1 << i):
            out |= 1 << j
    return out


def fock_phase(mask, perm):
    mapped = [perm[i] for i in range(len(perm)) if mask & (1 << i)]
    inversions = sum(mapped[i] > mapped[j] for i in range(len(mapped)) for j in range(i + 1, len(mapped)))
    return -1 if inversions & 1 else 1


def permutations(length):
    rotations = [(f"C{k}", tuple((i + k) % length for i in range(length))) for k in range(length)]
    reflections = [(f"S{a}", tuple((a - i) % length for i in range(length))) for a in range(length)]
    return rotations + reflections


def subgroup_d3(length):
    if length != 6:
        return []
    return [(f"C{2*k}", tuple((i + 2*k) % length for i in range(length))) for k in range(3)] + [
        (f"R{k}", tuple((2*k - i) % length for i in range(length))) for k in range(3)
    ]


def reflection_axes(length):
    return [(f"R{k}", tuple((2*k - i) % length for i in range(length))) for k in range(length // 2)]


def states_for(length, particles):
    masks = []
    for sites in itertools.combinations(range(length), particles):
        mask = sum(1 << i for i in sites)
        masks.append(mask)
    return masks


def build_graph(length, particles):
    states = states_for(length, particles)
    ids = {s: i for i, s in enumerate(states)}
    edges = [[] for _ in states]
    adjacency = [[0 for _ in states] for _ in states]
    for si, mask in enumerate(states):
        for bond in range(length):
            left, right = bond, (bond + 1) % length
            for label, src, dst, direction in ((f"R{bond}", left, right, 1), (f"L{bond}", right, left, -1)):
                if not (mask & (1 << src)) or mask & (1 << dst):
                    continue
                lo, hi = sorted((src, dst))
                between = sum(1 << k for k in range(lo + 1, hi))
                fermion_phase = -1 if (mask & between).bit_count() & 1 else 1
                sign = -fermion_phase  # hopping coefficient is -t, with t=1
                nxt = mask ^ (1 << src) ^ (1 << dst)
                ti = ids[nxt]
                edges[si].append({"dst": ti, "op": label, "sign": sign, "direction": direction})
                if adjacency[si][ti] != 0:
                    raise AssertionError("multiple hopping operators connect the same state pair")
                adjacency[si][ti] = sign
        edges[si].sort(key=lambda e: e["op"])
    return states, ids, edges, adjacency


def pauli_hamiltonian_matrix(path, states, length):
    index = {m: i for i, m in enumerate(states)}
    matrix = [[0j for _ in states] for _ in states]
    for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        tokens = line.split()
        if not tokens:
            continue
        coefficient = float(tokens[0])
        if (len(tokens) - 1) % 2:
            raise ValueError(f"malformed Pauli row {line_no}: {line}")
        operators = [(int(tokens[p]) - 1, tokens[p + 1].upper()) for p in range(1, len(tokens), 2)]
        if any(site < 0 or site >= length for site, _ in operators):
            raise ValueError(f"site outside L={length} in row {line_no}")
        for source in states:
            target = source
            amp = 1.0 + 0.0j
            for site, pauli in operators:
                occupied = bool(target & (1 << site))
                if pauli == "X":
                    target ^= 1 << site
                elif pauli == "Y":
                    amp *= -1j if occupied else 1j
                    target ^= 1 << site
                elif pauli == "Z":
                    amp *= -1 if occupied else 1
                else:
                    raise ValueError(f"unknown Pauli {pauli} in row {line_no}")
            if target in index:
                matrix[index[target]][index[source]] += coefficient * amp
    return matrix


def verify_pauli_hopping(path, states, length, adjacency):
    pm = pauli_hamiltonian_matrix(path, states, length)
    max_err = 0.0
    diagonal = []
    for i, state in enumerate(states):
        diagonal.append(float(pm[i][i].real))
        for j in range(len(states)):
            if i == j:
                continue
            err = abs(pm[i][j] - adjacency[i][j])
            max_err = max(max_err, err)
    if max_err > 1e-10:
        raise AssertionError(f"Pauli/Jordan-Wigner off-diagonal graph mismatch: max error {max_err}")
    return max_err, diagonal


def matmul(a, b):
    n = len(a)
    out = [[0] * n for _ in range(n)]
    for i in range(n):
        for k, aik in enumerate(a[i]):
            if aik:
                for j, bkj in enumerate(b[k]):
                    if bkj:
                        out[i][j] += aik * bkj
    return out


def matrix_power_diagonals(adjacency, qs):
    n = len(adjacency)
    signed = [[int(i == j) for j in range(n)] for i in range(n)]
    unsigned_a = [[abs(x) for x in row] for row in adjacency]
    unsigned = [[int(i == j) for j in range(n)] for i in range(n)]
    out = {}
    for q in range(max(qs) + 1):
        if q in qs:
            out[q] = ([signed[i][i] for i in range(n)], [unsigned[i][i] for i in range(n)])
        signed = matmul(signed, adjacency)
        unsigned = matmul(unsigned, unsigned_a)
    return out


def state_reflection_mask(mask, length, axes):
    bits = 0
    for k, (_, perm) in enumerate(axes):
        if transform_mask(mask, perm) == mask and fock_phase(mask, perm) == -1:
            bits |= 1 << k
    return bits


def symmetry_visits(trace, states, length, group):
    entries = []
    for t, si in enumerate(trace):
        mask = states[si]
        fixed = []
        for name, perm in group:
            if transform_mask(mask, perm) == mask:
                fixed.append(f"{name}:{'+' if fock_phase(mask, perm) > 0 else '-'}")
        if fixed:
            entries.append(f"{t}:{state_bits(mask, length)}[{','.join(fixed)}]")
    return entries


def conflict_order_string(order):
    return ">".join(f"R{k}" for k in order) if order else "none"


def orientation_string(order, axis_count):
    if len(order) < 2:
        return "none"
    steps = []
    for a, b in zip(order, order[1:]):
        delta = (b - a) % axis_count
        steps.append("+" if delta <= axis_count // 2 else "-")
    return ",".join(steps)


def filter_definitions(axis_count):
    filters = []
    for i in range(axis_count):
        filters.append((f"single_R{i}", lambda m, i=i: bool(m & (1 << i))))
    for i, j in itertools.combinations(range(axis_count), 2):
        filters.append((f"pair_R{i}_R{j}", lambda m, i=i, j=j: bool(m & (1 << i) and m & (1 << j))))
    filters.append(("union_pair_conflicts", lambda m, n=axis_count: m.bit_count() >= 2))
    filters.append(("any_odd_reflection_state", lambda m: m != 0))
    return filters


def local_two_step_catalog(edges, nstates):
    catalog = defaultdict(list)
    for u in range(nstates):
        for e1 in edges[u]:
            v = e1["dst"]
            for e2 in edges[v]:
                catalog[(u, e2["dst"])].append((e1["op"], e2["op"], v, e1["sign"] * e2["sign"]))
    for key in catalog:
        catalog[key].sort()
    flips = []
    for (u, w), paths in catalog.items():
        for a, b in itertools.combinations(paths, 2):
            if a[3] != b[3]:
                flips.append((u, w, a, b))
    return catalog, flips


def first_local_flip(ops, trace, catalog, edge_lookup):
    for pos in range(len(ops) - 1):
        u, w = trace[pos], trace[pos + 2]
        original = (ops[pos], ops[pos + 1])
        original_sign = edge_lookup[(trace[pos], ops[pos])][1] * edge_lookup[(trace[pos + 1], ops[pos + 1])][1]
        for a, b, _, sign in catalog[(u, w)]:
            if (a, b) != original and sign == -original_sign:
                changed = list(ops)
                changed[pos], changed[pos + 1] = a, b
                return pos, tuple(changed)
    return None


def feature_category(mask, order, family):
    if family == "mask":
        return str(mask)
    return f"{mask}|{conflict_order_string(order)}"


def search_clean_category_rules(category_counts, sector_signed, family):
    totals = defaultdict(lambda: [0, 0])
    for (l, x0, q, fam, cat), pn in category_counts.items():
        if fam == family:
            totals[(l, x0, q, cat)][0] += pn[0]
            totals[(l, x0, q, cat)][1] += pn[1]
    categories = sorted({key[3] for key in totals})
    globally_clean = []
    for cat in categories:
        if all(v[1] == 0 for (l, x0, q, c), v in totals.items() if c == cat):
            globally_clean.append(cat)
    sectors = sorted(k for k in sector_signed if k[0] in (4, 6))
    target = [sector_signed[s] for s in sectors]
    if len(globally_clean) > 16:
        return {"family": family, "safe_categories": len(globally_clean), "subsets_checked": 0, "matching_subsets": 0, "example_categories": "", "status": "skipped: feature class count too large"}
    vectors = {}
    for cat in globally_clean:
        vectors[cat] = [totals.get((l, x0, q, cat), [0, 0])[0] for l, x0, q in sectors]
    matches = []
    for bits in range(1 << len(globally_clean)):
        total = [0] * len(sectors)
        chosen = []
        for i, cat in enumerate(globally_clean):
            if bits & (1 << i):
                chosen.append(cat)
                vec = vectors[cat]
                total = [a + b for a, b in zip(total, vec)]
        if total == target:
            matches.append(chosen)
    return {
        "family": family,
        "safe_categories": len(globally_clean),
        "subsets_checked": 1 << len(globally_clean),
        "matching_subsets": len(matches),
        "example_categories": json.dumps(matches[0]) if matches else "",
        "status": "candidate exists in tested class family" if matches else "no common positive-only category filter preserves all sectors",
    }


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def analyze_model(length, particles, model_file, out_dir, qs):
    states, ids, edges, adjacency = build_graph(length, particles)
    max_pauli_error, original_diagonal = verify_pauli_hopping(model_file, states, length, adjacency)
    axes = reflection_axes(length)
    group_d6 = permutations(length)
    group_d3 = subgroup_d3(length)
    state_index = {s: i for i, s in enumerate(states)}

    d6_orbit = {}
    d3_orbit = {}
    for state in states:
        d6_orbit[state] = min(transform_mask(state, perm) for _, perm in group_d6)
        d3_orbit[state] = min(transform_mask(state, perm) for _, perm in group_d3) if group_d3 else "n/a"

    vertex_rows = []
    for i, state in enumerate(states):
        stabilizer = [name for name, perm in group_d6 if transform_mask(state, perm) == state]
        char = [f"{name}:{'+' if fock_phase(state, perm) > 0 else '-'}" for name, perm in group_d6 if transform_mask(state, perm) == state]
        d3_stab = [name for name, perm in group_d3 if transform_mask(state, perm) == state]
        degree = len(edges[i])
        odd_axis_names = [axes[k][0] for k in range(len(axes)) if state_reflection_mask(state, length, axes) & (1 << k)]
        vertex_rows.append({
            "L": length, "Nf": particles, "state": state_bits(state, length), "degree": degree,
            "is_max_degree": int(degree == max(map(len, edges))), "D6_orbit_rep": state_bits(d6_orbit[state], length),
            "D3_orbit_rep": state_bits(d3_orbit[state], length) if group_d3 else "n/a",
            "D6_stabilizer": ";".join(stabilizer), "fixed_state_fermion_characters": ";".join(char),
            "D3_stabilizer": ";".join(d3_stab), "odd_site_reflection_axes": ";".join(odd_axis_names),
        })

    forbidden_rows = []
    for name, perm in group_d6:
        fixed = [(i, state, fock_phase(state, perm)) for i, state in enumerate(states) if transform_mask(state, perm) == state]
        for (i, x, cx), (j, y, cy) in itertools.combinations(fixed, 2):
            if cx * cy == -1:
                forbidden_rows.append({"L": length, "group_element": name, "state_a": state_bits(x, length), "char_a": cx,
                                       "state_b": state_bits(y, length), "char_b": cy, "adjacency_amplitude": adjacency[i][j]})

    equivariance_errors = 0
    for _, perm in group_d6:
        for i, x in enumerate(states):
            tx = state_index[transform_mask(x, perm)]
            cx = fock_phase(x, perm)
            for j, y in enumerate(states):
                ty = state_index[transform_mask(y, perm)]
                cy = fock_phase(y, perm)
                if adjacency[tx][ty] != cx * cy * adjacency[i][j]:
                    equivariance_errors += 1
    if equivariance_errors:
        raise AssertionError(f"D6 signed-graph covariance failed {equivariance_errors} times")

    matrix_diag = matrix_power_diagonals(adjacency, qs)
    for q in qs:
        if q == 0:
            continue

    filter_defs = filter_definitions(len(axes))
    agg = defaultdict(lambda: {"total": 0, "pos": 0, "neg": 0, "signed": 0, "local_flip_neg": 0,
                              "first_flip_involution_neg": 0})
    filter_agg = defaultdict(lambda: {"total": 0, "pos": 0, "neg": 0, "signed": 0,
                                      "kept_pos": 0, "kept_neg": 0, "kept_signed": 0,
                                      "excluded_pos": 0, "excluded_neg": 0, "excluded_signed": 0})
    feature_agg = defaultdict(lambda: [0, 0])
    sector_signed = defaultdict(int)
    structure_agg = defaultdict(lambda: [0, 0, 0])
    edge_lookup = {}
    for si, e_list in enumerate(edges):
        for e in e_list:
            edge_lookup[(si, e["op"])] = (e["dst"], e["sign"])
    two_catalog, local_flips = local_two_step_catalog(edges, len(states))
    path_file = out_dir / f"exact_closed_paths_L{length}_Nf{particles}_q_le_{max(qs)}.csv.gz"
    with gzip.open(path_file, "wt", newline="", encoding="utf-8") as handle:
        fields = ["L", "Nf", "x0", "q", "operator_word", "state_trace", "fermion_sign", "signed_path_count",
                  "winding", "odd_reflection_mask", "first_conflict_order", "relative_axis_orientation",
                  "reflection_conflict_events", "visited_symmetry_states", "has_local_sign_flip", "first_local_flip_partner",
                  "first_flip_is_involution"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()

        max_q = max(qs)
        for x0i, start in enumerate(states):
            trace = [x0i]
            ops = []
            signs = []
            dirs = []
            masks = [state_reflection_mask(start, length, axes)]

            def dfs(current, depth, path_sign, net_disp, conflict_mask, order, events):
                if depth in qs and current == x0i:
                    total_winding, rem = divmod(net_disp, length)
                    if rem:
                        raise AssertionError(f"closed walk has non-integral total winding: {net_disp}/{length}")
                    state_names = [state_bits(states[t], length) for t in trace]
                    mask_order = tuple(order)
                    orientation = orientation_string(mask_order, len(axes))
                    local_neighbor = first_local_flip(tuple(ops), tuple(trace), two_catalog, edge_lookup) if depth >= 2 else None
                    involution = False
                    partner_word = ""
                    if local_neighbor is not None and path_sign < 0:
                        pos, partner = local_neighbor
                        partner_word = " ".join(partner)
                        partner_trace = [x0i]
                        partner_sign = 1
                        for op in partner:
                            dst, esign = edge_lookup[(partner_trace[-1], op)]
                            partner_trace.append(dst)
                            partner_sign *= esign
                        back = first_local_flip(partner, tuple(partner_trace), two_catalog, edge_lookup)
                        involution = bool(back and back[1] == tuple(ops))

                    stats = agg[(x0i, depth)]
                    stats["total"] += 1
                    stats["pos"] += path_sign > 0
                    stats["neg"] += path_sign < 0
                    stats["signed"] += path_sign
                    stats["local_flip_neg"] += int(path_sign < 0 and local_neighbor is not None)
                    stats["first_flip_involution_neg"] += int(path_sign < 0 and involution)
                    sector_signed[(length, x0i, depth)] += path_sign
                    for family, category in (("mask", str(conflict_mask)), ("mask_order", feature_category(conflict_mask, mask_order, "mask_order"))):
                        fc = feature_agg[(length, x0i, depth, family, category)]
                        fc[0 if path_sign > 0 else 1] += 1
                    structure_agg[(depth, conflict_mask, conflict_order_string(mask_order), orientation)][0] += int(path_sign > 0)
                    structure_agg[(depth, conflict_mask, conflict_order_string(mask_order), orientation)][1] += int(path_sign < 0)
                    structure_agg[(depth, conflict_mask, conflict_order_string(mask_order), orientation)][2] += path_sign
                    for name, condition in filter_defs:
                        fstat = filter_agg[(x0i, depth, name)]
                        fstat["total"] += 1
                        fstat["pos"] += int(path_sign > 0)
                        fstat["neg"] += int(path_sign < 0)
                        fstat["signed"] += path_sign
                        if condition(conflict_mask):
                            fstat["excluded_pos"] += int(path_sign > 0)
                            fstat["excluded_neg"] += int(path_sign < 0)
                            fstat["excluded_signed"] += path_sign
                        else:
                            fstat["kept_pos"] += int(path_sign > 0)
                            fstat["kept_neg"] += int(path_sign < 0)
                            fstat["kept_signed"] += path_sign

                    visits = symmetry_visits(trace, states, length, group_d6)
                    conflict_events = []
                    seen = 0
                    for t, state_i in enumerate(trace):
                        new = masks[t] & ~seen
                        while new:
                            bit = (new & -new).bit_length() - 1
                            conflict_events.append(f"R{bit}@{t}:{state_bits(states[state_i], length)}")
                            seen |= 1 << bit
                            new &= new - 1
                    writer.writerow({
                        "L": length, "Nf": particles, "x0": state_names[0], "q": depth,
                        "operator_word": " ".join(ops), "state_trace": ">".join(state_names),
                        "fermion_sign": path_sign, "signed_path_count": path_sign, "winding": total_winding,
                        "odd_reflection_mask": conflict_mask, "first_conflict_order": conflict_order_string(mask_order),
                        "relative_axis_orientation": orientation, "reflection_conflict_events": ";".join(conflict_events),
                        "visited_symmetry_states": ";".join(visits), "has_local_sign_flip": int(local_neighbor is not None),
                        "first_local_flip_partner": partner_word, "first_flip_is_involution": int(involution),
                    })

                if depth == max_q:
                    return
                for edge in edges[current]:
                    nxt = edge["dst"]
                    bitmask = state_reflection_mask(states[nxt], length, axes)
                    newmask = bitmask & ~conflict_mask
                    new_order = order + tuple(k for k in range(len(axes)) if newmask & (1 << k))
                    new_events = events
                    ops.append(edge["op"])
                    signs.append(edge["sign"])
                    dirs.append(edge["direction"])
                    trace.append(nxt)
                    masks.append(bitmask)
                    dfs(nxt, depth + 1, path_sign * edge["sign"], net_disp + edge["direction"],
                        conflict_mask | bitmask, new_order, new_events)
                    masks.pop()
                    trace.pop()
                    dirs.pop()
                    signs.pop()
                    ops.pop()

            dfs(x0i, 0, 1, 0, masks[0], tuple(k for k in range(len(axes)) if masks[0] & (1 << k)), ())

    matrix_rows = []
    sector_rows = []
    for q in qs:
        matrix_signed, matrix_total = matrix_diag[q]
        for x0i, state in enumerate(states):
            st = agg.get((x0i, q), {"total": 0, "pos": 0, "neg": 0, "signed": 0, "local_flip_neg": 0, "first_flip_involution_neg": 0})
            if (st["total"], st["signed"]) != (matrix_total[x0i], matrix_signed[x0i]):
                raise AssertionError(f"enumeration/matrix power mismatch L={length} x0={state_bits(state,length)} q={q}")
            matrix_rows.append({"L": length, "Nf": particles, "x0": state_bits(state, length), "q": q,
                                "enumerated_closed_paths": st["total"], "matrix_abs_power": matrix_total[x0i],
                                "positive_paths": st["pos"], "negative_paths": st["neg"],
                                "enumerated_signed_sum": st["signed"], "signed_matrix_power": matrix_signed[x0i],
                                "negative_with_local_sign_flip": st["local_flip_neg"],
                                "negative_with_first_flip_involution": st["first_flip_involution_neg"]})
            sector_rows.append({"L": length, "Nf": particles, "x0": state_bits(state, length), "q": q,
                                "closed_paths": st["total"], "positive_paths": st["pos"], "negative_paths": st["neg"],
                                "signed_path_count": st["signed"], "A_power_diagonal": matrix_signed[x0i],
                                "surplus_positive_needed_for_signfree": matrix_signed[x0i]})

    filter_rows = []
    filter_counterexamples = []
    for (x0i, q, name), st in sorted(filter_agg.items()):
        delta = st["kept_signed"] - st["signed"]
        filter_rows.append({"L": length, "Nf": particles, "x0": state_bits(states[x0i], length), "q": q,
                            "filter": name, **st, "signed_sum_delta": delta,
                            "preserves_signed_sum": int(delta == 0), "sign_free_kept_set": int(st["kept_neg"] == 0),
                            "kept_equals_original_signed_sum": int(st["kept_signed"] == st["signed"])})
        if delta != 0:
            filter_counterexamples.append({"L": length, "Nf": particles, "x0": state_bits(states[x0i], length), "q": q,
                                           "filter": name, "failure": "signed_sum_not_preserved", "delta": delta,
                                           "positive_kept": st["kept_pos"], "negative_kept": st["kept_neg"],
                                           "signed_sum_original": st["signed"], "signed_sum_kept": st["kept_signed"]})
        if st["kept_neg"]:
            filter_counterexamples.append({"L": length, "Nf": particles, "x0": state_bits(states[x0i], length), "q": q,
                                           "filter": name, "failure": "negative_path_survives", "delta": delta,
                                           "positive_kept": st["kept_pos"], "negative_kept": st["kept_neg"],
                                           "signed_sum_original": st["signed"], "signed_sum_kept": st["kept_signed"]})

    structure_rows = []
    for (q, mask, order, orient), counts in sorted(structure_agg.items()):
        structure_rows.append({"L": length, "q": q, "mask": mask, "first_axis_order": order,
                               "relative_axis_orientation": orient, "positive_paths": counts[0],
                               "negative_paths": counts[1], "signed_path_count": counts[2]})

    rule_rows = []
    for family in ("mask", "mask_order"):
        rule_rows.append({"L": length, **search_clean_category_rules(feature_agg, sector_signed, family)})

    local_flip_rows = []
    for u, w, a, b in local_flips:
        local_flip_rows.append({"L": length, "start_state": state_bits(states[u], length), "end_state": state_bits(states[w], length),
                                "route_a": f"{a[0]} {a[1]}", "mid_a": state_bits(states[a[2]], length), "sign_a": a[3],
                                "route_b": f"{b[0]} {b[1]}", "mid_b": state_bits(states[b[2]], length), "sign_b": b[3],
                                "sign_flips": int(a[3] == -b[3])})

    write_csv(out_dir / f"vertex_symmetry_L{length}_Nf{particles}.csv", vertex_rows, list(vertex_rows[0]))
    write_csv(out_dir / f"reflection_forbidden_transitions_L{length}_Nf{particles}.csv", forbidden_rows,
              ["L", "group_element", "state_a", "char_a", "state_b", "char_b", "adjacency_amplitude"])
    write_csv(out_dir / f"matrix_power_check_L{length}_Nf{particles}.csv", matrix_rows, list(matrix_rows[0]))
    write_csv(out_dir / f"sector_sums_L{length}_Nf{particles}.csv", sector_rows, list(sector_rows[0]))
    write_csv(out_dir / f"reflection_filter_results_L{length}_Nf{particles}.csv", filter_rows, list(filter_rows[0]))
    write_csv(out_dir / f"filter_counterexamples_L{length}_Nf{particles}.csv", filter_counterexamples,
              ["L", "Nf", "x0", "q", "filter", "failure", "delta", "positive_kept", "negative_kept", "signed_sum_original", "signed_sum_kept"])
    write_csv(out_dir / f"negative_structure_L{length}_Nf{particles}.csv", structure_rows, list(structure_rows[0]))
    write_csv(out_dir / f"positive_category_rule_search_L{length}_Nf{particles}.csv", rule_rows, list(rule_rows[0]))
    write_csv(out_dir / f"local_two_step_sign_flips_L{length}_Nf{particles}.csv", local_flip_rows,
              ["L", "start_state", "end_state", "route_a", "mid_a", "sign_a", "route_b", "mid_b", "sign_b", "sign_flips"])

    orbit_sizes_d6 = defaultdict(int)
    orbit_sizes_d3 = defaultdict(int)
    for state in states:
        orbit_sizes_d6[d6_orbit[state]] += 1
        if group_d3:
            orbit_sizes_d3[d3_orbit[state]] += 1
    summary = {
        "L": length, "Nf": particles, "state_count": len(states), "directed_edge_count": sum(len(x) for x in edges),
        "max_degree": max(map(len, edges)), "max_degree_states": [state_bits(states[i], length) for i, e in enumerate(edges) if len(e) == max(map(len, edges))],
        "degree_histogram": {str(d): sum(len(e) == d for e in edges) for d in sorted({len(e) for e in edges})},
        "D6_orbit_sizes": [len([s for s in states if d6_orbit[s] == rep]) for rep in sorted(set(d6_orbit.values()))],
        "D3_orbit_sizes": [len([s for s in states if d3_orbit[s] == rep]) for rep in sorted(set(d3_orbit.values()))] if group_d3 else [],
        "site_centered_reflection_axes": [name for name, _ in axes], "max_Pauli_offdiag_error": max_pauli_error,
        "source_Hamiltonian_diagonal_min": min(original_diagonal), "source_Hamiltonian_diagonal_max": max(original_diagonal),
        "diagonal_used_for_combinatorial_analysis": 0, "D6_covariance_errors": equivariance_errors,
        "forbidden_transition_pair_count": len(forbidden_rows), "local_two_step_sign_flip_alternatives": len(local_flip_rows),
        "reflection_filter_sector_results": {
            name: {
                "sectors": sum(row["filter"] == name for row in filter_rows),
                "signed_sum_preserved_sectors": sum(row["filter"] == name and row["preserves_signed_sum"] for row in filter_rows),
                "sign_free_sectors": sum(row["filter"] == name and row["sign_free_kept_set"] for row in filter_rows),
                "both_conditions_sectors": sum(row["filter"] == name and row["preserves_signed_sum"] and row["sign_free_kept_set"] for row in filter_rows),
                "remaining_negative_paths": sum(row["kept_neg"] for row in filter_rows if row["filter"] == name),
                "signed_sum_delta_total": sum(row["signed_sum_delta"] for row in filter_rows if row["filter"] == name),
            }
            for name in sorted({row["filter"] for row in filter_rows})
        },
        "category_rule_search": rule_rows,
        "path_order_totals": [
            {
                "q": q,
                "closed_paths": sum(int(row["enumerated_closed_paths"]) for row in matrix_rows if int(row["q"]) == q),
                "positive_paths": sum(int(row["positive_paths"]) for row in matrix_rows if int(row["q"]) == q),
                "negative_paths": sum(int(row["negative_paths"]) for row in matrix_rows if int(row["q"]) == q),
                "signed_path_sum": sum(int(row["enumerated_signed_sum"]) for row in matrix_rows if int(row["q"]) == q),
            }
            for q in qs
        ],
        "path_data_file": path_file.name,
    }
    return summary


def write_report(out_dir, summaries):
    lines = [
        "# Exact Signed-Path Audit: Periodic Spinless Fermions",
        "",
        "## Result",
        "",
        "This report tests finite-order reflection-conflict filters on the exact fermionic hopping graph. It does not modify or run the production Monte Carlo sampler. A candidate is not called sign-free unless every retained path is positive and the signed path sum is unchanged separately for every initial state and order.",
        "",
        "## Model And Sign Convention",
        "",
        "The basis is the occupation basis with sites numbered `0..L-1`, fixed `Nf=2`, and hopping coefficient `-t` with `t=1`. The matrix element for a hop `i -> j` is `-(-1)^m`, where `m` is the number of occupied sites strictly between `i` and `j` in the canonical fermionic site ordering. Thus internal nearest-neighbor hops have sign `-1`; the periodic seam has the fermionic parity sign. A directed operator `R_i` means `i -> (i+1) mod L`; `L_i` means the reverse hop across bond `i`.",
        "",
        "The supplied Pauli/Jordan-Wigner Hamiltonian files were independently expanded in the occupation basis. Their off-diagonal matrix elements match the graph. Their `ZZ` diagonal values vary by state, but this combinatorial study sets every diagonal energy to zero as requested; the reported path sum at order q is `(A^q)[x0,x0]` for the signed hopping adjacency A.",
        "",
        "## Exact Enumeration And Matrix-Power Check",
        "",
        "All allowed directed hop paths are enumerated for `q=0,2,4,6,8,10`. The detailed compressed path table includes the ordered operator word, full trace, sign, signed path count, integer total winding, odd-reflection mask, first-conflict order, reflection-state visits, and local two-step sign-flip availability. `matrix_power_check_*.csv` independently compares enumerated positive/negative/total closed paths against diagonals of `A^q` and `|A|^q`.",
        "",
        "| L | states | directed edges | max degree | max-degree states | degree histogram | D6 orbit sizes | D3 orbit sizes | Pauli offdiag max error |",
        "|---:|---:|---:|---:|---|---|---|---|---:|",
    ]
    for s in summaries:
        lines.append(f"| {s['L']} | {s['state_count']} | {s['directed_edge_count']} | {s['max_degree']} | {', '.join(s['max_degree_states'])} | {s['degree_histogram']} | {s['D6_orbit_sizes']} | {s['D3_orbit_sizes'] or 'n/a'} | {s['max_Pauli_offdiag_error']:.1e} |")
    lines.extend(["", "## Filter Outcome By Sector", "", "A sector is one `(x0,q)` pair. Passing means the filter leaves zero negative paths and preserves that sector's original signed sum exactly.", "", "| L | filter | sectors | signed sum preserved | sign-free kept set | both | remaining negative paths | sum of signed deltas |", "|---:|---|---:|---:|---:|---:|---:|---:|"])
    for s in summaries:
        for name, result in s["reflection_filter_sector_results"].items():
            lines.append(f"| {s['L']} | {name} | {result['sectors']} | {result['signed_sum_preserved_sectors']} | {result['sign_free_sectors']} | {result['both_conditions_sectors']} | {result['remaining_negative_paths']} | {result['signed_sum_delta_total']} |")
    lines.extend(["", "## Positive-Only Feature Rule Search", "", "| L | feature family | globally positive-only categories | subsets checked | exact matching rules | result |", "|---:|---|---:|---:|---:|---|"])
    for s in summaries:
        for result in s["category_rule_search"]:
            lines.append(f"| {s['L']} | {result['family']} | {result['safe_categories']} | {result['subsets_checked']} | {result['matching_subsets']} | {result['status']} |")
    lines.extend(["", "## Exact Path Counts By Order", "", "Totals sum over all 6 or 15 possible initial states; sector-resolved values are in `sector_sums_*.csv`.", "", "| L | q | closed paths | positive | negative | signed sum |", "|---:|---:|---:|---:|---:|---:|"])
    for s in summaries:
        for row in s["path_order_totals"]:
            lines.append(f"| {s['L']} | {row['q']} | {row['closed_paths']} | {row['positive_paths']} | {row['negative_paths']} | {row['signed_path_sum']} |")
    lines.extend([
        "",
        "`R_k` is the site-centered reflection `i -> 2k-i (mod L)`. For L=6, the D3 subgroup is generated by rotation by two sites and R0. Fermionic fixed-state characters are the permutation signs induced on the occupied orbitals; see `vertex_symmetry_*.csv`. A symmetry selection rule forbids a matrix element between two states fixed by the same group element when their fermionic characters differ; every such pair is listed in `reflection_forbidden_transitions_*.csv` and has zero graph amplitude.",
        "",
        "## Reflection-Conflict Filters",
        "",
        "For each state, a conflict bit k is set when it is fixed by R_k and has fermionic character -1. This is updated by one table lookup and bitwise OR per hop, hence O(1) for fixed L. Pair filter `(Ri,Rj)` excludes a path if both bits occur anywhere in its closed trace. The union excludes paths with at least two conflict bits. Single-axis and any-conflict filters are included as additional controls.",
        "",
        "`reflection_filter_results_*.csv` gives, per `(x0,q)`, original and retained signed sums, retained positive/negative counts, and whether both exact requirements hold. `filter_counterexamples_*.csv` lists failures. The L=4 pair filter is the central-state exclusion reference: for L=4 it corresponds to the two alternating opposite-particle configurations.",
        "",
        "Conclusion from this exact range: the L=4 `pair_R0_R1` reference passes all 36 `(x0,q)` sectors, keeps no negative path, and preserves every signed sum. For L=6, the union of all three pair-conflict filters keeps no negative path but satisfies both requirements in only 30 of 90 sectors; a single pair succeeds in 38 of 90. The positive-only category search finds no common exact rule using only the three-bit conflict mask, or that mask plus first-conflict axis order. Thus none of these tested reflection summaries is a complete L=6 invariant.",
        "",
        "Minimal concrete failure: for L=6, `x0=000101`, `q=4`, filter `pair_R0_R1` starts from signed sum 30 and keeps 25, excluding five positive paths and zero negative paths. One excluded path is `L2 L1 R1 R2` with trace `000101>001001>010001>001001>000101`, sign `+1`, conflict mask 3, and first conflict order `R1>R0`. A single-axis filter already fails at q=0 for a conflict-bearing initial state: it drops the sole identity path of weight +1. These failures are loss of required positive mass, not surviving negative paths.",
        "",
        "## Negative-Path Structure And Candidate Rules",
        "",
        "`negative_structure_*.csv` groups signs by conflict mask, order of first-axis visits, and relative cyclic orientation. Detailed paths retain the actual time-ordered reflection-fixed state visits, so mask-only and mask-plus-order compression can be checked directly. `local_two_step_sign_flips_*.csv` lists pairs of length-two routes with common endpoints and opposite products of fermionic edge signs; availability alone is not a global involution.",
        "",
        "`positive_category_rule_search_*.csv` exhaustively tests whether any common deterministic rule that keeps whole globally positive-only classes, based only on the final reflection mask or on mask plus first-conflict order, can reproduce every exact signed sum across all tested `(x0,q)` sectors. This is a bounded search over those explicit feature families, not a search over arbitrary path filters.",
        "",
        "## Files",
        "",
        "- `exact_closed_paths_L*_Nf2_q_le_10.csv.gz`: detailed exact paths.",
        "- `sector_sums_*.csv`: exact signed and positive/negative path counts by `(x0,q)`.",
        "- `matrix_power_check_*.csv`: independent adjacency-power validation.",
        "- `vertex_symmetry_*.csv` and `reflection_forbidden_transitions_*.csv`: orbit, stabilizer, character, and selection-rule data.",
        "- `reflection_filter_results_*.csv` and `filter_counterexamples_*.csv`: filter audits.",
        "- `negative_structure_*.csv`, `local_two_step_sign_flips_*.csv`, and `positive_category_rule_search_*.csv`: structural audit.",
        "- `run_summary.json`: model checks and graph geometry.",
        "- `local_reflection_report.md`: local D3 mirror candidates, axis overlaps, canonical-selector failures, and exact bipartite matching results.",
        "- `local_mirror_artin_report.md`: domain test for the local braid relation and overlapping-interval counterexamples.",
        "",
        "## Local Reflection Follow-Up",
        "",
        "Every negative path at q=6,8,10 has a local D3 reflection interval whose endpoints are reflection-fixed states with opposite fermionic characters. The shortest-window canonical rule is collision-free and involutive at q=6, but fails at q=8 and q=10. An offline exact maximum matching nevertheless pairs every negative with a distinct positive in every `(x0,q)` sector through q=10. That matching depends on the full sector inventory, so it is not the requested O(1), path-only invariant. Detailed path witnesses and the q=8 collision counterexample are in `local_reflection_report.md` and its CSV files.",
        "",
        "## Artin Relation",
        "",
        "The ambient D3 reflections obey `R0 R1 R0 = R1 R0 R1`, but the partial local mirrors do not inherit a same-support relation: no N=2 state is fixed by both R0 and R1, so the mixed-axis compositions are undefined on a common interval. With shortest valid intervals chosen independently by axis, both overlapping compositions are defined for 200 q=8 negative paths and all 200 produce different outputs; the first counterexample is in `local_mirror_artin_report.md`.",
        "",
        "## Scope And Limitations",
        "",
        "Exact verification only covers the enumerated orders through q=10. A finite-order rule match would be experimental evidence, not a proof for arbitrary q. A rejection filter must additionally preserve reachability/detailed balance of the original ensemble; exact signed-sum preservation alone does not establish Monte Carlo correctness. No candidate is promoted to the production sampler by this analysis.",
        "",
    ])
    (out_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--q", default=",".join(map(str, QS)), help="even orders, comma-separated")
    args = parser.parse_args()
    qs = tuple(sorted(set(int(x) for x in args.q.split(","))))
    if not qs or qs[0] < 0 or any(q % 2 for q in qs):
        raise SystemExit("q values must be nonnegative and even")
    out_dir = args.output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    exp_dir = Path(__file__).resolve().parents[2]
    model_dir = exp_dir / "src"
    models = [(4, model_dir / "tv_ring_4site.txt"), (6, model_dir / "tv_ring_6site.txt")]
    summaries = []
    for length, model_file in models:
        print(f"[exact] L={length}, Nf=2, q={qs}")
        summary = analyze_model(length, 2, model_file, out_dir, qs)
        summaries.append(summary)
        print(f"[exact] states={summary['state_count']} edges={summary['directed_edge_count']} max_degree={summary['max_degree']} D6_covariance_errors={summary['D6_covariance_errors']}")
    (out_dir / "run_summary.json").write_text(json.dumps({"q": qs, "models": summaries}, indent=2), encoding="utf-8")
    write_report(out_dir, summaries)
    print(f"[exact] wrote report and data to {out_dir}")


if __name__ == "__main__":
    main()
