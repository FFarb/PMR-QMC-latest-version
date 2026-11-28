#!/usr/bin/env python3
"""Dressed prime-loop local meron pairing diagnostic."""

from __future__ import annotations

import argparse
import csv
import itertools
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from html import escape
from pathlib import Path

from midpoint_meron_diagnostic import ROOT, Row, read_path_count_rows, write_csv

sys.path.append(str(ROOT / "exact_enumeration"))
from exact_ring_walks import walk_weight  # noqa: E402


OP_FLIPS = {0: (0, 1), 1: (1, 2), 2: (0, 3), 3: (2, 3)}


@dataclass
class LoopNode:
    id: int
    word: str
    start_index: int
    end_index: int
    states: list[str]
    children: list[int]
    child_slots: dict[int, int]
    parent_id: int | None
    depth: int
    is_simple: bool
    is_bad: bool
    charge: int


@dataclass
class LoopTree:
    trace: list[str]
    nodes: list[LoopNode]
    root_word: str
    root_children: list[int]
    root_child_slots: dict[int, int]


@dataclass(frozen=True)
class Channel:
    A_word: str
    B_word: str
    A_trace: tuple[str, ...]
    B_trace: tuple[str, ...]
    channel_type: str


def apply_op(state: str, op: int) -> str:
    bits = list(state)
    for idx in OP_FLIPS[op]:
        bits[idx] = "0" if bits[idx] == "1" else "1"
    return "".join(bits)


def build_trace(x0: str, sq: str) -> list[str]:
    out = [x0]
    curr = x0
    for ch in sq:
        curr = apply_op(curr, int(ch))
        out.append(curr)
    return out


def trace_text(states: list[str]) -> str:
    return "-".join(f"z{i}={state}" for i, state in enumerate(states))


def is_simple_cycle(states: list[str]) -> bool:
    return len(states) >= 3 and states[0] == states[-1] and len(set(states[:-1])) == len(states) - 1


def local_loop_is_bad(start_state: str, word: str) -> bool:
    if len(word) != 4:
        return False
    weight = walk_weight(start_state, tuple(int(ch) for ch in word), beta=1.0)
    return weight is not None and weight < 0.0


def local_state_trace(start_state: str, word: str) -> list[str]:
    states = [start_state]
    curr = start_state
    for ch in word:
        curr = apply_op(curr, int(ch))
        states.append(curr)
    return states


def factorize_loop_tree(x0: str, sq: str) -> LoopTree:
    trace = build_trace(x0, sq)
    active_states = [trace[0]]
    active_ops: list[str] = []
    active_indices = [0]
    active_attachments: list[list[int]] = [[]]
    pos = {trace[0]: 0}
    nodes: list[LoopNode] = []

    for t, op in enumerate(sq):
        nxt = trace[t + 1]
        active_ops.append(op)
        active_states.append(nxt)
        active_indices.append(t + 1)
        active_attachments.append([])

        if nxt not in pos:
            pos[nxt] = len(active_states) - 1
            continue

        j = pos[nxt]
        loop_ops = active_ops[j:]
        loop_states = active_states[j:]
        loop_start = active_indices[j]
        loop_end = active_indices[-1]
        children: list[int] = []
        child_slots: dict[int, int] = {}
        for absolute_slot in range(j, len(active_attachments)):
            rel_slot = absolute_slot - j
            for child_id in active_attachments[absolute_slot]:
                children.append(child_id)
                child_slots[child_id] = rel_slot

        word = "".join(loop_ops)
        simple = is_simple_cycle(loop_states)
        bad = simple and len(word) == 4 and local_loop_is_bad(loop_states[0], word)
        node_id = len(nodes)
        node = LoopNode(
            id=node_id,
            word=word,
            start_index=loop_start,
            end_index=loop_end,
            states=list(loop_states),
            children=children,
            child_slots=child_slots,
            parent_id=None,
            depth=0,
            is_simple=simple,
            is_bad=bad,
            charge=1 if bad else 0,
        )
        nodes.append(node)
        for child_id in children:
            nodes[child_id].parent_id = node_id

        active_states = active_states[: j + 1]
        active_ops = active_ops[:j]
        active_indices = active_indices[: j + 1]
        active_indices[-1] = loop_end
        active_attachments = active_attachments[: j + 1]
        active_attachments[j] = []
        active_attachments[j].append(node_id)
        pos = {state: index for index, state in enumerate(active_states)}

    root_children: list[int] = []
    root_child_slots: dict[int, int] = {}
    for slot, attached in enumerate(active_attachments):
        for child_id in attached:
            root_children.append(child_id)
            root_child_slots[child_id] = slot

    def set_depth(node_id: int, depth: int) -> None:
        nodes[node_id].depth = depth
        for child_id in nodes[node_id].children:
            set_depth(child_id, depth + 1)

    for child_id in root_children:
        set_depth(child_id, 0)

    return LoopTree(trace, nodes, "".join(active_ops), root_children, root_child_slots)


def children_at(children: list[int], child_slots: dict[int, int], slot: int) -> list[int]:
    return [child_id for child_id in children if child_slots[child_id] == slot]


def render_node(tree: LoopTree, node_id: int, replacement: dict | None = None) -> str:
    if replacement is not None and node_id == replacement["target_id"]:
        word = replacement["word"]
        children = replacement["children"]
        child_slots = replacement["child_slots"]
    else:
        node = tree.nodes[node_id]
        word = node.word
        children = node.children
        child_slots = node.child_slots
    pieces: list[str] = []
    for slot in range(len(word) + 1):
        for child_id in children_at(children, child_slots, slot):
            pieces.append(render_node(tree, child_id, replacement))
        if slot < len(word):
            pieces.append(word[slot])
    return "".join(pieces)


def render_root(tree: LoopTree, replacement: dict | None = None) -> str:
    pieces: list[str] = []
    for slot in range(len(tree.root_word) + 1):
        for child_id in children_at(tree.root_children, tree.root_child_slots, slot):
            pieces.append(render_node(tree, child_id, replacement))
        if slot < len(tree.root_word):
            pieces.append(tree.root_word[slot])
    return "".join(pieces)


def subtree_length(tree: LoopTree, node_id: int) -> int:
    node = tree.nodes[node_id]
    return len(node.word) + sum(subtree_length(tree, child_id) for child_id in node.children)


def local_mirror_skeletons(word: str) -> tuple[str, str]:
    a, b, c, d = word
    return a + b + b + a, d + c + c + d


def word_sign(start_state: str, word: str) -> int:
    weight = walk_weight(start_state, tuple(int(ch) for ch in word), beta=1.0)
    if weight is None or weight == 0.0:
        return 0
    return 1 if weight > 0.0 else -1


def closes_from(start_state: str, word: str) -> bool:
    states = local_state_trace(start_state, word)
    return states[0] == states[-1]


def cyclic_rotations(word: str) -> set[str]:
    return {word[i:] + word[:i] for i in range(len(word))}


def rotate_word(word: str, k: int) -> str:
    if not word:
        return word
    k %= len(word)
    return word[k:] + word[:k]


def cyclic_mirror_pair_orbit(word_a: str, word_b: str, mode: str) -> list[tuple[str, str, str]]:
    if mode == "none":
        return [("0", word_a, word_b)]
    if len(word_a) != len(word_b):
        return []
    q = len(word_a)
    if mode == "locked":
        return [(str(k), rotate_word(word_a, k), rotate_word(word_b, k)) for k in range(q)]
    if mode == "independent":
        return [
            (f"{i}:{j}", rotate_word(word_a, i), rotate_word(word_b, j))
            for i in range(q)
            for j in range(q)
        ]
    raise ValueError(f"unknown cyclic mirror mode: {mode}")


def pair_orbit(a: str, b: str) -> set[str]:
    base = a + b + b + a
    rev = base[::-1]
    return cyclic_rotations(base) | cyclic_rotations(rev)


def build_local_q4_atlas() -> dict[tuple[str, str], list[Channel]]:
    states = ("0011", "0101", "0110", "1001", "1010", "1100")
    atlas: dict[tuple[str, str], list[Channel]] = {}
    for state in states:
        for loop in ("".join(parts) for parts in itertools.product("0123", repeat=4)):
            if not closes_from(state, loop) or word_sign(state, loop) >= 0:
                continue
            a, b, c, d = loop
            candidates: list[tuple[str, str, str]] = []
            direct_a, direct_b = local_mirror_skeletons(loop)
            candidates.append((direct_a, direct_b, "direct"))
            for left in sorted(pair_orbit(a, b)):
                for right in sorted(pair_orbit(c, d)):
                    candidates.append((left, right, "pair_orbit"))
            channels = []
            seen = set()
            for word_a, word_b, channel_type in candidates:
                if (word_a, word_b) in seen:
                    continue
                seen.add((word_a, word_b))
                if not closes_from(state, word_a) or not closes_from(state, word_b):
                    continue
                if word_sign(state, word_a) <= 0 or word_sign(state, word_b) <= 0:
                    continue
                channels.append(
                    Channel(
                        word_a,
                        word_b,
                        tuple(local_state_trace(state, word_a)),
                        tuple(local_state_trace(state, word_b)),
                        channel_type,
                    )
                )
            channels.sort(key=lambda ch: (ch.channel_type != "direct", ch.A_word, ch.B_word))
            atlas[(state, loop)] = channels
    return atlas


LOCAL_Q4_ATLAS = build_local_q4_atlas()


def reattach_children_with_trace(
    node: LoopNode,
    mirror_states: tuple[str, ...],
) -> tuple[bool, dict[int, int], str]:
    new_slots: dict[int, int] = {}
    for child_id in node.children:
        old_slot = node.child_slots[child_id]
        anchor_state = node.states[old_slot]
        compatible = [slot for slot, state in enumerate(mirror_states) if state == anchor_state]
        if not compatible:
            return False, {}, f"child {child_id} anchor {anchor_state} has no compatible mirror slot"
        if old_slot in compatible:
            new_slots[child_id] = old_slot
        else:
            new_slots[child_id] = compatible[0]
    return True, new_slots, ""


def direct_rule_child_reattach_fails(node: LoopNode) -> bool:
    mirror_a, mirror_b = local_mirror_skeletons(node.word)
    entry_state = node.states[0]
    ok_a, _slots_a, _reason_a = reattach_children_with_trace(
        node, tuple(local_state_trace(entry_state, mirror_a))
    )
    ok_b, _slots_b, _reason_b = reattach_children_with_trace(
        node, tuple(local_state_trace(entry_state, mirror_b))
    )
    return not ok_a or not ok_b


def generate_dressed_candidates(tree: LoopTree, node_id: int) -> list[dict]:
    node = tree.nodes[node_id]
    channels = LOCAL_Q4_ATLAS.get((node.states[0], node.word), [])
    if not channels:
        return [
            {
                "valid": False,
                "node_id": node_id,
                "reason": "no local q4 channel",
                "construction_status": "no_local_channel",
                "mirror_A_skeleton": "",
                "mirror_B_skeleton": "",
                "local_channel_count": 0,
            }
        ]
    original_root = render_root(tree)
    original_subtree = render_node(tree, node_id)
    out = []
    for channel_index, channel in enumerate(channels):
        ok_a, slots_a, reason_a = reattach_children_with_trace(node, channel.A_trace)
        ok_b, slots_b, reason_b = reattach_children_with_trace(node, channel.B_trace)
        if not ok_a or not ok_b:
            out.append(
                {
                    "valid": False,
                    "node_id": node_id,
                    "reason": reason_a or reason_b,
                    "construction_status": "child_reattach_failure",
                    "mirror_A_skeleton": channel.A_word,
                    "mirror_B_skeleton": channel.B_word,
                    "channel_type": channel.channel_type,
                    "channel_index": channel_index,
                    "local_channel_count": len(channels),
                    "A_trace": trace_text(list(channel.A_trace)),
                    "B_trace": trace_text(list(channel.B_trace)),
                    "original_rendered_tree": original_root,
                    "original_target_rendered_subtree": original_subtree,
                }
            )
            continue
        repl_a = {"target_id": node_id, "word": channel.A_word, "children": node.children, "child_slots": slots_a}
        repl_b = {"target_id": node_id, "word": channel.B_word, "children": node.children, "child_slots": slots_b}
        dressed_a = render_node(tree, node_id, repl_a)
        dressed_b = render_node(tree, node_id, repl_b)
        if len(dressed_a) != len(original_subtree) or len(dressed_b) != len(original_subtree):
            out.append(
                {
                    "valid": False,
                    "node_id": node_id,
                    "reason": "replacement subtree length mismatch",
                    "construction_status": "construction_subtree_length_mismatch",
                    "mirror_A_skeleton": channel.A_word,
                    "mirror_B_skeleton": channel.B_word,
                    "channel_type": channel.channel_type,
                    "channel_index": channel_index,
                    "local_channel_count": len(channels),
                    "original_target_rendered_subtree": original_subtree,
                    "replacement_A_rendered_subtree": dressed_a,
                    "replacement_B_rendered_subtree": dressed_b,
                }
            )
            continue
        word_a = render_root(tree, repl_a)
        word_b = render_root(tree, repl_b)
        if len(word_a) != len(original_root) or len(word_b) != len(original_root):
            out.append(
                {
                    "valid": False,
                    "node_id": node_id,
                    "reason": "dressed mirror changed q",
                    "construction_status": "construction_length_mismatch",
                    "mirror_A_skeleton": channel.A_word,
                    "mirror_B_skeleton": channel.B_word,
                    "channel_type": channel.channel_type,
                    "channel_index": channel_index,
                    "local_channel_count": len(channels),
                    "mirror_A_word": word_a,
                    "mirror_B_word": word_b,
                    "original_rendered_tree": original_root,
                    "original_target_rendered_subtree": original_subtree,
                    "replacement_A_rendered_subtree": dressed_a,
                    "replacement_B_rendered_subtree": dressed_b,
                    "len_sq_A": len(word_a),
                    "len_sq_B": len(word_b),
                    "original_q": len(original_root),
                }
            )
            continue
        out.append(
            {
                "valid": True,
                "node_id": node_id,
                "construction_status": "ok",
                "mirror_A_skeleton": channel.A_word,
                "mirror_B_skeleton": channel.B_word,
                "channel_type": channel.channel_type,
                "channel_index": channel_index,
                "local_channel_count": len(channels),
                "A_trace": trace_text(list(channel.A_trace)),
                "B_trace": trace_text(list(channel.B_trace)),
                "mirror_A_word": word_a,
                "mirror_B_word": word_b,
                "child_slots_A": slots_a,
                "child_slots_B": slots_b,
                "original_rendered_tree": original_root,
                "dressed_subtree": original_subtree,
                "dressed_A": dressed_a,
                "dressed_B": dressed_b,
                "len_sq_A": len(word_a),
                "len_sq_B": len(word_b),
                "original_q": len(original_root),
            }
        )
    return out


def count_signature(word: str) -> tuple[tuple[str, int], ...]:
    c: dict[str, int] = {}
    for ch in word:
        c[ch] = c.get(ch, 0) + 1
    return tuple(sorted(c.items()))


def subtree_signature(tree: LoopTree, node_id: int) -> str:
    node = tree.nodes[node_id]
    child_parts = []
    for child_id in node.children:
        child_parts.append(f"{node.child_slots[child_id]}:{subtree_signature(tree, child_id)}")
    return f"{node.word}[{','.join(child_parts)}]"


def build_inventory(rows: list[Row]) -> tuple[dict[tuple[str, int, str], float], dict[tuple[str, int, tuple, str, str], float]]:
    exact: dict[tuple[str, int, str], float] = defaultdict(float)
    family: dict[tuple[str, int, tuple, str, str], float] = defaultdict(float)
    # The family key is intentionally conservative.  It can only be used by
    # candidates that provide the same loop/dressing descriptors.
    for row in rows:
        if row.signed_weight <= 0.0:
            continue
        exact[(row.x0, row.q, row.sq)] += row.signed_weight
    return exact, family


def capacity(source_mass: float, avail_a: float, avail_b: float, same_target: bool) -> float:
    if same_target:
        return min(source_mass, avail_a)
    return min(source_mass, 2.0 * avail_a, 2.0 * avail_b)


def trace_closes(x0: str, word: str) -> bool:
    trace = build_trace(x0, word)
    return trace[0] == trace[-1]


def constructed_positive(x0: str, word: str) -> bool:
    weight = walk_weight(x0, tuple(int(ch) for ch in word), beta=1.0)
    return weight is not None and weight > 0.0


def read_metric(case_dir: Path, filename: str, field: str) -> float:
    path = case_dir / filename
    if not path.exists():
        return 0.0
    with path.open("r", encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle), None)
    return float(row[field]) if row and field in row else 0.0


def fixed_midpoint_sign(case_dir: Path) -> float:
    path = case_dir / "midpoint_meron_summary.txt"
    if not path.exists():
        return 0.0
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("PAIRED SIGN:"):
            return float(line.split(":", 1)[1].strip())
    return 0.0


def analyze_dressed(rows: list[Row], case_dir: Path, family_mode: bool, cyclic_mirror_mode: str) -> dict:
    total_abs = sum(row.abs_weight for row in rows)
    total_signed = sum(row.signed_weight for row in rows)
    raw_sign = total_signed / total_abs if total_abs else 0.0
    negative_mass = sum(-row.signed_weight for row in rows if row.signed_weight < 0.0)
    exact_inventory, _family_inventory = build_inventory(rows)

    prepared = []
    factor_rows = []
    mismatch_rows = []
    reattach_failures = []
    candidate_rows = []
    inventory_hits = []
    generated_rows = []
    failure_counts: dict[str, int] = defaultdict(int)
    channel_count_total = 0
    channel_count_seen = 0
    channel_count_max = 0
    q4_missing_before = 0
    q4_resolved_after = 0
    direct_child_reattach_failures = 0
    shifted_pair_attempts = 0
    shifted_pair_valid = 0
    base_valid_candidate_count = 0
    available_shift_capacity_total = 0.0
    chosen_shift_counts: Counter[str] = Counter()
    old_best_by_row: dict[tuple[str, int, str], float] = {}
    new_best_by_row: dict[tuple[str, int, str], float] = {}
    source_mass_by_row: dict[tuple[str, int, str], float] = {}

    for row in (item for item in rows if item.signed_weight < 0.0):
        source_mass = -row.signed_weight
        row_key = (row.x0, row.q, row.sq)
        source_mass_by_row[row_key] = source_mass
        tree = factorize_loop_tree(row.x0, row.sq)
        rendered = render_root(tree)
        if rendered != row.sq:
            failure_counts["factorization_render_mismatch"] += 1
        bad_nodes = [node for node in tree.nodes if node.charge]
        predicted_sign = -1 if len(bad_nodes) % 2 else 1
        actual_sign = -1
        if predicted_sign != actual_sign:
            mismatch_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "trace": trace_text(tree.trace),
                    "actual_sign": actual_sign,
                    "predicted_sign": predicted_sign,
                    "bad_count": len(bad_nodes),
                }
            )
        node_desc = []
        for node in tree.nodes:
            node_desc.append(
                f"id={node.id} word={node.word} rendered={render_node(tree,node.id)} start={node.start_index} end={node.end_index} "
                f"depth={node.depth} parent={node.parent_id} children={node.children} slots={node.child_slots} charge={node.charge}"
            )
        factor_rows.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "negative_mass": source_mass,
                "trace": trace_text(tree.trace),
                "rendered_root": rendered,
                "factorization": " || ".join(node_desc),
                "bad_count": len(bad_nodes),
            }
        )

        choices = []
        for node in bad_nodes:
            local_channel_count = len(LOCAL_Q4_ATLAS.get((node.states[0], node.word), []))
            channel_count_total += local_channel_count
            channel_count_seen += 1
            channel_count_max = max(channel_count_max, local_channel_count)
            if direct_rule_child_reattach_fails(node):
                direct_child_reattach_failures += 1
            if row.q == 4:
                q4_missing_before += 1
            candidates = generate_dressed_candidates(tree, node.id)
            node_had_hit = False
            valid_candidate_count = 0
            for candidate in candidates:
                if not candidate["valid"]:
                    status = candidate.get("construction_status", "construction_invalid")
                    if status == "child_reattach_failure":
                        failure_counts["child_reattach_failure_candidates"] += 1
                    else:
                        failure_counts[status] += 1
                    reattach_failures.append(
                        {
                            "x0": row.x0,
                            "q": row.q,
                            "sq": row.sq,
                            "node_id": node.id,
                            "loop_word": node.word,
                            "dressed_subtree": render_node(tree, node.id),
                            "reason": candidate["reason"],
                            "construction_status": candidate.get("construction_status", "construction_invalid"),
                            "mirror_A_skeleton": candidate["mirror_A_skeleton"],
                            "mirror_B_skeleton": candidate["mirror_B_skeleton"],
                            "channel_type": candidate.get("channel_type", ""),
                            "channel_index": candidate.get("channel_index", ""),
                            "local_channel_count": candidate.get("local_channel_count", local_channel_count),
                            "A_trace": candidate.get("A_trace", ""),
                            "B_trace": candidate.get("B_trace", ""),
                            "original_q": candidate.get("original_q", row.q),
                            "len_sq_A": candidate.get("len_sq_A", ""),
                            "len_sq_B": candidate.get("len_sq_B", ""),
                            "original_rendered_tree": candidate.get("original_rendered_tree", rendered),
                            "original_target_rendered_subtree": candidate.get("original_target_rendered_subtree", ""),
                            "replacement_A_rendered_subtree": candidate.get("replacement_A_rendered_subtree", ""),
                            "replacement_B_rendered_subtree": candidate.get("replacement_B_rendered_subtree", ""),
                            "sq_A": candidate.get("mirror_A_word", ""),
                            "sq_B": candidate.get("mirror_B_word", ""),
                        }
                    )
                    continue
                valid_candidate_count += 1
                base_valid_candidate_count += 1
                for cyclic_shift, shifted_a, shifted_b in cyclic_mirror_pair_orbit(
                    candidate["mirror_A_word"],
                    candidate["mirror_B_word"],
                    cyclic_mirror_mode,
                ):
                    shifted_pair_attempts += 1
                    shifted_candidate = dict(candidate)
                    shifted_candidate["base_mirror_A_word"] = candidate["mirror_A_word"]
                    shifted_candidate["base_mirror_B_word"] = candidate["mirror_B_word"]
                    shifted_candidate["cyclic_shift"] = cyclic_shift
                    shifted_candidate["mirror_A_word"] = shifted_a
                    shifted_candidate["mirror_B_word"] = shifted_b
                    shifted_candidate["len_sq_A"] = len(shifted_a)
                    shifted_candidate["len_sq_B"] = len(shifted_b)

                    if len(shifted_a) != row.q or len(shifted_b) != row.q:
                        failure_counts["cyclic_shift_length_mismatch"] += 1
                        reattach_failures.append(
                            {
                                "x0": row.x0,
                                "q": row.q,
                                "sq": row.sq,
                                "node_id": node.id,
                                "loop_word": node.word,
                                "dressed_subtree": candidate["dressed_subtree"],
                                "reason": "cyclic-shifted mirror length does not match q",
                                "construction_status": "cyclic_shift_length_mismatch",
                                "mirror_A_skeleton": candidate["mirror_A_skeleton"],
                                "mirror_B_skeleton": candidate["mirror_B_skeleton"],
                                "channel_type": candidate.get("channel_type", ""),
                                "channel_index": candidate.get("channel_index", ""),
                                "local_channel_count": candidate.get("local_channel_count", local_channel_count),
                                "cyclic_shift": cyclic_shift,
                                "base_A0": candidate["mirror_A_word"],
                                "base_B0": candidate["mirror_B_word"],
                                "sq_A": shifted_a,
                                "sq_B": shifted_b,
                                "len_sq_A": len(shifted_a),
                                "len_sq_B": len(shifted_b),
                                "original_q": row.q,
                            }
                        )
                        continue
                    closes_a = trace_closes(row.x0, shifted_a)
                    closes_b = trace_closes(row.x0, shifted_b)
                    if not closes_a or not closes_b:
                        failure_counts["cyclic_shift_not_closed"] += 1
                        reattach_failures.append(
                            {
                                "x0": row.x0,
                                "q": row.q,
                                "sq": row.sq,
                                "node_id": node.id,
                                "loop_word": node.word,
                                "dressed_subtree": candidate["dressed_subtree"],
                                "reason": "cyclic-shifted mirror does not close from source x0",
                                "construction_status": "cyclic_shift_not_closed",
                                "mirror_A_skeleton": candidate["mirror_A_skeleton"],
                                "mirror_B_skeleton": candidate["mirror_B_skeleton"],
                                "channel_type": candidate.get("channel_type", ""),
                                "channel_index": candidate.get("channel_index", ""),
                                "local_channel_count": candidate.get("local_channel_count", local_channel_count),
                                "cyclic_shift": cyclic_shift,
                                "base_A0": candidate["mirror_A_word"],
                                "base_B0": candidate["mirror_B_word"],
                                "sq_A": shifted_a,
                                "sq_B": shifted_b,
                                "A_valid_closed": int(closes_a),
                                "B_valid_closed": int(closes_b),
                                "original_q": row.q,
                                "len_sq_A": len(shifted_a),
                                "len_sq_B": len(shifted_b),
                            }
                        )
                        continue
                    positive_a = constructed_positive(row.x0, shifted_a)
                    positive_b = constructed_positive(row.x0, shifted_b)
                    if not positive_a or not positive_b:
                        failure_counts["cyclic_shift_not_positive"] += 1
                        reattach_failures.append(
                            {
                                "x0": row.x0,
                                "q": row.q,
                                "sq": row.sq,
                                "node_id": node.id,
                                "loop_word": node.word,
                                "dressed_subtree": candidate["dressed_subtree"],
                                "reason": "cyclic-shifted mirror is not positive",
                                "construction_status": "cyclic_shift_not_positive",
                                "mirror_A_skeleton": candidate["mirror_A_skeleton"],
                                "mirror_B_skeleton": candidate["mirror_B_skeleton"],
                                "channel_type": candidate.get("channel_type", ""),
                                "channel_index": candidate.get("channel_index", ""),
                                "local_channel_count": candidate.get("local_channel_count", local_channel_count),
                                "cyclic_shift": cyclic_shift,
                                "base_A0": candidate["mirror_A_word"],
                                "base_B0": candidate["mirror_B_word"],
                                "sq_A": shifted_a,
                                "sq_B": shifted_b,
                                "A_valid_closed": 1,
                                "B_valid_closed": 1,
                                "A_positive": int(positive_a),
                                "B_positive": int(positive_b),
                                "original_q": row.q,
                                "len_sq_A": len(shifted_a),
                                "len_sq_B": len(shifted_b),
                            }
                        )
                        continue
                    shifted_pair_valid += 1
                    avail_a = exact_inventory.get((row.x0, row.q, shifted_a), 0.0)
                    avail_b = exact_inventory.get((row.x0, row.q, shifted_b), 0.0)
                    if avail_a > 0.0 and avail_b > 0.0:
                        node_had_hit = True
                    # Conservative dressed family fallback: use exact availability only
                    # unless exact is absent; then same full-word count signature is reported
                    # as a diagnostic candidate but not mixed with unrelated dressing.
                    family_a = 0.0
                    family_b = 0.0
                    if family_mode:
                        # There is no precomputed dressing-indexed family inventory yet,
                        # so this mode remains conservative rather than broad.
                        family_a = avail_a
                        family_b = avail_b
                    use_a = avail_a if avail_a > 0.0 or not family_mode else family_a
                    use_b = avail_b if avail_b > 0.0 or not family_mode else family_b
                    same_target = shifted_a == shifted_b
                    cap = capacity(source_mass, use_a, use_b, same_target)
                    available_shift_capacity_total += cap
                    if cyclic_shift == "0":
                        row_key = (row.x0, row.q, row.sq)
                        old_best_by_row[row_key] = max(old_best_by_row.get(row_key, 0.0), cap)
                    choice = {
                        "node": node,
                        "candidate": shifted_candidate,
                        "available_A": use_a,
                        "available_B": use_b,
                        "exact_available_A": avail_a,
                        "exact_available_B": avail_b,
                        "family_available_A": family_a,
                        "family_available_B": family_b,
                        "capacity": cap,
                        "same_target": same_target,
                        "subtree_length": subtree_length(tree, node.id),
                    }
                    choices.append(choice)
            if (
                candidates
                and valid_candidate_count == 0
                and all(candidate.get("construction_status") == "child_reattach_failure" for candidate in candidates)
            ):
                failure_counts["child_reattach_failure"] += 1
            if row.q == 4 and node_had_hit:
                q4_resolved_after += 1
        choices.sort(
            key=lambda item: (
                -item["capacity"],
                -(item["available_A"] + item["available_B"]),
                item["node"].depth,
                item["subtree_length"],
                item["node"].start_index,
                item["candidate"]["mirror_A_word"],
                item["candidate"]["mirror_B_word"],
            )
        )
        best_cap = choices[0]["capacity"] if choices else 0.0
        new_best_by_row[row_key] = best_cap
        prepared.append(
            {
                "row": row,
                "tree": tree,
                "choices": choices,
                "source_mass": source_mass,
                "best_capacity": best_cap,
                "bad_count": len(bad_nodes),
            }
        )

    prepared.sort(key=lambda item: (item["best_capacity"], -item["source_mass"], -item["bad_count"], -item["row"].q))

    paired_mass = 0.0
    unpaired_rows = []
    partial_capacity_mass = 0.0
    hit_rows = 0
    total_choice_rows = 0

    for item in prepared:
        row = item["row"]
        tree = item["tree"]
        source_mass = item["source_mass"]
        # Re-score with current inventory.
        rescored = []
        for choice in item["choices"]:
            cand = choice["candidate"]
            avail_a = exact_inventory.get((row.x0, row.q, cand["mirror_A_word"]), 0.0)
            avail_b = exact_inventory.get((row.x0, row.q, cand["mirror_B_word"]), 0.0)
            cap = capacity(source_mass, avail_a, avail_b, cand["mirror_A_word"] == cand["mirror_B_word"])
            choice = dict(choice)
            choice["available_A"] = avail_a
            choice["available_B"] = avail_b
            choice["capacity"] = cap
            rescored.append(choice)
        rescored.sort(
            key=lambda choice: (
                -choice["capacity"],
                -(choice["available_A"] + choice["available_B"]),
                choice["node"].depth,
                choice["subtree_length"],
                choice["node"].start_index,
                choice["candidate"]["mirror_A_word"],
                choice["candidate"]["mirror_B_word"],
            )
        )
        for rank, choice in enumerate(rescored, start=1):
            total_choice_rows += 1
            node = choice["node"]
            cand = choice["candidate"]
            candidate_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "weight": row.signed_weight,
                    "choice_rank": rank,
                    "node_id": node.id,
                    "loop_word": node.word,
                    "rendered_dressed_subtree": cand["dressed_subtree"],
                    "mirror_A_skeleton": cand["mirror_A_skeleton"],
                    "mirror_B_skeleton": cand["mirror_B_skeleton"],
                    "channel_type": cand.get("channel_type", ""),
                    "channel_index": cand.get("channel_index", ""),
                    "local_channel_count": cand.get("local_channel_count", ""),
                    "cyclic_shift": cand.get("cyclic_shift", "0"),
                    "base_A0": cand.get("base_mirror_A_word", cand["mirror_A_word"]),
                    "base_B0": cand.get("base_mirror_B_word", cand["mirror_B_word"]),
                    "A_trace": cand.get("A_trace", ""),
                    "B_trace": cand.get("B_trace", ""),
                    "dressed_mirror_A": cand["dressed_A"],
                    "dressed_mirror_B": cand["dressed_B"],
                    "sq_A": cand["mirror_A_word"],
                    "sq_B": cand["mirror_B_word"],
                    "exact_available_A": choice["available_A"],
                    "exact_available_B": choice["available_B"],
                    "family_available_A": choice["family_available_A"],
                    "family_available_B": choice["family_available_B"],
                    "capacity": choice["capacity"],
                    "original_q": cand["original_q"],
                    "len_sq_A": cand["len_sq_A"],
                    "len_sq_B": cand["len_sq_B"],
                    "original_rendered_tree": cand["original_rendered_tree"],
                    "original_target_rendered_subtree": cand["dressed_subtree"],
                    "replacement_A_rendered_subtree": cand["dressed_A"],
                    "replacement_B_rendered_subtree": cand["dressed_B"],
                    "construction_status": cand["construction_status"],
                }
            )
        if not rescored:
            failure_counts["no_valid_dressed_candidate"] += 1
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "weight": row.signed_weight,
                    "trace": trace_text(tree.trace),
                    "factorization": "no bad dressed candidates",
                    "bad_loop_count": item["bad_count"],
                    "chosen_candidate": "",
                    "failure_reason": "no valid dressed candidate",
                    "residual_mass": source_mass,
                    "original_q": row.q,
                    "len_sq_A": "",
                    "len_sq_B": "",
                    "original_rendered_tree": render_root(tree),
                    "original_target_rendered_subtree": "",
                    "replacement_A_rendered_subtree": "",
                    "replacement_B_rendered_subtree": "",
                    "sq_A": "",
                    "sq_B": "",
                    "construction_status": "no_valid_dressed_candidate",
                }
            )
            continue
        best = rescored[0]
        cap = best["capacity"]
        cand = best["candidate"]
        chosen_shift_counts[str(cand.get("cyclic_shift", "0"))] += 1
        residual = max(0.0, source_mass - cap)
        if cap > 0.0:
            hit_rows += 1
            paired_mass += cap
            if cand["mirror_A_word"] == cand["mirror_B_word"]:
                key = (row.x0, row.q, cand["mirror_A_word"])
                exact_inventory[key] = max(0.0, exact_inventory.get(key, 0.0) - cap)
            else:
                key_a = (row.x0, row.q, cand["mirror_A_word"])
                key_b = (row.x0, row.q, cand["mirror_B_word"])
                exact_inventory[key_a] = max(0.0, exact_inventory.get(key_a, 0.0) - 0.5 * cap)
                exact_inventory[key_b] = max(0.0, exact_inventory.get(key_b, 0.0) - 0.5 * cap)
        if residual > 1e-12:
            if cap > 0.0:
                partial_capacity_mass += residual
                failure_counts["partial_capacity"] += 1
                reason = "partial capacity"
            else:
                failure_counts["true_inventory_missing"] += 1
                reason = "true_inventory_missing"
            node = best["node"]
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "weight": row.signed_weight,
                    "trace": trace_text(tree.trace),
                    "factorization": " || ".join(
                        f"id={n.id} word={n.word} rendered={render_node(tree,n.id)} start={n.start_index} end={n.end_index} depth={n.depth} parent={n.parent_id} children={n.children} slots={n.child_slots} charge={n.charge}"
                        for n in tree.nodes
                    ),
                    "bad_loop_count": item["bad_count"],
                    "chosen_candidate": f"node={node.id} loop={node.word} shift={cand.get('cyclic_shift','0')} A={cand['mirror_A_word']} B={cand['mirror_B_word']} cap={cap:.12g}",
                    "failure_reason": reason,
                    "residual_mass": residual,
                    "original_q": row.q,
                    "len_sq_A": cand["len_sq_A"],
                    "len_sq_B": cand["len_sq_B"],
                    "original_rendered_tree": cand["original_rendered_tree"],
                    "original_target_rendered_subtree": cand["dressed_subtree"],
                    "replacement_A_rendered_subtree": cand["dressed_A"],
                    "replacement_B_rendered_subtree": cand["dressed_B"],
                    "sq_A": cand["mirror_A_word"],
                    "sq_B": cand["mirror_B_word"],
                    "construction_status": cand["construction_status"],
                }
            )
        inventory_hits.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "hit": int(cap > 0.0),
                "capacity": cap,
                "residual": residual,
            }
        )
        generated_rows.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "chosen_sq_A": cand["mirror_A_word"],
                "chosen_sq_B": cand["mirror_B_word"],
                "base_A0": cand.get("base_mirror_A_word", cand["mirror_A_word"]),
                "base_B0": cand.get("base_mirror_B_word", cand["mirror_B_word"]),
                "cyclic_shift": cand.get("cyclic_shift", "0"),
                "len_sq_A": cand["len_sq_A"],
                "len_sq_B": cand["len_sq_B"],
                "construction_status": cand["construction_status"],
                "capacity": cap,
                "residual": residual,
            }
        )

    residual_negative = max(0.0, negative_mass - paired_mass)
    paired_sign = 1.0 - residual_negative / total_abs if total_abs else 0.0
    sign_accuracy = (len(prepared) - len(mismatch_rows)) / len(prepared) if prepared else 1.0
    hit_rate = hit_rows / len(prepared) if prepared else 1.0
    baseline_channel_sign = (
        paired_sign
        if cyclic_mirror_mode == "none" and not family_mode
        else read_metric(case_dir, "dressed_prime_loop_metrics_exact.csv", "prime_loop_dressed_channel_exact_sign")
    )
    cyclic_midpoint_sign = read_metric(case_dir, "cyclic_midpoint_metrics.csv", "cyclic_midpoint_paired_sign")
    improved_rows = 0
    resolved_true_inventory = 0
    resolved_partial = 0
    for key, new_cap in new_best_by_row.items():
        old_cap = old_best_by_row.get(key, 0.0)
        source_mass = source_mass_by_row.get(key, 0.0)
        if new_cap > old_cap + 1e-12:
            improved_rows += 1
        if old_cap <= 1e-12 and new_cap > 1e-12:
            resolved_true_inventory += 1
        if old_cap > 1e-12 and old_cap < source_mass - 1e-12 and new_cap >= source_mass - 1e-12:
            resolved_partial += 1
    chosen_shift_total = sum(chosen_shift_counts.values())
    selected_cyclic_sign = paired_sign if cyclic_mirror_mode != "none" and not family_mode else 0.0
    zero_shift_key = "0:0" if cyclic_mirror_mode == "independent" else "0"
    metrics = {
        "raw_sign": raw_sign,
        "midpoint_sign": fixed_midpoint_sign(case_dir),
        "cyclic_midpoint_sign": cyclic_midpoint_sign,
        "prime_loop_bare_sign": read_metric(case_dir, "prime_loop_pairing_metrics.csv", "prime_loop_paired_sign"),
        "prime_loop_dressed_exact_sign": (paired_sign if cyclic_mirror_mode == "none" else baseline_channel_sign) if not family_mode else 0.0,
        "prime_loop_dressed_family_sign": paired_sign if family_mode else 0.0,
        "prime_loop_dressed_channel_exact_sign": baseline_channel_sign if not family_mode else 0.0,
        "dressed_channel_exact_sign": baseline_channel_sign if not family_mode else 0.0,
        "prime_loop_dressed_channel_cyclic_exact_sign": selected_cyclic_sign,
        "dressed_channel_cyclic_locked_exact_sign": paired_sign if cyclic_mirror_mode == "locked" and not family_mode else 0.0,
        "dressed_channel_cyclic_independent_exact_sign_optional": paired_sign if cyclic_mirror_mode == "independent" and not family_mode else 0.0,
        "paired_fraction": paired_mass / negative_mass if negative_mass else 1.0,
        "unpaired_fraction": residual_negative / negative_mass if negative_mass else 0.0,
        "residual_negative_mass": residual_negative,
        "sign_prediction_accuracy": sign_accuracy,
        "dressed_exact_hit_rate": hit_rate if not family_mode else 0.0,
        "dressed_family_hit_rate": hit_rate if family_mode else 0.0,
        "local_channel_count_mean": channel_count_total / channel_count_seen if channel_count_seen else 0.0,
        "local_channel_count_max": channel_count_max,
        "local_channel_exact_hit_rate": hit_rate if not family_mode else 0.0,
        "local_channel_q4_bad_loop_count": q4_missing_before,
        "local_channel_resolved_q4_missing": q4_resolved_after,
        "child_reattach_failure_before_channel_atlas": direct_child_reattach_failures if not family_mode else 0,
        "child_reattach_failure_after_channel_atlas": failure_counts["child_reattach_failure"],
        "child_reattach_failure_candidate_count": failure_counts["child_reattach_failure_candidates"],
        "true_inventory_missing_after_channel_atlas": failure_counts["true_inventory_missing"],
        "cyclic_mirror_mode": cyclic_mirror_mode,
        "cyclic_mirror_resolved_true_inventory_missing": resolved_true_inventory,
        "cyclic_mirror_resolved_partial_capacity": resolved_partial,
        "cyclic_mirror_resolved_no_valid_dressed_candidate": 0,
        "cyclic_mirror_improved_rows": improved_rows,
        "cyclic_shift_histogram": "; ".join(f"{shift}:{count}" for shift, count in sorted(chosen_shift_counts.items())),
        "cyclic_shift0_fraction": chosen_shift_counts.get(zero_shift_key, 0) / chosen_shift_total if chosen_shift_total else 0.0,
        "mean_valid_shifts_per_candidate": shifted_pair_valid / base_valid_candidate_count if base_valid_candidate_count else 0.0,
        "mean_available_shift_capacity": available_shift_capacity_total / shifted_pair_valid if shifted_pair_valid else 0.0,
        "cyclic_shift_attempts": shifted_pair_attempts,
        "cyclic_valid_shift_pairs": shifted_pair_valid,
        "cyclic_shift_not_closed": failure_counts["cyclic_shift_not_closed"],
        "cyclic_shift_not_positive": failure_counts["cyclic_shift_not_positive"],
        "gap_to_cyclic_midpoint_before": cyclic_midpoint_sign - baseline_channel_sign,
        "gap_to_cyclic_midpoint_after": cyclic_midpoint_sign - paired_sign,
        "construction_length_mismatch": failure_counts["construction_length_mismatch"],
        "construction_subtree_length_mismatch": failure_counts["construction_subtree_length_mismatch"],
        "construction_not_closed": failure_counts["construction_not_closed"],
        "construction_not_positive": failure_counts["construction_not_positive"],
        "child_reattach_failure": failure_counts["child_reattach_failure"],
        "true_inventory_missing": failure_counts["true_inventory_missing"],
        "partial_capacity": failure_counts["partial_capacity"],
        "factorization_render_mismatch": failure_counts["factorization_render_mismatch"],
        "missing_due_to_child_reattach_failure": failure_counts["child_reattach_failure"],
        "missing_due_to_no_inventory": failure_counts["true_inventory_missing"],
        "partial_capacity_mass": partial_capacity_mass,
        "mode": "dressed_prime_loop_with_family_fallback" if family_mode else "exact_dressed_prime_loop",
        "success_condition": "",
    }
    success_sign = paired_sign if cyclic_mirror_mode != "none" else metrics["prime_loop_dressed_exact_sign"]
    if success_sign >= 0.99:
        metrics["success_condition"] = "dressed prime-loop exact pairing explains most sign cancellations"
    elif metrics["prime_loop_dressed_family_sign"] >= 0.99:
        metrics["success_condition"] = "local dressed prime-loop structure is correct, but sampled inventory requires family representative fallback"
    else:
        metrics["success_condition"] = "remaining sign problem likely requires interacting bad loops, higher-order simple cycles, or nonlocal cancellation sectors"

    unpaired_rows.sort(key=lambda row: (-row["residual_mass"], row["q"], row["x0"], row["sq"]))
    return {
        "metrics": metrics,
        "unpaired_rows": unpaired_rows,
        "factor_rows": factor_rows,
        "candidate_rows": candidate_rows,
        "reattach_failures": reattach_failures,
        "inventory_hits": inventory_hits,
        "generated_rows": generated_rows,
        "mismatch_rows": mismatch_rows,
    }


def output_path(case_dir: Path, stem: str, family_mode: bool, cyclic_mirror_mode: str, suffix: str) -> Path:
    if family_mode:
        mode_suffix = "_family"
    elif cyclic_mirror_mode == "none":
        mode_suffix = "_exact"
    else:
        mode_suffix = f"_cyclic_{cyclic_mirror_mode}_exact"
    return case_dir / f"{stem}{mode_suffix}{suffix}"


def normalize_rows(rows: list[dict]) -> list[dict]:
    if not rows:
        return rows
    fields: list[str] = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                fields.append(key)
                seen.add(key)
    return [{field: row.get(field, "") for field in fields} for row in rows]


def write_html(case_dir: Path, result: dict, family_mode: bool, cyclic_mirror_mode: str) -> None:
    metrics = result["metrics"]
    cards = "".join(f"<div class='card'><div>{escape(k)}</div><b>{escape(str(v))}</b></div>" for k, v in metrics.items())

    def table(rows: list[dict], fields: list[str], limit: int) -> str:
        body = []
        for row in rows[:limit]:
            body.append("<tr>" + "".join(f"<td><code>{escape(str(row.get(field,'')))}</code></td>" for field in fields) + "</tr>")
        return "<table><thead><tr>" + "".join(f"<th>{escape(f)}</th>" for f in fields) + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"

    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Dressed Prime-Loop Diagnostic</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Dressed Prime-Loop Pairing: {escape(case_dir.name)}</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Top Unpaired Rows</h2>{table(result['unpaired_rows'], ['x0','q','sq','residual_mass','failure_reason','chosen_candidate','factorization'], 50)}</div>
<div class="table-wrap"><h2>Candidate Choices</h2>{table(result['candidate_rows'], ['x0','q','sq','choice_rank','node_id','loop_word','local_channel_count','channel_type','channel_index','cyclic_shift','base_A0','base_B0','A_trace','B_trace','rendered_dressed_subtree','dressed_mirror_A','dressed_mirror_B','sq_A','sq_B','exact_available_A','exact_available_B','capacity'], 100)}</div>
<div class="table-wrap"><h2>Construction / Reattach Failures</h2>{table(result['reattach_failures'], ['x0','q','sq','node_id','loop_word','local_channel_count','channel_type','channel_index','cyclic_shift','base_A0','base_B0','A_trace','B_trace','construction_status','reason','original_q','len_sq_A','len_sq_B','original_rendered_tree','original_target_rendered_subtree','replacement_A_rendered_subtree','replacement_B_rendered_subtree','sq_A','sq_B'], 100)}</div>
</body></html>"""
    output_path(case_dir, "dressed_prime_loop_report", family_mode, cyclic_mirror_mode, ".html").write_text(html, encoding="utf-8")


def run_case(case_dir: Path, max_q: int | None, family_mode: bool, cyclic_mirror_mode: str) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    result = analyze_dressed(rows, case_dir, family_mode, cyclic_mirror_mode)
    write_csv([result["metrics"]], output_path(case_dir, "dressed_prime_loop_metrics", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["unpaired_rows"]), output_path(case_dir, "dressed_prime_loop_unpaired_rows", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["factor_rows"]), output_path(case_dir, "dressed_prime_loop_tree_factorizations", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["candidate_rows"]), output_path(case_dir, "dressed_prime_loop_candidate_choices", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["reattach_failures"]), output_path(case_dir, "dressed_prime_loop_reattach_failures", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["inventory_hits"]), output_path(case_dir, "dressed_prime_loop_inventory_hits", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["generated_rows"]), output_path(case_dir, "dressed_prime_loop_generated_mirrors", family_mode, cyclic_mirror_mode, ".csv"))
    write_csv(normalize_rows(result["mismatch_rows"]), output_path(case_dir, "dressed_prime_loop_sign_prediction_mismatches", family_mode, cyclic_mirror_mode, ".csv"))
    write_html(case_dir, result, family_mode, cyclic_mirror_mode)
    return result["metrics"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", action="append", type=Path, default=[])
    parser.add_argument("--max-q", type=int, default=None)
    parser.add_argument("--family-fallback", action="store_true")
    parser.add_argument("--cyclic-mirror-mode", choices=["none", "locked", "independent"], default="locked")
    args = parser.parse_args()
    if not args.case_dir:
        raise SystemExit("provide --case-dir")
    for raw_case in args.case_dir:
        case_dir = raw_case if raw_case.is_absolute() else ROOT / raw_case
        metrics = run_case(case_dir, args.max_q, args.family_fallback, args.cyclic_mirror_mode)
        print(f"CASE: {case_dir.name}")
        for key in [
            "raw_sign",
            "midpoint_sign",
            "cyclic_midpoint_sign",
            "prime_loop_bare_sign",
            "prime_loop_dressed_exact_sign",
            "prime_loop_dressed_family_sign",
            "prime_loop_dressed_channel_cyclic_exact_sign",
            "dressed_channel_cyclic_locked_exact_sign",
            "paired_fraction",
            "unpaired_fraction",
            "sign_prediction_accuracy",
            "success_condition",
        ]:
            print(f"{key}: {metrics[key]}")


if __name__ == "__main__":
    main()
