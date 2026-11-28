#!/usr/bin/env python3
"""Finite-q reachability check using ordinary PMR path updates."""

import csv
import gzip
from collections import defaultdict, deque
from pathlib import Path

from test_central_unwrapped_filter import filter_trace
from analyze_signed_fermion_paths import build_graph, state_bits


def evaluate_word(x0, word, length):
    start = sum(1 << i for i, bit in enumerate(x0) if bit == "1")
    state = start
    trace = [state]
    directions = []
    for bond in word:
        left, right = bond, (bond + 1) % length
        lo, hi = (left, right) if state & (1 << left) else (right, left)
        if bool(state & (1 << left)) == bool(state & (1 << right)):
            return None
        directions.append(1 if lo == left else -1)
        state ^= (1 << left) | (1 << right)
        trace.append(state)
    if state != start:
        return None
    if filter_trace(trace, directions, length, True)[0]:
        return None
    return trace


def load_paths(length, qmax):
    path = Path(__file__).resolve().parent / "results" / f"exact_closed_paths_L{length}_Nf2_q_le_10.csv.gz"
    paths = defaultdict(set)
    traces = {}
    with gzip.open(path, "rt", newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            q = int(row["q"])
            if q > qmax:
                continue
            x0 = row["x0"]
            word = tuple(int(token[1:]) for token in row["operator_word"].split())
            trace = evaluate_word(x0, word, length)
            if trace is not None:
                paths[x0].add(word)
                traces[(x0, word)] = trace
    return paths, traces


def generate_paths(length, qmax):
    states, ids, edges, _ = build_graph(length, 2)
    paths = defaultdict(set)
    traces = {}
    for start_index, start_mask in enumerate(states):
        x0 = state_bits(start_mask, length)
        def visit(current, depth, word):
            if depth % 2 == 0 and current == start_index:
                candidate = tuple(word)
                trace = evaluate_word(x0, candidate, length)
                if trace is not None:
                    paths[x0].add(candidate)
                    traces[(x0, candidate)] = trace
            if depth == qmax:
                return
            for edge in edges[current]:
                visit(edge["dst"], depth + 1, word + [int(edge["op"][1:])])
        visit(start_index, 0, [])
    return paths, traces


def neighbors(x0, word, trace, length, path_set, qmax):
    q = len(word)
    candidates = set()
    for i in range(q - 1):
        swapped = list(word)
        swapped[i], swapped[i + 1] = swapped[i + 1], swapped[i]
        candidates.add(tuple(swapped))
    for a in range(q):
        for b in range(a + 2, q + 1):
            if trace[a] == trace[b]:
                candidates.add(word[:a] + word[a:b][::-1] + word[b:])
    if q + 2 <= qmax:
        for cut in range(q + 1):
            for bond in range(length):
                candidates.add(word[:cut] + (bond, bond) + word[cut:])
    for i in range(q - 1):
        if word[i] == word[i + 1]:
            candidates.add(word[:i] + word[i + 2:])
    return candidates.intersection(path_set)


def analyze_length(length, qmax, generate=False):
    paths, traces = generate_paths(length, qmax) if generate else load_paths(length, qmax)
    rows = []
    for x0, path_set in sorted(paths.items()):
        unseen = set(path_set)
        components = []
        while unseen:
            root = unseen.pop()
            queue = deque([root])
            size = 0
            while queue:
                word = queue.popleft()
                size += 1
                for candidate in neighbors(x0, word, traces[(x0, word)], length, path_set, qmax):
                    if candidate in unseen:
                        unseen.remove(candidate)
                        queue.append(candidate)
            components.append(size)
        rows.append({"L": length, "Nf": 2, "x0": x0, "qmax": qmax,
                     "allowed_paths": len(path_set), "components": len(components),
                     "largest_component": max(components, default=0),
                     "reachable_fraction": max(components, default=0) / max(1, len(path_set))})
    return rows


def main():
    out = Path(__file__).resolve().parent / "results" / "filtered_update_connectivity.csv"
    rows = analyze_length(4, 6) + analyze_length(6, 6) + analyze_length(8, 6, generate=True)
    with out.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for length in (4, 6, 8):
        subset = [row for row in rows if row["L"] == length]
        print(f"L={length}, q<=6: sectors={len(subset)}, connected={sum(r['components']==1 for r in subset)}/{len(subset)}, "
              f"largest-component fraction min={min(r['reachable_fraction'] for r in subset):.6f}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
