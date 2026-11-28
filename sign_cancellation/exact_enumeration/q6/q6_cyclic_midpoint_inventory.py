#!/usr/bin/env python3
"""Apply sampled cyclic-midpoint inventory semantics to exact q=6 rows."""

import csv
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
DETAILS = HERE / "q6_cyclic_midpoint_negative_choices.csv"
POSITIVE = HERE / "q6_cyclic_midpoint_positive_inventory.csv"
UNPAIRED = HERE / "q6_cyclic_midpoint_unpaired_negatives.csv"
REMAINING = HERE / "q6_cyclic_midpoint_remaining_positive.csv"
SUMMARY = HERE / "q6_cyclic_midpoint_summary.txt"


def number(value):
    if isinstance(value, (int, float)):
        return float(value)
    return float(value.strip().replace(" ", "").replace(",", "."))


def counts(word):
    return tuple(sorted((symbol, word.count(symbol)) for symbol in set(word)))


def doubled_counts(word):
    return tuple((symbol, 2 * count) for symbol, count in counts(word))


def signature_text(sig):
    return " ".join(f"{symbol}:{count}" for symbol, count in sig)


def read_rows():
    with SOURCE.open(newline="", encoding="utf-8-sig") as stream:
        rows = [row for row in csv.DictReader(stream) if int(row["q"]) == 6]
    for row in rows:
        row["sq"] = row["sq"].strip("[]")
        row["mass"] = abs(number(row["weight"]))
    return rows


def analyze(rows):
    positives = [row for row in rows if row["sign"] == "positive"]
    negatives = [row for row in rows if row["sign"] == "negative"]

    family_members = defaultdict(list)
    remaining = defaultdict(float)
    for row in positives:
        key = (row["x0"], 6, counts(row["sq"]))
        family_members[key].append(row)
        remaining[key] += row["mass"]
    initial = dict(remaining)
    family_debits = defaultdict(float)

    negatives.sort(key=lambda row: (-row["mass"], row["x0"], row["sq"]))
    choices = []
    total_paired = 0.0
    for row in negatives:
        source_mass = row["mass"]
        word = row["sq"]
        candidates = []
        for k in range(6):
            rotated = word[k:] + word[:k]
            p, q_half = rotated[:3], rotated[3:]
            sig_a, sig_b = doubled_counts(p), doubled_counts(q_half)
            key_a = (row["x0"], 6, sig_a)
            key_b = (row["x0"], 6, sig_b)
            avail_a, avail_b = remaining.get(key_a, 0.0), remaining.get(key_b, 0.0)
            capacity = min(source_mass, avail_a) if key_a == key_b else min(source_mass, 2 * avail_a, 2 * avail_b)
            candidates.append((capacity, avail_a + avail_b, -k, k, rotated, p, q_half, sig_a, sig_b, key_a, key_b, avail_a, avail_b))
        best = max(candidates)
        capacity, _, _, k, rotated, p, q_half, sig_a, sig_b, key_a, key_b, avail_a, avail_b = best
        if capacity > 0:
            if key_a == key_b:
                debit_a = capacity
                debit_b = 0.0
            else:
                debit_a = debit_b = capacity / 2
            remaining[key_a] = max(0.0, remaining.get(key_a, 0.0) - debit_a)
            remaining[key_b] = max(0.0, remaining.get(key_b, 0.0) - debit_b)
            family_debits[key_a] += debit_a
            family_debits[key_b] += debit_b
            total_paired += capacity
        choices.append({
            "x0": row["x0"], "q": 6, "negative_sq": word,
            "negative_mass": source_mass, "chosen_cut": k,
            "rotated_sq": rotated, "P": p, "Q": q_half,
            "A_signature": signature_text(sig_a), "B_signature": signature_text(sig_b),
            "A_available_before": avail_a, "B_available_before": avail_b,
            "paired_mass": capacity, "residual_negative_mass": source_mass - capacity,
            "status": "paired" if capacity >= source_mass - 1e-10 else "partial" if capacity > 0 else "unpaired",
        })

    positive_rows = []
    for key, members in sorted(family_members.items()):
        start_mass = initial[key]
        debit = min(start_mass, family_debits.get(key, 0.0))
        # Family inventory has no intrinsic word-level assignment. Show the
        # family debit prorated over member masses, preserving exact totals.
        ratio = debit / start_mass if start_mass else 0.0
        for row in sorted(members, key=lambda item: item["sq"]):
            canceled = row["mass"] * ratio
            positive_rows.append({
                "x0": row["x0"], "q": 6, "positive_sq": row["sq"],
                "weight": row["weight"], "family_signature": signature_text(counts(row["sq"])),
                "family_initial_mass": start_mass, "family_mass_debited": debit,
                "positive_mass_allocated_to_pairing": canceled,
                "positive_mass_remaining": row["mass"] - canceled,
                "allocation_note": "proportional bookkeeping within pooled signature family; not a unique path-level pairing",
            })

    total_negative = sum(row["mass"] for row in negatives)
    total_positive = sum(row["mass"] for row in positives)
    residual_negative = total_negative - total_paired
    signed = total_positive - total_negative
    abs_total = total_positive + total_negative
    summary = [
        "q=6 exact enumeration; cyclic-midpoint state-specific signature inventory",
        "Algorithm: for each negative (x0,sq), test all 6 cyclic source cuts; split each 3+3; look up positive mass by (x0,q,doubled-count(P/Q)); select max capacity and greedily debit inventory.",
        "Positive words are pooled by signature. Per-word canceled/remaining masses are proportional bookkeeping only, not unique word-to-word pairs.",
        f"negative state configurations: {len(negatives)}",
        f"positive state configurations: {len(positives)}",
        f"positive unique (x0,sq): {len({(r['x0'],r['sq']) for r in positives})}",
        f"negative absolute mass: {total_negative:.12f}",
        f"positive mass: {total_positive:.12f}",
        f"raw average sign: {signed / abs_total:.12f}" if abs_total else "raw average sign: nan",
        f"paired negative mass: {total_paired:.12f}",
        f"residual negative mass: {residual_negative:.12f}",
        f"paired sign diagnostic (1 - residual_negative / total_abs): {1-residual_negative/abs_total:.12f}" if abs_total else "paired sign diagnostic: nan",
        f"negative fully paired rows: {sum(r['status']=='paired' for r in choices)}",
        f"negative partially paired rows: {sum(r['status']=='partial' for r in choices)}",
        f"negative unpaired rows: {sum(r['status']=='unpaired' for r in choices)}",
        f"positive configs with remaining allocated mass: {sum(number(r['positive_mass_remaining']) > 1e-10 for r in positive_rows)}",
    ]
    return choices, positive_rows, summary


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    choices, positive_rows, summary = analyze(read_rows())
    write_csv(DETAILS, choices)
    write_csv(POSITIVE, positive_rows)
    write_csv(UNPAIRED, [row for row in choices if row["status"] != "paired"])
    write_csv(REMAINING, [row for row in positive_rows if row["positive_mass_remaining"] > 1e-10])
    SUMMARY.write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))
    print(f"\nWrote {DETAILS.name}, {UNPAIRED.name}, {POSITIVE.name}, {REMAINING.name}, and {SUMMARY.name}")


if __name__ == "__main__":
    main()
