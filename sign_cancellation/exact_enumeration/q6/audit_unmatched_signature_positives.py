#!/usr/bin/env python3
"""Find unused positive q=6 paths with operator counts matching unmatched negatives' mirror candidates."""

import csv
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXACT = HERE.parent / "exact_state_traces_q_le_8_nonzero.csv"
UNMATCHED = HERE / "q6_factorized_cyclic_mirror_unmatched.csv"
ASSIGNMENTS = HERE / "q6_factorized_cyclic_mirror_assignments.csv"
DETAILS = HERE / "q6_unmatched_same_signature_remaining_positive.csv"
SUMMARY = HERE / "q6_unmatched_same_signature_summary.csv"
REPORT = HERE / "q6_unmatched_same_signature_report.md"


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def counts_signature(word):
    return tuple(sorted(Counter(word).items()))


def signature_text(signature):
    return " ".join(f"X{op}:{count}" for op, count in signature)


def is_pure_adjacent_pair_stack(word):
    """True if a linear or cyclic pairing partitions all symbols into equal pairs."""
    n = len(word)
    if n % 2:
        return False
    for offset in (0, 1):
        if all(word[(offset + i) % n] == word[(offset + i + 1) % n]
               for i in range(0, n, 2)):
            return True
    return False


def main():
    exact = [row for row in read_csv(EXACT) if int(row["q"]) == 6]
    positives = [
        {"x0": row["x0"], "sq": row["sq"].strip("[]"), "weight": row["weight"]}
        for row in exact if row["sign"] == "positive"
    ]
    used = {
        (row["x0"], row["positive_sq"])
        for row in read_csv(ASSIGNMENTS)
        if row["mode"] == "factorized_plus_cyclic_shifts_plus_midpoint"
    }
    remaining = [row for row in positives if (row["x0"], row["sq"]) not in used]
    unmatched = read_csv(UNMATCHED)
    positives_by_state = defaultdict(list)
    for row in remaining:
        row["signature"] = counts_signature(row["sq"])
        row["pure_pair_stack"] = is_pure_adjacent_pair_stack(row["sq"])
        positives_by_state[row["x0"]].append(row)

    detail_rows, summary_rows = [], []
    for negative in unmatched:
        target_words = [word for word in negative["positive_candidates"].split("|") if word]
        signatures = {counts_signature(word) for word in target_words}
        same_signature = [
            row for row in positives_by_state[negative["x0"]]
            if row["signature"] in signatures
        ]
        eligible = [row for row in same_signature if not row["pure_pair_stack"]]
        excluded = [row for row in same_signature if row["pure_pair_stack"]]
        for row in eligible:
            matching_words = sorted(word for word in target_words if counts_signature(word) == row["signature"])
            detail_rows.append({
                "x0": negative["x0"], "unmatched_negative": negative["negative_sq"],
                "negative_abs_weight": negative["negative_abs_weight"],
                "remaining_positive": row["sq"], "positive_weight": row["weight"],
                "operator_count_signature": signature_text(row["signature"]),
                "matching_valid_mirror_candidate_words": "|".join(matching_words),
                "direct_mirror_candidate": row["sq"] in target_words,
            })
        summary_rows.append({
            "x0": negative["x0"], "unmatched_negative": negative["negative_sq"],
            "negative_abs_weight": negative["negative_abs_weight"],
            "valid_mirror_candidate_count": len(target_words),
            "candidate_operator_signatures": " ; ".join(sorted(signature_text(sig) for sig in signatures)),
            "remaining_positive_same_signature_nonstack_count": len(eligible),
            "remaining_positive_same_signature_stacked_pair_excluded_count": len(excluded),
            "remaining_positive_same_signature_nonstack_words": "|".join(row["sq"] for row in eligible),
            "excluded_stacked_pair_words": "|".join(row["sq"] for row in excluded),
        })

    write_csv(DETAILS, detail_rows)
    write_csv(SUMMARY, summary_rows)
    lines = [
        "# Remaining Positive Paths by Unmatched Negative",
        "",
        "Remaining positives are exact q=6 positive state configurations not consumed by the combined maximum one-to-one assignment (factorized mirror rotations plus midpoint mirrors). For each unmatched negative, candidate words from its valid exact mirror graph define operator-count signatures. Remaining positives are grouped by the same `(x0, q, operator-count signature)`.",
        "",
        "Words that can be partitioned entirely into adjacent identical-operator pairs are excluded from the nonstack candidate list. This catches linear or cyclic pair stacks such as `112222` and `111111`; excluded words remain listed separately in the summary CSV.",
        "",
        f"Unmatched negatives audited: {len(unmatched)}",
        f"Remaining exact positive configurations before signature filtering: {len(remaining)}",
        f"Signature-compatible nonstack positive rows: {len(detail_rows)}",
        f"Unmatched negatives with at least one signature-compatible nonstack positive: {sum(int(row['remaining_positive_same_signature_nonstack_count']) > 0 for row in summary_rows)}",
        f"Signature-compatible stacked-pair positives excluded: {sum(int(row['remaining_positive_same_signature_stacked_pair_excluded_count']) for row in summary_rows)} (counts can repeat across unmatched negatives)",
        "",
        "## Per-negative summary",
        "| x0 | unmatched negative | nonstack remaining positives | excluded pair stacks |",
        "|---|---|---:|---:|",
    ]
    for row in summary_rows:
        lines.append(
            f"| {row['x0']} | `{row['unmatched_negative']}` | {row['remaining_positive_same_signature_nonstack_count']} | {row['remaining_positive_same_signature_stacked_pair_excluded_count']} |"
        )
    lines += [
        "",
        "The summary CSV has the complete per-negative word lists. The detail CSV has one row per compatible remaining positive, including matching mirror words and operator-count signature.",
        "",
        f"- `{SUMMARY.name}`",
        f"- `{DETAILS.name}`",
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
