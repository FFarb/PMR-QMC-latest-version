import argparse
import csv
from collections import defaultdict
from pathlib import Path


def parse_sq(text: str) -> tuple[int, ...]:
    raw = text.strip().strip("[]").replace(",", " ")
    if not raw:
        return ()
    return tuple(int(part) for part in raw.split())


def load_rows(path: Path) -> list[dict]:
    rows = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            seq = parse_sq(row["sq"])
            rows.append(
                {
                    "q": int(row["q"]),
                    "x0": row["x0"],
                    "sq": seq,
                    "remaining": float(row["remaining_count"]),
                    "original": float(row["original_count"]),
                    "mean_signed": float(row["mean_signed_weight"]),
                    "mean_abs": float(row["mean_abs_weight"]),
                }
            )
    return rows


def multiset_key(q: int, x0: str, seq: tuple[int, ...]) -> tuple:
    counts = [0, 0, 0, 0]
    for op in seq:
        counts[op] += 1
    return (q, x0, *counts)


def doubled_half_keys(row: dict) -> list[tuple]:
    seq = row["sq"]
    mid = len(seq) // 2
    keys = []
    for half in (seq[:mid], seq[mid:]):
        counts = [0, 0, 0, 0]
        for op in half:
            counts[op] += 2
        keys.append((row["q"], row["x0"], *counts))
    return keys


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-dir", required=True)
    parser.add_argument("--prefix", default="leftover_perm_single")
    parser.add_argument("--top", type=int, default=20)
    args = parser.parse_args()
    case_dir = Path(args.case_dir)
    neg = load_rows(case_dir / f"{args.prefix}_negative.csv")
    pos = load_rows(case_dir / f"{args.prefix}_positive.csv")
    pos_buckets: dict[tuple, list[dict]] = defaultdict(list)
    for row in pos:
        pos_buckets[multiset_key(row["q"], row["x0"], row["sq"])].append(row)

    hits = []
    for row in neg:
        candidates = []
        for key in doubled_half_keys(row):
            candidates.extend(pos_buckets.get(key, []))
        total_partner_count = sum(item["remaining"] for item in candidates)
        if total_partner_count > 0:
            hits.append((total_partner_count, row, candidates))
    hits.sort(key=lambda item: (-item[0], item[1]["q"], item[1]["x0"], item[1]["sq"]))
    print(f"negative_rows={len(neg)}")
    print(f"positive_rows={len(pos)}")
    print(f"negative_rows_with_leftover_positive_partner={len(hits)}")
    print(f"total_negative_remaining_with_partner={sum(row['remaining'] for _, row, _ in hits)}")
    print(f"total_partner_remaining_seen={sum(total for total, _, _ in hits)}")
    for total, row, candidates in hits[: args.top]:
        print(
            "HIT",
            f"q={row['q']}",
            f"x0={row['x0']}",
            f"neg_count={row['remaining']}",
            f"partner_total={total}",
            f"sq={row['sq']}",
            f"first_partner={candidates[0]['sq'] if candidates else ()}",
            f"first_partner_count={candidates[0]['remaining'] if candidates else 0}",
        )


if __name__ == "__main__":
    main()
