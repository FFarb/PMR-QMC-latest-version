#!/usr/bin/env python3
"""Stream aggregate experiment_samples.csv into path_measurement_counts_sorted_by_q.csv."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

FIELDS = [
    "q",
    "x0",
    "sq",
    "measurement_count",
    "first_sample_id",
    "last_sample_id",
    "total_signed_weight",
    "mean_signed_weight",
    "total_abs_weight",
    "mean_abs_weight",
    "mean_wrap_bond_uses",
    "mode",
    "t_parameters",
    "v_parameters",
]


def normalize_sq(raw: str) -> str:
    text = raw.strip()
    if text.startswith("[") and text.endswith("]"):
        text = text[1:-1]
    parts = text.replace(",", " ").split()
    return "[" + ", ".join(parts) + "]"


def aggregate(case_dir: Path) -> list[dict]:
    sample_path = case_dir / "experiment_samples.csv"
    if not sample_path.exists():
        raise FileNotFoundError(sample_path)

    grouped: dict[tuple[int, str, str], dict] = {}
    with sample_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            q = int(row["q"])
            x0 = row["x0"]
            sq = normalize_sq(row["sq"])
            key = (q, x0, sq)
            sample_id = int(row["sample_id"])
            signed = float(row["signed_weight"])
            abs_w = float(row["abs_weight"])
            wrap = float(row["wrap_bond_uses"])
            item = grouped.get(key)
            if item is None:
                item = {
                    "q": q,
                    "x0": x0,
                    "sq": sq,
                    "measurement_count": 0,
                    "first_sample_id": sample_id,
                    "last_sample_id": sample_id,
                    "total_signed_weight": 0.0,
                    "total_abs_weight": 0.0,
                    "wrap_sum": 0.0,
                    "mode": row["mode"],
                    "t_parameters": row["t_params"],
                    "v_parameters": row["v_params"],
                }
                grouped[key] = item
            item["measurement_count"] += 1
            item["first_sample_id"] = min(item["first_sample_id"], sample_id)
            item["last_sample_id"] = max(item["last_sample_id"], sample_id)
            item["total_signed_weight"] += signed
            item["total_abs_weight"] += abs_w
            item["wrap_sum"] += wrap

    rows = []
    for item in grouped.values():
        count = item["measurement_count"]
        rows.append(
            {
                "q": item["q"],
                "x0": item["x0"],
                "sq": item["sq"],
                "measurement_count": count,
                "first_sample_id": item["first_sample_id"],
                "last_sample_id": item["last_sample_id"],
                "total_signed_weight": item["total_signed_weight"],
                "mean_signed_weight": item["total_signed_weight"] / count,
                "total_abs_weight": item["total_abs_weight"],
                "mean_abs_weight": item["total_abs_weight"] / count,
                "mean_wrap_bond_uses": item["wrap_sum"] / count,
                "mode": item["mode"],
                "t_parameters": item["t_parameters"],
                "v_parameters": item["v_parameters"],
            }
        )
    rows.sort(key=lambda row: (row["q"], row["sq"], row["x0"]))
    return rows


def write_rows(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    args = parser.parse_args()

    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    rows = aggregate(case_dir)
    out = case_dir / "path_measurement_counts_sorted_by_q.csv"
    write_rows(rows, out)
    print(f"wrote {out}")
    print(f"unique paths {len(rows)}")


if __name__ == "__main__":
    main()
