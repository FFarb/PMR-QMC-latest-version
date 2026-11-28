#!/usr/bin/env python3
"""Merge MPI greedy_path_counts_rank_*.csv shards into local path-count input."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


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
]


def merge_shards(case_dir: Path) -> list[dict]:
    rows: dict[tuple[str, str, str], dict] = {}
    shards = sorted(case_dir.glob("greedy_path_counts_rank_*.csv"))
    if not shards:
        raise FileNotFoundError(f"no greedy_path_counts_rank_*.csv files found in {case_dir}")
    for shard in shards:
        print(f"reading {shard.name}")
        with shard.open("r", encoding="utf-8", newline="") as handle:
            for raw in csv.DictReader(handle):
                key = (raw["q"], raw["x0"], raw["sq"])
                row = rows.setdefault(
                    key,
                    {
                        "q": int(raw["q"]),
                        "x0": raw["x0"],
                        "sq": raw["sq"],
                        "measurement_count": 0,
                        "first_sample_id": None,
                        "last_sample_id": None,
                        "total_signed_weight": 0.0,
                        "total_abs_weight": 0.0,
                    },
                )
                count = int(raw["measurement_count"])
                first = int(raw["first_sample_id"])
                last = int(raw["last_sample_id"])
                row["measurement_count"] += count
                row["first_sample_id"] = first if row["first_sample_id"] is None else min(row["first_sample_id"], first)
                row["last_sample_id"] = last if row["last_sample_id"] is None else max(row["last_sample_id"], last)
                row["total_signed_weight"] += float(raw["total_signed_weight"])
                row["total_abs_weight"] += float(raw["total_abs_weight"])
    out_rows = []
    for row in rows.values():
        count = row["measurement_count"]
        row["mean_signed_weight"] = row["total_signed_weight"] / count if count else 0.0
        row["mean_abs_weight"] = row["total_abs_weight"] / count if count else 0.0
        out_rows.append(row)
    out_rows.sort(key=lambda item: (int(item["q"]), item["x0"], item["sq"]))
    return out_rows


def write_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[field] for field in FIELDS})


def write_summary(rows: list[dict], path: Path) -> None:
    total_abs = sum(float(row["total_abs_weight"]) for row in rows)
    total_signed = sum(float(row["total_signed_weight"]) for row in rows)
    total_measurements = sum(int(row["measurement_count"]) for row in rows)
    negative_mass = sum(-float(row["total_signed_weight"]) for row in rows if float(row["total_signed_weight"]) < 0.0)
    by_q = defaultdict(lambda: {"rows": 0, "measurements": 0, "signed": 0.0, "abs": 0.0})
    for row in rows:
        item = by_q[int(row["q"])]
        item["rows"] += 1
        item["measurements"] += int(row["measurement_count"])
        item["signed"] += float(row["total_signed_weight"])
        item["abs"] += float(row["total_abs_weight"])
    with path.open("w", encoding="utf-8") as handle:
        handle.write("=== MPI Greedy Stats Merge Summary ===\n")
        handle.write(f"unique_rows={len(rows)}\n")
        handle.write(f"total_measurements={total_measurements}\n")
        handle.write(f"raw_sign={total_signed / total_abs if total_abs else 0.0:.17g}\n")
        handle.write(f"negative_mass={negative_mass:.17g}\n")
        handle.write("\nq\trows\tmeasurements\traw_sign\n")
        for q, item in sorted(by_q.items()):
            sign = item["signed"] / item["abs"] if item["abs"] else 0.0
            handle.write(f"{q}\t{item['rows']}\t{item['measurements']}\t{sign:.17g}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    out = args.case_dir / "path_measurement_counts_sorted_by_q.csv"
    if out.exists() and not args.force:
        print(f"reusing existing {out}")
        return
    rows = merge_shards(args.case_dir)
    write_csv(rows, out)
    write_summary(rows, args.case_dir / "mpi_greedy_stats_merge_summary.txt")
    print(out)
    print(args.case_dir / "mpi_greedy_stats_merge_summary.txt")


if __name__ == "__main__":
    main()
