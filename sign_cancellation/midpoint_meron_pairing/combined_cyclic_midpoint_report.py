#!/usr/bin/env python3
"""Build one beta 2-5 comparison for cyclic-midpoint diagnostics."""

from __future__ import annotations

import argparse
import csv
import re
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASES = (
    "uniform_t_uniform_v_beta2_1m",
    "uniform_t_uniform_v_beta3_1m",
    "uniform_t_uniform_v_beta4_1m",
    "uniform_t_uniform_v_beta5_1m",
    "uniform_t_uniform_v_beta5_2m",
)


def beta_label(case: str) -> str:
    match = re.search(r"beta(\d+)", case)
    return f"beta {match.group(1)}" if match else case


def read_one_row(path: Path) -> dict:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle))


def read_top_sectors(case_dir: Path, limit: int) -> list[dict]:
    path = case_dir / "cyclic_midpoint_failed_sectors.csv"
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))[:limit]


def write_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def table(rows: list[dict], fields: list[str]) -> str:
    body = []
    for row in rows:
        body.append(
            "<tr>"
            + "".join(f"<td><code>{escape(str(row.get(field, '')))}</code></td>" for field in fields)
            + "</tr>"
        )
    return (
        "<table><thead><tr>"
        + "".join(f"<th>{escape(field)}</th>" for field in fields)
        + "</tr></thead><tbody>"
        + "".join(body)
        + "</tbody></table>"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="append", default=[])
    parser.add_argument("--top", type=int, default=10)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "reports")
    args = parser.parse_args()

    cases = tuple(args.case) if args.case else DEFAULT_CASES
    metric_rows = []
    sector_rows = []
    for case in cases:
        case_dir = ROOT / "outputs" / case
        metrics = read_one_row(case_dir / "cyclic_midpoint_metrics.csv")
        metrics["beta"] = beta_label(case)
        metric_rows.append(metrics)
        for rank, row in enumerate(read_top_sectors(case_dir, args.top), start=1):
            row = dict(row)
            row["case"] = case
            row["beta"] = beta_label(case)
            row["rank"] = rank
            sector_rows.append(row)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(metric_rows, args.out_dir / "cyclic_midpoint_beta2_5_comparison.csv")
    write_csv(sector_rows, args.out_dir / "cyclic_midpoint_beta2_5_top_sectors.csv")

    metric_fields = [
        "case",
        "beta",
        "raw_sign",
        "old_midpoint_paired_sign",
        "cyclic_midpoint_paired_sign",
        "old_midpoint_paired_fraction",
        "cyclic_midpoint_paired_fraction",
        "residual_negative_mass",
        "improvement_over_old_midpoint",
        "success_condition",
    ]
    sector_fields = [
        "case",
        "beta",
        "rank",
        "x0",
        "counts_p",
        "counts_q",
        "negative_mass",
        "paired_mass",
        "unpaired_mass",
        "mismatch_ratio",
        "unpaired_rows",
        "partial_rows",
        "paired_rows",
    ]
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Cyclic Midpoint Beta 2-5 Comparison</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left;position:sticky;top:0}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Cyclic-Midpoint State-Specific Pairing: Beta 2-5</h1>
<div class="table-wrap"><h2>Fixed vs Cyclic Metrics</h2>{table(metric_rows, metric_fields)}</div>
<div class="table-wrap"><h2>Top Remaining Failed Sectors</h2>{table(sector_rows, sector_fields)}</div>
</body></html>
"""
    (args.out_dir / "cyclic_midpoint_beta2_5_comparison.html").write_text(html, encoding="utf-8")
    print(args.out_dir / "cyclic_midpoint_beta2_5_comparison.html")


if __name__ == "__main__":
    main()
