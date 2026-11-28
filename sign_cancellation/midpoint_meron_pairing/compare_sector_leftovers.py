#!/usr/bin/env python3
"""Compare cyclic and independent-inventory leftovers across sector cases."""

from __future__ import annotations

import argparse
import csv
from html import escape
from pathlib import Path

from midpoint_meron_diagnostic import ROOT, write_csv


def read_one(path: Path) -> dict:
    if not path.exists() or path.stat().st_size == 0:
        return {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle), {})


def f(row: dict, key: str) -> float | str:
    value = row.get(key, "")
    if value == "":
        return ""
    return float(value)


def first_available(*values):
    for value in values:
        if value != "":
            return value
    return ""


def case_row(case_dir: Path) -> dict:
    cyclic = read_one(case_dir / "cyclic_midpoint_metrics.csv")
    independent = read_one(case_dir / "independent_inventory_midpoint_summary.csv")
    residual = read_one(case_dir / "cyclic_residual_structure_summary_allq.csv")
    return {
        "case": case_dir.name,
        "raw_sign": first_available(f(cyclic, "raw_sign"), f(independent, "raw_sign")),
        "cyclic_midpoint_sign": f(cyclic, "cyclic_midpoint_paired_sign"),
        "cyclic_residual_negative_mass": f(cyclic, "residual_negative_mass"),
        "independent_oracle_sign": f(independent, "independent_inventory_oracle_sign"),
        "independent_greedy_sign": f(independent, "independent_inventory_greedy_sign"),
        "independent_oracle_residual": f(independent, "independent_oracle_residual_negative_mass"),
        "independent_greedy_residual": f(independent, "independent_greedy_residual_negative_mass"),
        "cyclic_residual_rows": f(residual, "residual_row_count"),
        "cyclic_failure_class_counts": residual.get("failure_class_counts", ""),
        "cyclic_missing_mechanism_counts": residual.get("missing_mechanism_counts", ""),
    }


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


def write_html(path: Path, rows: list[dict]) -> None:
    fields = list(rows[0])
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Sector Leftover Comparison</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Sector Leftover Comparison</h1>
<div class="table-wrap">{table(rows, fields)}</div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, action="append", required=True)
    parser.add_argument("--out-prefix", type=Path, default=ROOT / "reports" / "sector_leftover_comparison")
    args = parser.parse_args()
    rows = []
    for raw_case in args.case_dir:
        case_dir = raw_case if raw_case.is_absolute() else ROOT / raw_case
        rows.append(case_row(case_dir))
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    write_csv(rows, args.out_prefix.with_suffix(".csv"))
    write_html(args.out_prefix.with_suffix(".html"), rows)
    print(args.out_prefix.with_suffix(".html"))


if __name__ == "__main__":
    main()
