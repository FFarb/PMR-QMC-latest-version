#!/usr/bin/env python3
"""Build one comparison report for midpoint meron diagnostics."""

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


def read_summary(case_dir: Path) -> dict[str, float]:
    path = case_dir / "midpoint_meron_summary.txt"
    if not path.exists():
        raise FileNotFoundError(path)
    out: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if ":" not in line:
            continue
        key, value = line.split(":", 1)
        try:
            out[key.strip()] = float(value.strip())
        except ValueError:
            pass
    return out


def read_top_sectors(case_dir: Path, limit: int) -> list[dict]:
    path = case_dir / "midpoint_meron_sector_breakdown.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        for key in ["negative_mass", "paired_mass", "unpaired_mass", "mismatch_ratio", "available_positive_mirror_mass"]:
            row[key] = float(row[key])
    return rows[:limit]


def write_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def table(rows: list[dict], fields: list[str]) -> str:
    body = []
    for row in rows:
        cells = []
        for field in fields:
            value = row.get(field, "")
            if isinstance(value, float):
                value = f"{value:.12g}"
            cells.append(f"<td><code>{escape(str(value))}</code></td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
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
    summary_rows = []
    sector_rows = []
    for case in cases:
        case_dir = ROOT / "outputs" / case
        summary = read_summary(case_dir)
        summary_rows.append(
            {
                "case": case,
                "beta": beta_label(case),
                "raw_sign": summary["RAW SIGN"],
                "paired_sign": summary["PAIRED SIGN"],
                "paired_fraction": summary["PAIRED FRACTION"],
                "unpaired_fraction": summary["UNPAIRED FRACTION"],
                "total_abs_mass": summary["TOTAL ABS MASS"],
                "negative_mass": summary["NEGATIVE MASS"],
                "paired_negative_mass": summary["PAIRED NEGATIVE MASS"],
                "residual_negative_mass": summary["RESIDUAL NEGATIVE MASS"],
            }
        )
        for rank, row in enumerate(read_top_sectors(case_dir, args.top), start=1):
            sector_rows.append(
                {
                    "case": case,
                    "beta": beta_label(case),
                    "rank": rank,
                    "x0": row["x0"],
                    "counts_p": row["counts_p"],
                    "counts_q": row["counts_q"],
                    "negative_mass": row["negative_mass"],
                    "paired_mass": row["paired_mass"],
                    "unpaired_mass": row["unpaired_mass"],
                    "mismatch_ratio": row["mismatch_ratio"],
                    "available_positive_mirror_mass": row["available_positive_mirror_mass"],
                    "failed_rows": row["failed_rows"],
                    "paired_rows": row["paired_rows"],
                }
            )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_csv(summary_rows, args.out_dir / "midpoint_meron_beta2_5_comparison.csv")
    write_csv(sector_rows, args.out_dir / "midpoint_meron_beta2_5_top_sectors.csv")

    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Midpoint Meron Beta 2-5 Comparison</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left;position:sticky;top:0}}
code{{font-family:Consolas,monospace}} .bad{{color:#9d1c1c;font-weight:700}} .good{{color:#146238;font-weight:700}}
</style></head><body>
<h1>State-Specific Midpoint Meron Pairing: Beta 2-5</h1>
<div class="table-wrap"><h2>Metrics</h2>{table(summary_rows, ['case','beta','raw_sign','paired_sign','paired_fraction','unpaired_fraction','total_abs_mass','negative_mass','paired_negative_mass','residual_negative_mass'])}</div>
<div class="table-wrap"><h2>Top Failed Sectors Per Case</h2>{table(sector_rows, ['case','beta','rank','x0','counts_p','counts_q','negative_mass','paired_mass','unpaired_mass','mismatch_ratio','available_positive_mirror_mass','failed_rows','paired_rows'])}</div>
</body></html>
"""
    (args.out_dir / "midpoint_meron_beta2_5_comparison.html").write_text(html, encoding="utf-8")
    print(args.out_dir / "midpoint_meron_beta2_5_comparison.html")


if __name__ == "__main__":
    main()
