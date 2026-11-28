#!/usr/bin/env python3
"""Report raw/paired signs and remaining unpaired positive/negative mass."""

from __future__ import annotations

import argparse
import csv
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read_total_masses(case_dir: Path) -> dict[str, float]:
    path = case_dir / "path_measurement_counts_sorted_by_q.csv"
    total_signed = 0.0
    total_abs = 0.0
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            total_signed += float(row["total_signed_weight"])
            total_abs += float(row["total_abs_weight"])
    negative = (total_abs - total_signed) / 2.0
    positive = (total_abs + total_signed) / 2.0
    return {
        "total_signed": total_signed,
        "total_abs": total_abs,
        "positive_mass": positive,
        "negative_mass": negative,
        "raw_sign": total_signed / total_abs if total_abs else 0.0,
    }


def read_midpoint_summary(case_dir: Path) -> dict[str, float]:
    out = {}
    path = case_dir / "midpoint_meron_summary.txt"
    if not path.exists():
        return out
    key_map = {
        "PAIRED SIGN": "reported_sign",
        "PAIRED FRACTION": "paired_fraction",
        "RESIDUAL NEGATIVE MASS": "residual_negative_mass",
        "PAIRED NEGATIVE MASS": "paired_negative_mass",
    }
    for line in path.read_text(encoding="utf-8").splitlines():
        if ":" not in line:
            continue
        key, value = line.split(":", 1)
        if key.strip() in key_map:
            out[key_map[key.strip()]] = float(value.strip())
    return out


def read_one_row_csv(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle), {})


def mode_rows(case_dir: Path, masses: dict[str, float]) -> list[dict]:
    modes = []
    midpoint = read_midpoint_summary(case_dir)
    if midpoint:
        modes.append(
            {
                "mode": "fixed_midpoint",
                "reported_sign": midpoint["reported_sign"],
                "paired_fraction": midpoint["paired_fraction"],
                "paired_negative_mass": midpoint.get("paired_negative_mass", masses["negative_mass"] * midpoint["paired_fraction"]),
                "residual_negative_mass": midpoint["residual_negative_mass"],
            }
        )

    cyclic = read_one_row_csv(case_dir / "cyclic_midpoint_metrics.csv")
    if cyclic:
        modes.append(
            {
                "mode": "cyclic_midpoint",
                "reported_sign": float(cyclic["cyclic_midpoint_paired_sign"]),
                "paired_fraction": float(cyclic["cyclic_midpoint_paired_fraction"]),
                "paired_negative_mass": masses["negative_mass"] * float(cyclic["cyclic_midpoint_paired_fraction"]),
                "residual_negative_mass": float(cyclic["residual_negative_mass"]),
            }
        )

    for mode, filename in [
        ("prime_loop_exact", "prime_loop_pairing_metrics.csv"),
        ("prime_loop_family_fallback", "prime_loop_pairing_metrics_family_fallback.csv"),
    ]:
        row = read_one_row_csv(case_dir / filename)
        if not row:
            continue
        modes.append(
            {
                "mode": mode,
                "reported_sign": float(row["prime_loop_paired_sign"]),
                "paired_fraction": float(row["paired_negative_fraction"]),
                "paired_negative_mass": masses["negative_mass"] * float(row["paired_negative_fraction"]),
                "residual_negative_mass": float(row["residual_negative_mass"]),
            }
        )
    return modes


def build_rows(case_dir: Path) -> list[dict]:
    masses = read_total_masses(case_dir)
    rows = [
        {
            "case": case_dir.name,
            "mode": "raw",
            "reported_sign": masses["raw_sign"],
            "ledger_sign_after_pairing": masses["raw_sign"],
            "paired_negative_mass": 0.0,
            "paired_positive_mass": 0.0,
            "remaining_unpaired_positive_mass": masses["positive_mass"],
            "remaining_unpaired_negative_mass": masses["negative_mass"],
            "remaining_unpaired_abs_mass": masses["total_abs"],
            "remaining_negative_fraction_of_original_negative": 1.0,
        }
    ]
    for mode in mode_rows(case_dir, masses):
        paired_negative = min(mode["paired_negative_mass"], masses["negative_mass"], masses["positive_mass"])
        remaining_positive = max(0.0, masses["positive_mass"] - paired_negative)
        remaining_negative = max(0.0, masses["negative_mass"] - paired_negative)
        denom = remaining_positive + remaining_negative
        rows.append(
            {
                "case": case_dir.name,
                "mode": mode["mode"],
                "reported_sign": mode["reported_sign"],
                "ledger_sign_after_pairing": (remaining_positive - remaining_negative) / denom if denom else 1.0,
                "paired_negative_mass": paired_negative,
                "paired_positive_mass": paired_negative,
                "remaining_unpaired_positive_mass": remaining_positive,
                "remaining_unpaired_negative_mass": remaining_negative,
                "remaining_unpaired_abs_mass": denom,
                "remaining_negative_fraction_of_original_negative": remaining_negative / masses["negative_mass"] if masses["negative_mass"] else 0.0,
            }
        )
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_html(rows: list[dict], path: Path) -> None:
    fields = list(rows[0])
    body = []
    for row in rows:
        body.append(
            "<tr>"
            + "".join(
                f"<td><code>{escape(f'{row[field]:.12g}' if isinstance(row[field], float) else str(row[field]))}</code></td>"
                for field in fields
            )
            + "</tr>"
        )
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Pairing Remaining Mass Report</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left;position:sticky;top:0}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Raw vs Paired Remaining Mass</h1>
<div class="table-wrap"><table><thead><tr>{''.join(f'<th>{escape(field)}</th>' for field in fields)}</tr></thead><tbody>{''.join(body)}</tbody></table></div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, default=ROOT / "outputs" / "uniform_t_uniform_v_beta5_2m")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "reports")
    args = parser.parse_args()
    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows = build_rows(case_dir)
    stem = f"{case_dir.name}_pairing_remaining_mass"
    csv_path = args.out_dir / f"{stem}.csv"
    html_path = args.out_dir / f"{stem}.html"
    write_csv(rows, csv_path)
    write_html(rows, html_path)
    print(csv_path)
    print(html_path)


if __name__ == "__main__":
    main()
