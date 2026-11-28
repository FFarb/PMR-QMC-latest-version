#!/usr/bin/env python3
"""Compare cyclic-midpoint pairing against dressed prime-loop channel pairing."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from html import escape
from pathlib import Path

from cyclic_midpoint_meron_diagnostic import analyze_cyclic
from midpoint_meron_diagnostic import ROOT, read_path_count_rows, write_csv


def read_one_row(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open("r", encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle), {})


def read_rows(path: Path) -> list[dict]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def f(row: dict, key: str, default: float = 0.0) -> float:
    value = row.get(key, "")
    return float(value) if value not in ("", None) else default


def build_mode_rows(case: str, max_q: int | None, cyclic: dict, dressed: dict) -> list[dict]:
    cyclic_sign = cyclic["paired_sign"]
    dressed_sign = f(dressed, "prime_loop_dressed_channel_exact_sign")
    cyclic_fraction = cyclic["paired_fraction"]
    dressed_fraction = f(dressed, "paired_fraction")
    cyclic_residual = cyclic["residual_negative"]
    dressed_residual = f(dressed, "residual_negative_mass")
    return [
        {
            "case": case,
            "max_q": max_q if max_q is not None else "all",
            "mode": "cyclic_midpoint_recomputed",
            "paired_sign": cyclic_sign,
            "paired_negative_fraction": cyclic_fraction,
            "unpaired_negative_fraction": cyclic["unpaired_fraction"],
            "residual_negative_mass": cyclic_residual,
            "gap_to_cyclic_sign": 0.0,
            "extra_residual_vs_cyclic": 0.0,
        },
        {
            "case": case,
            "max_q": max_q if max_q is not None else "all",
            "mode": "dressed_prime_loop_channel_exact",
            "paired_sign": dressed_sign,
            "paired_negative_fraction": dressed_fraction,
            "unpaired_negative_fraction": f(dressed, "unpaired_fraction"),
            "residual_negative_mass": dressed_residual,
            "gap_to_cyclic_sign": cyclic_sign - dressed_sign,
            "extra_residual_vs_cyclic": dressed_residual - cyclic_residual,
        },
    ]


def build_summary(case: str, max_q: int | None, cyclic: dict, dressed: dict, dressed_unpaired: list[dict]) -> dict:
    cyclic_sign = cyclic["paired_sign"]
    dressed_sign = f(dressed, "prime_loop_dressed_channel_exact_sign")
    cyclic_fraction = cyclic["paired_fraction"]
    dressed_fraction = f(dressed, "paired_fraction")
    cyclic_residual = cyclic["residual_negative"]
    dressed_residual = f(dressed, "residual_negative_mass")
    reason_counts = Counter(row.get("failure_reason", "") for row in dressed_unpaired)
    return {
        "case": case,
        "max_q": max_q if max_q is not None else "all",
        "cyclic_paired_sign": cyclic_sign,
        "dressed_channel_paired_sign": dressed_sign,
        "sign_gap_cyclic_minus_dressed": cyclic_sign - dressed_sign,
        "cyclic_paired_negative_fraction": cyclic_fraction,
        "dressed_paired_negative_fraction": dressed_fraction,
        "paired_fraction_gap": cyclic_fraction - dressed_fraction,
        "cyclic_residual_negative_mass": cyclic_residual,
        "dressed_residual_negative_mass": dressed_residual,
        "extra_residual_negative_mass_in_dressed": dressed_residual - cyclic_residual,
        "residual_ratio_dressed_over_cyclic": dressed_residual / cyclic_residual if cyclic_residual else "",
        "raw_sign_recomputed_for_max_q": cyclic["raw_sign"],
        "dressed_report_raw_sign": f(dressed, "raw_sign"),
        "sign_prediction_accuracy": f(dressed, "sign_prediction_accuracy"),
        "local_channel_exact_hit_rate": f(dressed, "local_channel_exact_hit_rate"),
        "child_reattach_failure": f(dressed, "child_reattach_failure"),
        "true_inventory_missing": f(dressed, "true_inventory_missing"),
        "partial_capacity": f(dressed, "partial_capacity"),
        "top_dressed_failure_reasons": "; ".join(f"{name}:{count}" for name, count in reason_counts.most_common()),
    }


def compare_rows(cyclic_unpaired: list[dict], dressed_unpaired: list[dict]) -> list[dict]:
    cyclic_residual = {
        (row["x0"], row["q"], row["raw_sq"]): f(row, "residual_mass")
        for row in cyclic_unpaired
    }
    dressed_residual = {
        (row["x0"], row["q"], row["sq"]): f(row, "residual_mass")
        for row in dressed_unpaired
    }
    keys = set(cyclic_residual) | set(dressed_residual)
    out = []
    for x0, q, sq in keys:
        cres = cyclic_residual.get((x0, q, sq), 0.0)
        dres = dressed_residual.get((x0, q, sq), 0.0)
        out.append(
            {
                "x0": x0,
                "q": q,
                "sq": sq,
                "cyclic_residual_mass": cres,
                "dressed_residual_mass": dres,
                "dressed_minus_cyclic_residual": dres - cres,
                "cyclic_status": "has_residual" if cres > 0.0 else "paired_by_cyclic",
                "dressed_status": "has_residual" if dres > 0.0 else "paired_by_dressed",
            }
        )
    out.sort(key=lambda row: (-row["dressed_minus_cyclic_residual"], -row["dressed_residual_mass"], row["x0"], row["sq"]))
    return out


def table(rows: list[dict], fields: list[str], limit: int) -> str:
    body = []
    for row in rows[:limit]:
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


def write_html(path: Path, summary: dict, mode_rows: list[dict], row_gaps: list[dict], dressed_unpaired: list[dict]) -> None:
    cards = "".join(
        f"<div class='card'><div>{escape(key)}</div><b>{escape(str(value))}</b></div>"
        for key, value in summary.items()
    )
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Cyclic vs Dressed Prime-Loop Comparison</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Cyclic vs Dressed Prime-Loop Channel Pairing</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Mode Comparison</h2>{table(mode_rows, list(mode_rows[0]), 10)}</div>
<div class="table-wrap"><h2>Rows Where Dressed Leaves More Residual</h2>{table(row_gaps, ['x0','q','sq','cyclic_residual_mass','dressed_residual_mass','dressed_minus_cyclic_residual','cyclic_status','dressed_status'], 100)}</div>
<div class="table-wrap"><h2>Top Dressed Remaining Rows</h2>{table(dressed_unpaired, ['x0','q','sq','failure_reason','residual_mass','chosen_candidate','trace'], 100)}</div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def run(case_dir: Path, max_q: int | None) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    cyclic = analyze_cyclic(rows)
    dressed_metrics = read_one_row(case_dir / "dressed_prime_loop_metrics_exact.csv")
    dressed_unpaired = read_rows(case_dir / "dressed_prime_loop_unpaired_rows_exact.csv")

    summary = build_summary(case_dir.name, max_q, cyclic, dressed_metrics, dressed_unpaired)
    mode_rows = build_mode_rows(case_dir.name, max_q, cyclic, dressed_metrics)
    row_gaps = compare_rows(cyclic["unpaired_rows"], dressed_unpaired)

    write_csv([summary], case_dir / "cyclic_vs_dressed_channel_summary.csv")
    write_csv(mode_rows, case_dir / "cyclic_vs_dressed_channel_modes.csv")
    write_csv(row_gaps, case_dir / "cyclic_vs_dressed_channel_row_gaps.csv")
    write_html(case_dir / "cyclic_vs_dressed_channel_report.html", summary, mode_rows, row_gaps, dressed_unpaired)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--max-q", type=int, default=8)
    args = parser.parse_args()
    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    summary = run(case_dir, args.max_q)
    print(case_dir / "cyclic_vs_dressed_channel_report.html")
    for key in [
        "cyclic_paired_sign",
        "dressed_channel_paired_sign",
        "sign_gap_cyclic_minus_dressed",
        "cyclic_residual_negative_mass",
        "dressed_residual_negative_mass",
        "extra_residual_negative_mass_in_dressed",
    ]:
        print(f"{key}: {summary[key]}")


if __name__ == "__main__":
    main()
