#!/usr/bin/env python3
"""Cyclic-midpoint state-specific meron pairing diagnostic."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from html import escape
from pathlib import Path

from midpoint_meron_diagnostic import (
    ROOT,
    Row,
    analyze,
    build_positive_capacity,
    counts,
    doubled_counts,
    read_path_count_rows,
    sig_text,
    write_csv,
)


def cyclic_rotations(word: str) -> list[tuple[int, str]]:
    return [(k, word[k:] + word[:k]) for k in range(len(word))]


def midpoint_split(word: str) -> tuple[str, str]:
    h = len(word) // 2
    return word[:h], word[h:]


def capacity_for(source_mass: float, avail_a: float, avail_b: float, same_family: bool) -> float:
    if same_family:
        return min(source_mass, avail_a)
    return min(source_mass, 2.0 * avail_a, 2.0 * avail_b)


def rotation_candidates(row: Row, capacity: dict) -> list[dict]:
    source_mass = -row.signed_weight
    candidates = []
    for k, rotated in cyclic_rotations(row.sq):
        p, q_half = midpoint_split(rotated)
        sig_a = doubled_counts(p)
        sig_b = doubled_counts(q_half)
        key_a = (row.x0, row.q, sig_a)
        key_b = (row.x0, row.q, sig_b)
        avail_a = capacity.get(key_a, 0.0)
        avail_b = capacity.get(key_b, 0.0)
        cap = capacity_for(source_mass, avail_a, avail_b, key_a == key_b)
        candidates.append(
            {
                "rotation_index": k,
                "rotated_sq": rotated,
                "P": p,
                "Q": q_half,
                "sigA_raw": sig_a,
                "sigB_raw": sig_b,
                "sigA": sig_text(sig_a),
                "sigB": sig_text(sig_b),
                "A_available": avail_a,
                "B_available": avail_b,
                "cap": cap,
                "total_available_mirror_mass": avail_a + avail_b,
                "keyA": key_a,
                "keyB": key_b,
            }
        )
    candidates.sort(
        key=lambda item: (
            -item["cap"],
            -item["total_available_mirror_mass"],
            item["rotation_index"],
            item["sigA"],
            item["sigB"],
        )
    )
    return candidates


def compact_top_rotations(candidates: list[dict], limit: int = 5) -> str:
    parts = []
    for item in candidates[:limit]:
        parts.append(
            " | ".join(
                [
                    f"k={item['rotation_index']}",
                    f"r={item['rotated_sq']}",
                    f"P={item['P']}",
                    f"Q={item['Q']}",
                    f"sigA={item['sigA']}",
                    f"sigB={item['sigB']}",
                    f"A={item['A_available']:.12g}",
                    f"B={item['B_available']:.12g}",
                    f"cap={item['cap']:.12g}",
                ]
            )
        )
    return " || ".join(parts)


def analyze_cyclic(rows: list[Row]) -> dict:
    total_abs = sum(row.abs_weight for row in rows)
    total_signed = sum(row.signed_weight for row in rows)
    raw_sign = total_signed / total_abs if total_abs else 0.0
    negative_mass = sum(-row.signed_weight for row in rows if row.signed_weight < 0.0)

    capacity = build_positive_capacity(rows)
    paired_mass = 0.0
    rotation_rows = []
    unpaired_rows = []
    sectors: dict[tuple[str, str, str], dict] = {}

    negative_rows = sorted(
        (row for row in rows if row.signed_weight < 0.0),
        key=lambda row: (-abs(row.signed_weight), row.q, row.x0, row.sq),
    )

    for row in negative_rows:
        source_mass = -row.signed_weight
        candidates = rotation_candidates(row, capacity)
        best = candidates[0]
        cap = best["cap"]
        status = "unpaired" if cap <= 0.0 else "paired" if cap >= source_mass - 1e-12 else "partially_paired"

        sector_key = (row.x0, sig_text(counts(best["P"])), sig_text(counts(best["Q"])))
        sector = sectors.setdefault(
            sector_key,
            {
                "x0": row.x0,
                "counts_p": sig_text(counts(best["P"])),
                "counts_q": sig_text(counts(best["Q"])),
                "negative_mass": 0.0,
                "paired_mass": 0.0,
                "unpaired_rows": 0,
                "partial_rows": 0,
                "paired_rows": 0,
            },
        )
        sector["negative_mass"] += source_mass
        sector["paired_mass"] += cap
        if status == "unpaired":
            sector["unpaired_rows"] += 1
        elif status == "partially_paired":
            sector["partial_rows"] += 1
        else:
            sector["paired_rows"] += 1

        if cap > 0.0:
            paired_mass += cap
            key_a = best["keyA"]
            key_b = best["keyB"]
            if key_a == key_b:
                capacity[key_a] = max(0.0, capacity.get(key_a, 0.0) - cap)
            else:
                capacity[key_a] = max(0.0, capacity.get(key_a, 0.0) - 0.5 * cap)
                capacity[key_b] = max(0.0, capacity.get(key_b, 0.0) - 0.5 * cap)

        top_rotations = compact_top_rotations(candidates) if status != "paired" else ""
        row_out = {
            "x0": row.x0,
            "q": row.q,
            "raw_sq": row.sq,
            "chosen_rotation": best["rotated_sq"],
            "rotation_index": best["rotation_index"],
            "P": best["P"],
            "Q": best["Q"],
            "sigA": best["sigA"],
            "sigB": best["sigB"],
            "cap": cap,
            "source_mass": source_mass,
            "residual_mass": max(0.0, source_mass - cap),
            "A_available": best["A_available"],
            "B_available": best["B_available"],
            "status": status,
            "top_5_rotations": top_rotations,
        }
        rotation_rows.append(row_out)
        if status != "paired":
            unpaired_rows.append(row_out)

    residual_negative = max(0.0, negative_mass - paired_mass)
    paired_sign = 1.0 - residual_negative / total_abs if total_abs else 0.0
    sector_rows = []
    for row in sectors.values():
        row["unpaired_mass"] = max(0.0, row["negative_mass"] - row["paired_mass"])
        row["mismatch_ratio"] = row["unpaired_mass"] / row["negative_mass"] if row["negative_mass"] else 0.0
        sector_rows.append(row)

    rotation_rows.sort(key=lambda row: (-row["source_mass"], row["q"], row["x0"], row["raw_sq"]))
    unpaired_rows.sort(key=lambda row: (-row["residual_mass"], row["q"], row["x0"], row["raw_sq"]))
    sector_rows.sort(key=lambda row: (-row["unpaired_mass"], -row["negative_mass"], row["x0"], row["counts_p"], row["counts_q"]))

    return {
        "total_abs": total_abs,
        "total_signed": total_signed,
        "raw_sign": raw_sign,
        "paired_sign": paired_sign,
        "negative_mass": negative_mass,
        "paired_mass": paired_mass,
        "residual_negative": residual_negative,
        "paired_fraction": paired_mass / negative_mass if negative_mass else 1.0,
        "unpaired_fraction": residual_negative / negative_mass if negative_mass else 0.0,
        "rotation_rows": rotation_rows,
        "unpaired_rows": unpaired_rows,
        "sector_rows": sector_rows,
    }


def metric_row(case: str, fixed: dict, cyclic: dict) -> dict:
    return {
        "case": case,
        "raw_sign": cyclic["raw_sign"],
        "old_midpoint_paired_sign": fixed["paired_sign"],
        "cyclic_midpoint_paired_sign": cyclic["paired_sign"],
        "old_midpoint_paired_fraction": fixed["paired_fraction"],
        "cyclic_midpoint_paired_fraction": cyclic["paired_fraction"],
        "residual_negative_mass": cyclic["residual_negative"],
        "improvement_over_old_midpoint": cyclic["paired_sign"] - fixed["paired_sign"],
        "success_condition": "cyclic cut explains most residual sign problem"
        if cyclic["paired_sign"] >= 0.99
        else "cyclic cut insufficient; inspect remaining failed sectors",
    }


def write_html(case_dir: Path, metrics: dict, cyclic: dict) -> None:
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

    cards = "".join(
        f"<div class='card'><div>{escape(key)}</div><b>{escape(str(value))}</b></div>"
        for key, value in metrics.items()
        if key != "case"
    )
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Cyclic Midpoint Meron Diagnostic</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Cyclic-Midpoint State-Specific Pairing: {escape(case_dir.name)}</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Top Failed Sectors</h2>{table(cyclic['sector_rows'], ['x0','counts_p','counts_q','negative_mass','paired_mass','unpaired_mass','mismatch_ratio','unpaired_rows','partial_rows','paired_rows'], 100)}</div>
<div class="table-wrap"><h2>Top Unpaired Rows</h2>{table(cyclic['unpaired_rows'], ['x0','q','raw_sq','chosen_rotation','rotation_index','P','Q','sigA','sigB','cap','source_mass','residual_mass','A_available','B_available','status','top_5_rotations'], 200)}</div>
<div class="table-wrap"><h2>Rotation Choices</h2>{table(cyclic['rotation_rows'], ['x0','q','raw_sq','chosen_rotation','rotation_index','P','Q','sigA','sigB','cap','source_mass','residual_mass','A_available','B_available','status'], 500)}</div>
</body></html>
"""
    (case_dir / "cyclic_midpoint_report.html").write_text(html, encoding="utf-8")


def run_case(case_dir: Path, max_q: int | None) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    fixed = analyze(rows)
    cyclic = analyze_cyclic(rows)
    metrics = metric_row(case_dir.name, fixed, cyclic)
    write_csv([metrics], case_dir / "cyclic_midpoint_metrics.csv")
    write_csv(cyclic["sector_rows"], case_dir / "cyclic_midpoint_failed_sectors.csv")
    write_csv(cyclic["unpaired_rows"], case_dir / "cyclic_midpoint_top_unpaired_rows.csv")
    write_csv(cyclic["rotation_rows"], case_dir / "cyclic_midpoint_rotation_choices.csv")
    write_html(case_dir, metrics, cyclic)
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", action="append", type=Path, default=[])
    parser.add_argument("--case-glob", default="")
    parser.add_argument("--max-q", type=int, default=None)
    args = parser.parse_args()

    case_dirs = list(args.case_dir)
    if args.case_glob:
        case_dirs.extend(sorted((ROOT / "outputs").glob(args.case_glob)))
    if not case_dirs:
        raise SystemExit("provide --case-dir or --case-glob")

    for case_dir in case_dirs:
        case_dir = case_dir if case_dir.is_absolute() else ROOT / case_dir
        metrics = run_case(case_dir, args.max_q)
        print(f"CASE: {case_dir.name}")
        for key in [
            "raw_sign",
            "old_midpoint_paired_sign",
            "cyclic_midpoint_paired_sign",
            "old_midpoint_paired_fraction",
            "cyclic_midpoint_paired_fraction",
            "residual_negative_mass",
            "improvement_over_old_midpoint",
            "success_condition",
        ]:
            print(f"{key}: {metrics[key]}")


if __name__ == "__main__":
    main()
