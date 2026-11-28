#!/usr/bin/env python3
"""State-specific midpoint meron pairing diagnostic for sampled PMR-QMC paths."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


@dataclass
class Row:
    x0: str
    sq: str
    q: int
    signed_weight: float
    abs_weight: float
    count: float
    n_signed_weight: float = float("nan")
    n_abs_weight: float = float("nan")


def parse_sq(text: str) -> str:
    raw = text.strip()
    if raw.startswith("[") and raw.endswith("]"):
        raw = raw[1:-1]
    return "".join(part for part in raw.replace(",", " ").split())


def reverse_word(word: str) -> str:
    return word[::-1]


def counts(word: str) -> tuple[tuple[str, int], ...]:
    c: dict[str, int] = {}
    for x in word:
        c[x] = c.get(x, 0) + 1
    return tuple(sorted(c.items()))


def doubled_counts(word: str) -> tuple[tuple[str, int], ...]:
    return tuple((k, 2 * v) for k, v in counts(word))


def midpoint_split(sq: str) -> tuple[str, str]:
    h = len(sq) // 2
    return sq[:h], sq[h:]


def sig_text(sig: tuple[tuple[str, int], ...]) -> str:
    return " ".join(f"{k}:{v}" for k, v in sig) if sig else "empty"


def read_path_count_rows(case_dir: Path, max_q: int | None) -> list[Row]:
    path = case_dir / "path_measurement_counts_sorted_by_q.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    rows: list[Row] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for raw in csv.DictReader(handle):
            q = int(raw["q"])
            if max_q is not None and q > max_q:
                continue
            if q == 0 or q % 2:
                continue
            signed = float(raw["total_signed_weight"])
            abs_w = float(raw["total_abs_weight"])
            if signed == 0.0 and abs_w == 0.0:
                continue
            rows.append(
                Row(
                    x0=raw["x0"],
                    sq=parse_sq(raw["sq"]),
                    q=q,
                    signed_weight=signed,
                    abs_weight=abs_w,
                    count=float(raw["measurement_count"]),
                    n_signed_weight=float(raw.get("total_N_signed_weight", "nan")),
                    n_abs_weight=float(raw.get("total_N_abs_weight", "nan")),
                )
            )
    return rows


def build_positive_capacity(rows: list[Row]) -> dict[tuple[str, int, tuple[tuple[str, int], ...]], float]:
    capacity: dict[tuple[str, int, tuple[tuple[str, int], ...]], float] = defaultdict(float)
    for row in rows:
        if row.signed_weight > 0.0:
            capacity[(row.x0, row.q, counts(row.sq))] += row.signed_weight
    return capacity


def analyze(rows: list[Row]) -> dict:
    total_abs = sum(row.abs_weight for row in rows)
    total_signed = sum(row.signed_weight for row in rows)
    raw_sign = total_signed / total_abs if total_abs else 0.0
    negative_mass = sum(-row.signed_weight for row in rows if row.signed_weight < 0.0)

    capacity = build_positive_capacity(rows)
    original_capacity = dict(capacity)
    paired_mass = 0.0
    paired_rows = []
    unpaired_rows = []
    sectors: dict[tuple[str, tuple[tuple[str, int], ...], tuple[tuple[str, int], ...]], dict] = {}

    negative_rows = sorted(
        (row for row in rows if row.signed_weight < 0.0),
        key=lambda row: (-abs(row.signed_weight), row.q, row.x0, row.sq),
    )

    for row in negative_rows:
        p, q_half = midpoint_split(row.sq)
        sig_a = doubled_counts(p)
        sig_b = doubled_counts(q_half)
        key_a = (row.x0, row.q, sig_a)
        key_b = (row.x0, row.q, sig_b)
        avail_a = capacity.get(key_a, 0.0)
        avail_b = capacity.get(key_b, 0.0)
        same_family = key_a == key_b
        if same_family:
            cap = min(-row.signed_weight, avail_a)
        else:
            cap = min(-row.signed_weight, 2.0 * avail_a, 2.0 * avail_b)

        sector_key = (row.x0, counts(p), counts(q_half))
        sector = sectors.setdefault(
            sector_key,
            {
                "x0": row.x0,
                "counts_p": sig_text(counts(p)),
                "counts_q": sig_text(counts(q_half)),
                "negative_mass": 0.0,
                "paired_mass": 0.0,
                "available_a_mass_initial": 0.0,
                "available_b_mass_initial": 0.0,
                "failed_rows": 0,
                "paired_rows": 0,
            },
        )
        sector["negative_mass"] += -row.signed_weight
        sector["available_a_mass_initial"] += original_capacity.get(key_a, 0.0)
        sector["available_b_mass_initial"] += original_capacity.get(key_b, 0.0)

        if cap <= 0.0:
            reason = "missing family" if avail_a <= 0.0 or avail_b <= 0.0 else "zero capacity"
            sector["failed_rows"] += 1
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "negative_mass": -row.signed_weight,
                    "P": p,
                    "Q": q_half,
                    "reverse_P": reverse_word(p),
                    "reverse_Q": reverse_word(q_half),
                    "counts_P": sig_text(counts(p)),
                    "counts_Q": sig_text(counts(q_half)),
                    "expected_sigA": sig_text(sig_a),
                    "expected_sigB": sig_text(sig_b),
                    "available_A_mass": avail_a,
                    "available_B_mass": avail_b,
                    "reason": reason,
                }
            )
            continue

        paired_mass += cap
        sector["paired_mass"] += cap
        sector["paired_rows"] += 1
        if same_family:
            capacity[key_a] = max(0.0, avail_a - cap)
        else:
            capacity[key_a] = max(0.0, avail_a - 0.5 * cap)
            capacity[key_b] = max(0.0, avail_b - 0.5 * cap)
        paired_rows.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "negative_mass": -row.signed_weight,
                "paired_mass": cap,
                "P": p,
                "Q": q_half,
                "expected_sigA": sig_text(sig_a),
                "expected_sigB": sig_text(sig_b),
            }
        )

        residual = -row.signed_weight - cap
        if residual > 1e-12:
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "negative_mass": residual,
                    "P": p,
                    "Q": q_half,
                    "reverse_P": reverse_word(p),
                    "reverse_Q": reverse_word(q_half),
                    "counts_P": sig_text(counts(p)),
                    "counts_Q": sig_text(counts(q_half)),
                    "expected_sigA": sig_text(sig_a),
                    "expected_sigB": sig_text(sig_b),
                    "available_A_mass": capacity.get(key_a, 0.0),
                    "available_B_mass": capacity.get(key_b, 0.0),
                    "reason": "partial capacity",
                }
            )

    residual_negative = max(0.0, negative_mass - paired_mass)
    paired_sign = 1.0 - residual_negative / total_abs if total_abs else 0.0
    sector_rows = []
    for sector in sectors.values():
        available = min(sector["available_a_mass_initial"], sector["available_b_mass_initial"])
        sector["unpaired_mass"] = max(0.0, sector["negative_mass"] - sector["paired_mass"])
        sector["mismatch_ratio"] = sector["unpaired_mass"] / sector["negative_mass"] if sector["negative_mass"] else 0.0
        sector["available_positive_mirror_mass"] = available
        sector_rows.append(sector)

    sector_rows.sort(key=lambda row: (-row["unpaired_mass"], -row["negative_mass"], row["x0"], row["counts_p"], row["counts_q"]))
    unpaired_rows.sort(key=lambda row: (-row["negative_mass"], row["q"], row["x0"], row["sq"]))
    paired_rows.sort(key=lambda row: (-row["paired_mass"], row["q"], row["x0"], row["sq"]))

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
        "paired_rows": paired_rows,
        "unpaired_rows": unpaired_rows,
        "sector_rows": sector_rows,
    }


def write_csv(rows: list[dict], path: Path) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_summary(case_dir: Path, result: dict) -> None:
    lines = [
        f"RAW SIGN: {result['raw_sign']:.12g}",
        f"PAIRED SIGN: {result['paired_sign']:.12g}",
        f"PAIRED FRACTION: {result['paired_fraction']:.12g}",
        f"UNPAIRED FRACTION: {result['unpaired_fraction']:.12g}",
        f"TOTAL ABS MASS: {result['total_abs']:.12g}",
        f"NEGATIVE MASS: {result['negative_mass']:.12g}",
        f"PAIRED NEGATIVE MASS: {result['paired_mass']:.12g}",
        f"RESIDUAL NEGATIVE MASS: {result['residual_negative']:.12g}",
        "",
        "Top unpaired sectors:",
    ]
    for row in result["sector_rows"][:20]:
        lines.append(
            f"x0={row['x0']} countsP={row['counts_p']} countsQ={row['counts_q']} "
            f"unpaired={row['unpaired_mass']:.12g} neg={row['negative_mass']:.12g} "
            f"mismatch={row['mismatch_ratio']:.6g}"
        )
    lines.append("")
    lines.append("Top unpaired negative words:")
    for row in result["unpaired_rows"][:20]:
        lines.append(
            f"x0={row['x0']} q={row['q']} sq={row['sq']} unpaired={row['negative_mass']:.12g} "
            f"P={row['P']} Q={row['Q']} sigA={row['expected_sigA']} sigB={row['expected_sigB']} "
            f"A={row['available_A_mass']:.12g} B={row['available_B_mass']:.12g} reason={row['reason']}"
        )
    (case_dir / "midpoint_meron_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_html(case_dir: Path, result: dict) -> None:
    def table(rows: list[dict], fields: list[str]) -> str:
        body = []
        for row in rows:
            body.append("<tr>" + "".join(f"<td><code>{escape(str(row.get(field, '')))}</code></td>" for field in fields) + "</tr>")
        return "<table><thead><tr>" + "".join(f"<th>{escape(field)}</th>" for field in fields) + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"

    metrics = [
        ("RAW SIGN", result["raw_sign"]),
        ("PAIRED SIGN", result["paired_sign"]),
        ("PAIRED FRACTION", result["paired_fraction"]),
        ("UNPAIRED FRACTION", result["unpaired_fraction"]),
    ]
    cards = "".join(f"<div class='card'><div>{escape(k)}</div><b>{v:.12g}</b></div>" for k, v in metrics)
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Midpoint Meron Diagnostic</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:20px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>State-Specific Midpoint Meron Pairing</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Top Unpaired Sectors</h2>{table(result['sector_rows'][:100], ['x0','counts_p','counts_q','negative_mass','paired_mass','unpaired_mass','available_positive_mirror_mass','mismatch_ratio','failed_rows','paired_rows'])}</div>
<div class="table-wrap"><h2>Top Unpaired Negative Words</h2>{table(result['unpaired_rows'][:200], ['x0','q','sq','negative_mass','P','Q','counts_P','counts_Q','expected_sigA','expected_sigB','available_A_mass','available_B_mass','reason'])}</div>
<div class="table-wrap"><h2>Top Paired Rows</h2>{table(result['paired_rows'][:200], ['x0','q','sq','negative_mass','paired_mass','P','Q','expected_sigA','expected_sigB'])}</div>
</body></html>
"""
    (case_dir / "midpoint_meron_report.html").write_text(html, encoding="utf-8")


def run_case(case_dir: Path, max_q: int | None) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    result = analyze(rows)
    write_csv(result["paired_rows"], case_dir / "midpoint_meron_paired_rows.csv")
    write_csv(result["unpaired_rows"], case_dir / "midpoint_meron_unpaired_rows.csv")
    write_csv(result["sector_rows"], case_dir / "midpoint_meron_sector_breakdown.csv")
    write_summary(case_dir, result)
    write_html(case_dir, result)
    return result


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
        result = run_case(case_dir, args.max_q)
        print(f"CASE: {case_dir.name}")
        print(f"RAW SIGN: {result['raw_sign']:.12g}")
        print(f"PAIRED SIGN: {result['paired_sign']:.12g}")
        print(f"PAIRED FRACTION: {result['paired_fraction']:.12g}")
        print(f"UNPAIRED FRACTION: {result['unpaired_fraction']:.12g}")
        print("Top unpaired sectors:")
        for row in result["sector_rows"][:5]:
            print(
                f"  x0={row['x0']} countsP={row['counts_p']} countsQ={row['counts_q']} "
                f"unpaired={row['unpaired_mass']:.12g} mismatch={row['mismatch_ratio']:.6g}"
            )


if __name__ == "__main__":
    main()
