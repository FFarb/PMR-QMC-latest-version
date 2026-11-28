#!/usr/bin/env python3
"""Explain the remaining residual structure after cyclic-midpoint pairing."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from functools import lru_cache
from html import escape
from pathlib import Path

from cyclic_midpoint_meron_diagnostic import analyze_cyclic
from midpoint_meron_diagnostic import ROOT, build_positive_capacity, read_path_count_rows, write_csv

sys.path.append(str(ROOT / "exact_enumeration"))
from exact_ring_walks import walk_weight  # noqa: E402


OPS = "0123"


def classify(row: dict) -> str:
    a = float(row["A_available"])
    b = float(row["B_available"])
    cap = float(row["cap"])
    source = float(row["source_mass"])
    if cap >= source - 1e-12:
        return "paired"
    if a <= 1e-12 and b <= 1e-12:
        return "both_mirror_families_empty"
    if a <= 1e-12:
        return "A_family_empty"
    if b <= 1e-12:
        return "B_family_empty"
    return "capacity_starved"


def infer_n_sites(case_dir: Path) -> int | None:
    match = re.search(r"_(\d+)site_", case_dir.name)
    return int(match.group(1)) if match else None


def apply_ring_op(state: str, op: str, n_sites: int) -> str:
    idx = int(op)
    if idx < 0 or idx >= n_sites:
        raise ValueError(f"operator {op} outside {n_sites}-site ring")
    a, b = (idx, idx + 1) if idx < n_sites - 1 else (0, n_sites - 1)
    bits = list(state)
    for site in (a, b):
        bits[site] = "0" if bits[site] == "1" else "1"
    return "".join(bits)


def build_ring_trace(x0: str, sq: str, n_sites: int) -> list[str]:
    states = [x0]
    current = x0
    for op in sq:
        current = apply_ring_op(current, op, n_sites)
        states.append(current)
    return states


def trace_text(states: list[str]) -> str:
    return "-".join(f"z{i}={state}" for i, state in enumerate(states))


def factorize_loop_words(trace: list[str], ops: str) -> list[dict]:
    active_states = [trace[0]]
    active_ops: list[str] = []
    active_indices = [0]
    pos = {trace[0]: 0}
    loops = []
    for t, op in enumerate(ops):
        nxt = trace[t + 1]
        active_ops.append(op)
        active_states.append(nxt)
        active_indices.append(t + 1)
        if nxt not in pos:
            pos[nxt] = len(active_states) - 1
            continue
        j = pos[nxt]
        loop_ops = "".join(active_ops[j:])
        loops.append(
            {
                "word": loop_ops,
                "start_index": active_indices[j],
                "end_index": active_indices[-1],
                "length": len(loop_ops),
            }
        )
        active_states = active_states[: j + 1]
        active_ops = active_ops[:j]
        active_indices = active_indices[: j + 1]
        active_indices[-1] = t + 1
        pos = {state: index for index, state in enumerate(active_states)}
    return loops


def factorization_summary(x0: str, sq: str, n_sites: int | None) -> dict:
    if n_sites is None:
        return {"trace": "", "bad_loop_count": "", "bad_loop_words": "", "factorization": ""}
    trace = build_ring_trace(x0, sq, n_sites)
    loops = factorize_loop_words(trace, sq)
    loop_text = [
        f"word={loop['word']} start={loop['start_index']} end={loop['end_index']} length={loop['length']}"
        for loop in loops
    ]
    return {
        "trace": trace_text(trace),
        "bad_loop_count": "",
        "bad_loop_words": "",
        "factorization": " || ".join(loop_text),
    }


def sig_from_text(text: str) -> tuple[tuple[str, int], ...]:
    if not text:
        return tuple()
    return tuple((part.split(":", 1)[0], int(part.split(":", 1)[1])) for part in text.split())


@lru_cache(maxsize=None)
def exact_positive_family_count(x0: str, q: int, sig: tuple[tuple[str, int], ...]) -> int:
    target = dict(sig)
    count = 0

    def rec(prefix: list[str], remaining: dict[str, int]) -> None:
        nonlocal count
        if len(prefix) == q:
            if all(value == 0 for value in remaining.values()):
                word = "".join(prefix)
                weight = walk_weight(x0, tuple(int(ch) for ch in word), beta=1.0)
                if weight is not None and weight > 0.0:
                    count += 1
            return
        for op in OPS:
            left = remaining.get(op, 0)
            if left <= 0:
                continue
            remaining[op] = left - 1
            prefix.append(op)
            rec(prefix, remaining)
            prefix.pop()
            remaining[op] = left

    if sum(target.values()) != q:
        return 0
    rec([], target)
    return count


def bounded_exact_positive_family_count(x0: str, q: int, sig: tuple[tuple[str, int], ...], n_sites: int | None) -> int | str:
    if q > 8 or n_sites != 4:
        return ""
    return exact_positive_family_count(x0, q, sig)


def read_one_row_csv(path: Path) -> dict:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return next(csv.DictReader(handle), {})


def read_csv_rows(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_existing_cyclic(case_dir: Path) -> dict | None:
    metrics_path = case_dir / "cyclic_midpoint_metrics.csv"
    unpaired_path = case_dir / "cyclic_midpoint_top_unpaired_rows.csv"
    if not metrics_path.exists() or not unpaired_path.exists():
        return None
    metrics = read_one_row_csv(metrics_path)
    return {
        "raw_sign": float(metrics["raw_sign"]),
        "paired_sign": float(metrics["cyclic_midpoint_paired_sign"]),
        "paired_fraction": float(metrics["cyclic_midpoint_paired_fraction"]),
        "residual_negative": float(metrics["residual_negative_mass"]),
        "unpaired_rows": read_csv_rows(unpaired_path),
    }


def aggregate(rows: list[dict], keys: list[str], mass_key: str = "residual_mass") -> list[dict]:
    groups: dict[tuple, dict] = {}
    for row in rows:
        key = tuple(row[item] for item in keys)
        out = groups.setdefault(
            key,
            {item: row[item] for item in keys} | {"rows": 0, "source_mass": 0.0, "residual_mass": 0.0},
        )
        out["rows"] += 1
        out["source_mass"] += float(row["source_mass"])
        out["residual_mass"] += float(row[mass_key])
    for row in groups.values():
        row["residual_fraction_of_source"] = row["residual_mass"] / row["source_mass"] if row["source_mass"] else 0.0
    out_rows = list(groups.values())
    out_rows.sort(key=lambda row: (-row["residual_mass"], -row["source_mass"], tuple(str(row[item]) for item in keys)))
    return out_rows


def depleted_families(rows: list[dict]) -> list[dict]:
    groups: dict[tuple, dict] = {}
    for row in rows:
        if row["missing_mechanism"] == "A_depleted":
            key = (row["x0"], row["q"], "A", row["sigA"])
            original_capacity = float(row["A_original_capacity"])
            exact_words = row["A_exact_positive_words"]
        elif row["missing_mechanism"] == "B_depleted":
            key = (row["x0"], row["q"], "B", row["sigB"])
            original_capacity = float(row["B_original_capacity"])
            exact_words = row["B_exact_positive_words"]
        else:
            continue
        out = groups.setdefault(
            key,
            {
                "x0": row["x0"],
                "q": row["q"],
                "side": key[2],
                "signature": key[3],
                "rows": 0,
                "residual_mass": 0.0,
                "original_capacity": original_capacity,
                "exact_positive_words": exact_words,
            },
        )
        out["rows"] += 1
        out["residual_mass"] += float(row["residual_mass"])
    out_rows = list(groups.values())
    out_rows.sort(key=lambda row: (-row["residual_mass"], row["x0"], row["side"], row["signature"]))
    return out_rows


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


def write_html(
    path: Path,
    summary: dict,
    by_reason: list[dict],
    by_q: list[dict],
    by_sector: list[dict],
    depleted: list[dict],
    rows: list[dict],
) -> None:
    cards = "".join(
        f"<div class='card'><div>{escape(key)}</div><b>{escape(str(value))}</b></div>"
        for key, value in summary.items()
    )
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Cyclic Residual Structure</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Cyclic-Midpoint Residual Structure</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Residual By Failure Class</h2>{table(by_reason, ['failure_class','rows','source_mass','residual_mass','residual_fraction_of_source'], 50)}</div>
<div class="table-wrap"><h2>Residual By q</h2>{table(by_q, ['q','rows','source_mass','residual_mass','residual_fraction_of_source'], 50)}</div>
<div class="table-wrap"><h2>Top Residual Sectors</h2>{table(by_sector, ['x0','sigA','sigB','failure_class','missing_mechanism','rows','source_mass','residual_mass','residual_fraction_of_source'], 100)}</div>
<div class="table-wrap"><h2>Top Depleted Mirror Families</h2>{table(depleted, ['x0','q','side','signature','rows','residual_mass','original_capacity','exact_positive_words'], 100)}</div>
<div class="table-wrap"><h2>Top Residual Rows With Factorization</h2>{table(rows, ['x0','q','raw_sq','failure_class','missing_mechanism','residual_mass','source_mass','chosen_rotation','rotation_index','P_half','Q_half','sigA','sigB','A_available','B_available','A_original_capacity','B_original_capacity','A_exact_positive_words','B_exact_positive_words','bad_loop_count','bad_loop_words','top_5_rotations','factorization'], 100)}</div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def run(case_dir: Path, max_q: int | None, factorize_limit: int) -> dict:
    n_sites = infer_n_sites(case_dir)
    rows = read_path_count_rows(case_dir, max_q)
    original_capacity = build_positive_capacity(rows)
    cyclic = load_existing_cyclic(case_dir) if max_q is None else None
    if cyclic is None:
        cyclic = analyze_cyclic(rows)
    residual_rows = []
    for row in cyclic["unpaired_rows"]:
        out = dict(row)
        out["P_half"] = out.pop("P")
        out["Q_half"] = out.pop("Q")
        out["failure_class"] = classify(row)
        sig_a = sig_from_text(row["sigA"])
        sig_b = sig_from_text(row["sigB"])
        key_a = (row["x0"], int(row["q"]), sig_a)
        key_b = (row["x0"], int(row["q"]), sig_b)
        a_original = original_capacity.get(key_a, 0.0)
        b_original = original_capacity.get(key_b, 0.0)
        out["A_original_capacity"] = a_original
        out["B_original_capacity"] = b_original
        out["A_exact_positive_words"] = bounded_exact_positive_family_count(row["x0"], int(row["q"]), sig_a, n_sites)
        out["B_exact_positive_words"] = bounded_exact_positive_family_count(row["x0"], int(row["q"]), sig_b, n_sites)
        mechanisms = []
        if float(row["A_available"]) <= 1e-12:
            mechanisms.append("A_depleted" if a_original > 1e-12 else "A_absent_in_sample")
        if float(row["B_available"]) <= 1e-12:
            mechanisms.append("B_depleted" if b_original > 1e-12 else "B_absent_in_sample")
        if not mechanisms:
            mechanisms.append("insufficient_remaining_capacity")
        out["missing_mechanism"] = "+".join(mechanisms)
        out.update({"trace": "", "bad_loop_count": "", "bad_loop_words": "", "factorization": ""})
        residual_rows.append(out)

    residual_rows.sort(key=lambda row: (-float(row["residual_mass"]), row["q"], row["x0"], row["raw_sq"]))
    for row in residual_rows[:factorize_limit]:
        row.update(factorization_summary(row["x0"], row["raw_sq"], n_sites))
    by_reason = aggregate(residual_rows, ["failure_class"])
    by_q = aggregate(residual_rows, ["q"])
    by_sector = aggregate(residual_rows, ["x0", "sigA", "sigB", "failure_class", "missing_mechanism"])
    depleted = depleted_families(residual_rows)
    reason_counter = Counter(row["failure_class"] for row in residual_rows)
    mechanism_counter = Counter(row["missing_mechanism"] for row in residual_rows)
    summary = {
        "case": case_dir.name,
        "max_q": max_q if max_q is not None else "all",
        "n_sites": n_sites if n_sites is not None else "",
        "factorized_top_rows": min(factorize_limit, len(residual_rows)),
        "raw_sign": cyclic["raw_sign"],
        "cyclic_paired_sign": cyclic["paired_sign"],
        "paired_negative_fraction": cyclic["paired_fraction"],
        "residual_negative_mass": cyclic["residual_negative"],
        "residual_row_count": len(residual_rows),
        "failure_class_counts": "; ".join(f"{key}:{value}" for key, value in reason_counter.most_common()),
        "missing_mechanism_counts": "; ".join(f"{key}:{value}" for key, value in mechanism_counter.most_common()),
    }

    suffix = f"q{max_q}" if max_q is not None else "allq"
    write_csv([summary], case_dir / f"cyclic_residual_structure_summary_{suffix}.csv")
    write_csv(by_reason, case_dir / f"cyclic_residual_structure_by_reason_{suffix}.csv")
    write_csv(by_q, case_dir / f"cyclic_residual_structure_by_q_{suffix}.csv")
    write_csv(by_sector, case_dir / f"cyclic_residual_structure_by_sector_{suffix}.csv")
    write_csv(depleted, case_dir / f"cyclic_residual_depleted_families_{suffix}.csv")
    write_csv(residual_rows, case_dir / f"cyclic_residual_structure_rows_{suffix}.csv")
    write_html(case_dir / f"cyclic_residual_structure_report_{suffix}.html", summary, by_reason, by_q, by_sector, depleted, residual_rows)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--max-q", type=int, default=8)
    parser.add_argument("--all-q", action="store_true")
    parser.add_argument("--factorize-limit", type=int, default=200)
    args = parser.parse_args()
    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    max_q = None if args.all_q else args.max_q
    summary = run(case_dir, max_q, args.factorize_limit)
    suffix = f"q{max_q}" if max_q is not None else "allq"
    print(case_dir / f"cyclic_residual_structure_report_{suffix}.html")
    for key, value in summary.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
