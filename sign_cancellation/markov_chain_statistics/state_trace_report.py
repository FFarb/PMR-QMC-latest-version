#!/usr/bin/env python3
"""Build state traces z0-z1-...-zq for sampled PMR-QMC paths."""

from __future__ import annotations

import argparse
import csv
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

# Matches src/hamiltonian.hpp P_matrix under format_lattice_bits order.
OP_FLIPS = {
    0: (0, 1),
    1: (1, 2),
    2: (0, 3),
    3: (2, 3),
}


def parse_sq(text: str) -> tuple[int, ...]:
    raw = text.strip()
    if raw.startswith("[") and raw.endswith("]"):
        raw = raw[1:-1]
    raw = raw.replace(",", " ")
    if not raw.strip():
        return ()
    if " " not in raw and all(ch.isdigit() for ch in raw):
        return tuple(int(ch) for ch in raw)
    return tuple(int(part) for part in raw.split())


def apply_op(state: str, op: int) -> str:
    bits = list(state)
    for idx in OP_FLIPS[op]:
        bits[idx] = "0" if bits[idx] == "1" else "1"
    return "".join(bits)


def build_state_trace(x0: str, sq: tuple[int, ...]) -> list[str]:
    states = [x0]
    curr = x0
    for op in sq:
        curr = apply_op(curr, op)
        states.append(curr)
    return states


def trace_text(states: list[str]) -> str:
    return "-".join(f"z{i}={state}" for i, state in enumerate(states))


def find_inner_loops(states: list[str]) -> str:
    loops = []
    for a in range(0, max(0, len(states) - 2)):
        for b in range(a + 2, len(states)):
            if states[a] == states[b]:
                loops.append(f"{a}:{b}")
    return " ".join(loops)


def input_path_for(case_dir: Path, source: str) -> Path:
    if source == "measurements":
        return case_dir / "all_measurements_sorted_by_q.csv"
    if source == "counts":
        return case_dir / "path_measurement_counts_sorted_by_q.csv"
    if source == "unique_paths":
        return case_dir / "path_measurement_counts_sorted_by_q.csv"
    if source == "cyclic_unpaired":
        return case_dir / "cyclic_midpoint_top_unpaired_rows.csv"
    raise ValueError(source)


def read_rows(path: Path, max_q: int | None, max_rows: int | None) -> list[dict]:
    rows = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            q = int(row["q"])
            if max_q is not None and q > max_q:
                continue
            sq_source = row.get("sq", row.get("raw_sq", ""))
            sq = parse_sq(sq_source)
            states = build_state_trace(row["x0"], sq)
            rows.append(
                {
                    "q": q,
                    "x0": row["x0"],
                    "sq": "[" + "".join(str(x) for x in sq) + "]",
                    "chosen_rotation": row.get("chosen_rotation", ""),
                    "rotation_index": row.get("rotation_index", ""),
                    "P": row.get("P", ""),
                    "Q": row.get("Q", ""),
                    "status": row.get("status", ""),
                    "residual_mass": row.get("residual_mass", ""),
                    "state_trace": trace_text(states),
                    "is_closed": states[0] == states[-1],
                    "inner_loops": find_inner_loops(states),
                    "measurement_count": row.get("measurement_count", "1"),
                    "sample_id": row.get("sample_id", ""),
                    "signed_weight": row.get("signed_weight", row.get("total_signed_weight", "")),
                    "abs_weight": row.get("abs_weight", row.get("total_abs_weight", "")),
                }
            )
            if max_rows is not None and len(rows) >= max_rows:
                break
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    fields = [
        "q",
        "x0",
        "sq",
        "chosen_rotation",
        "rotation_index",
        "P",
        "Q",
        "status",
        "residual_mass",
        "state_trace",
        "is_closed",
        "inner_loops",
        "measurement_count",
        "sample_id",
        "signed_weight",
        "abs_weight",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_html(rows: list[dict], path: Path) -> None:
    body = []
    fields = ["q", "x0", "sq", "chosen_rotation", "rotation_index", "P", "Q", "status", "residual_mass", "state_trace", "is_closed", "inner_loops", "measurement_count", "sample_id"]
    for row in rows:
        body.append("<tr>" + "".join(f"<td><code>{escape(str(row[field]))}</code></td>" for field in fields) + "</tr>")
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>PMR-QMC State Traces</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left;position:sticky;top:0}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>PMR-QMC State Traces</h1>
<div class="table-wrap"><table><thead><tr>{''.join(f'<th>{escape(field)}</th>' for field in fields)}</tr></thead><tbody>{''.join(body)}</tbody></table></div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--source", choices=("counts", "unique_paths", "measurements", "cyclic_unpaired"), default="counts")
    parser.add_argument("--max-q", type=int, default=None)
    parser.add_argument("--max-rows", type=int, default=5000)
    parser.add_argument("--no-html", action="store_true")
    args = parser.parse_args()

    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    in_path = input_path_for(case_dir, args.source)
    rows = read_rows(in_path, args.max_q, args.max_rows)
    stem = f"state_traces_{args.source}"
    if args.max_q is not None:
        stem += f"_q_le_{args.max_q}"
    write_csv(rows, case_dir / f"{stem}.csv")
    if not args.no_html:
        write_html(rows, case_dir / f"{stem}.html")
    print(f"wrote {case_dir / f'{stem}.csv'}")
    if not args.no_html:
        print(f"wrote {case_dir / f'{stem}.html'}")


if __name__ == "__main__":
    main()
