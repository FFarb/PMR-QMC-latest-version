#!/usr/bin/env python3
"""Exact closed-walk state traces for the 4-site, 2-particle ring."""

from __future__ import annotations

import argparse
import csv
import itertools
from html import escape
from pathlib import Path

from exact_ring_walks import DEFAULT_ZS, OPS, parse_z, walk_weight


OP_FLIPS = {
    0: (0, 1),
    1: (1, 2),
    2: (0, 3),
    3: (2, 3),
}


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


def sq_text(seq: tuple[int, ...]) -> str:
    return "[" + "".join(str(x) for x in seq) + "]"


def generate_rows(z_values: tuple[str, ...], q_values: tuple[int, ...], beta: float, nonzero_only: bool) -> list[dict]:
    rows = []
    for z in z_values:
        parse_z(z)
        for q in q_values:
            for seq in itertools.product(OPS, repeat=q):
                weight = walk_weight(z, seq, beta)
                if weight is None:
                    continue
                if nonzero_only and weight == 0.0:
                    continue
                states = build_state_trace(z, seq)
                rows.append(
                    {
                        "q": q,
                        "x0": z,
                        "sq": sq_text(seq),
                        "weight": weight,
                        "sign": "negative" if weight < 0.0 else "positive" if weight > 0.0 else "zero",
                        "state_trace": trace_text(states),
                        "is_closed": states[0] == states[-1],
                        "inner_loops": find_inner_loops(states),
                    }
                )
    rows.sort(key=lambda row: (row["q"], row["x0"], row["sq"]))
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    fields = ["q", "x0", "sq", "weight", "sign", "state_trace", "is_closed", "inner_loops"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_html(rows: list[dict], path: Path, max_rows: int) -> None:
    fields = ["q", "x0", "sq", "weight", "sign", "state_trace", "inner_loops"]
    body = []
    for row in rows[:max_rows]:
        body.append("<tr>" + "".join(f"<td><code>{escape(str(row[field]))}</code></td>" for field in fields) + "</tr>")
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Exact q<=8 State Traces</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left;position:sticky;top:0}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Exact Closed-Walk State Traces, q &lt;= 8</h1>
<p>Showing {min(len(rows), max_rows)} of {len(rows)} rows.</p>
<div class="table-wrap"><table><thead><tr>{''.join(f'<th>{escape(field)}</th>' for field in fields)}</tr></thead><tbody>{''.join(body)}</tbody></table></div>
</body></html>
"""
    path.write_text(html, encoding="utf-8")


def parse_csv_arg(text: str) -> tuple[str, ...]:
    return tuple(item.strip() for item in text.split(",") if item.strip())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, default=7.0)
    parser.add_argument("--q", default="0,2,4,6,8")
    parser.add_argument("--z", default=",".join(DEFAULT_ZS))
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--html-max-rows", type=int, default=20000)
    parser.add_argument("--no-html", action="store_true")
    parser.add_argument("--nonzero-only", action="store_true")
    args = parser.parse_args()

    q_values = tuple(int(q) for q in parse_csv_arg(args.q))
    z_values = parse_csv_arg(args.z)
    rows = generate_rows(z_values, q_values, args.beta, args.nonzero_only)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "_nonzero" if args.nonzero_only else ""
    csv_path = args.out_dir / f"exact_state_traces_q_le_8{suffix}.csv"
    html_path = args.out_dir / f"exact_state_traces_q_le_8{suffix}.html"
    write_csv(rows, csv_path)
    if not args.no_html:
        write_html(rows, html_path, args.html_max_rows)
    print(f"wrote {csv_path}")
    if not args.no_html:
        print(f"wrote {html_path}")


if __name__ == "__main__":
    main()
