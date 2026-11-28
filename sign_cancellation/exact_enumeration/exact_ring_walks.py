#!/usr/bin/env python3
"""Exact closed-walk enumeration for the 4-site, 2-particle ring."""

from __future__ import annotations

import argparse
import csv
import html
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path


N = 4
OPS = (0, 1, 2, 3)
DEFAULT_QS = (4, 6, 8)
DEFAULT_ZS = ("1100", "1010", "1001", "0110", "0101", "0011")

P_MASKS = (
    int("0011", 2),
    int("0110", 2),
    int("1001", 2),
    int("1100", 2),
)

D0_COEFF = (0.25, 0.25, 0.25, 0.25)
D0_MASKS = (
    int("11", 2),
    int("110", 2),
    int("1100", 2),
    int("1001", 2),
)

D_COEFF = (
    (-0.5, 0.5),
    (-0.5, 0.5),
    (-0.5, 0.5),
    (-0.5, 0.5),
)
D_MASKS = (
    (int("0", 2), int("11", 2)),
    (int("0", 2), int("110", 2)),
    (int("110", 2), int("1111", 2)),
    (int("0", 2), int("1100", 2)),
)


def parse_z(bits: str) -> int:
    if len(bits) != N or any(c not in "01" for c in bits):
        raise ValueError(f"z must be a {N}-bit string")
    if bits.count("1") != 2:
        raise ValueError("this enumerator is restricted to the 2-particle sector")
    mask = 0
    for i, bit in enumerate(bits):
        if bit == "1":
            mask |= 1 << i
    return mask


def parity(mask: int) -> int:
    return mask.bit_count() & 1


def energy(lattice: int) -> float:
    not_lattice = (~lattice) & ((1 << N) - 1)
    total = 0.0
    for coeff, mask in zip(D0_COEFF, D0_MASKS):
        total -= (2 * parity(mask & not_lattice) - 1) * coeff
    return 0.0 if abs(total) <= 1e-12 else total


def d_value(lattice: int, op: int) -> float:
    not_lattice = (~lattice) & ((1 << N) - 1)
    total = 0.0
    for coeff, mask in zip(D_COEFF[op], D_MASKS[op]):
        total -= (2 * parity(mask & not_lattice) - 1) * coeff
    return 0.0 if abs(total) <= 1e-12 else total


@lru_cache(maxsize=None)
def exp_divided_difference(nodes: tuple[float, ...]) -> float:
    ordered = tuple(sorted(nodes))
    if ordered != nodes:
        return exp_divided_difference(ordered)
    if len(nodes) == 1:
        return math.exp(nodes[0])
    if nodes[0] == nodes[-1]:
        return math.exp(nodes[0]) / math.factorial(len(nodes) - 1)

    a = nodes[0]
    b = next(x for x in nodes if x != a)
    without_a = list(nodes)
    without_a.remove(a)
    without_b = list(nodes)
    without_b.remove(b)
    return (
        exp_divided_difference(tuple(without_a))
        - exp_divided_difference(tuple(without_b))
    ) / (b - a)


def beta_pow_factorial(q: int, beta: float) -> float:
    value = 1.0
    for k in range(1, q + 1):
        value *= -beta / k
    return value


def walk_weight(z: str, seq: tuple[int, ...], beta: float) -> float | None:
    lattice = parse_z(z)
    start = lattice
    energies: list[float] = []
    d_product = 1.0
    for op in seq:
        energies.append(energy(lattice))
        lattice ^= P_MASKS[op]
        d_product *= d_value(lattice, op)
    energies.append(energy(lattice))
    if lattice != start:
        return None
    q = len(seq)
    nodes = tuple(-beta * e for e in energies)
    return exp_divided_difference(nodes) * beta_pow_factorial(q, beta) * d_product


def enumerate_walks(z_values: tuple[str, ...], q_values: tuple[int, ...], beta: float) -> dict:
    cases = []
    for z in z_values:
        parse_z(z)
        for q in q_values:
            negative = []
            positive = []
            zero_count = 0
            for seq in itertools.product(OPS, repeat=q):
                weight = walk_weight(z, seq, beta)
                if weight is None:
                    continue
                row = {"sq": "[" + "".join(str(x) for x in seq) + "]", "weight": weight}
                if weight < 0.0:
                    negative.append(row)
                elif weight > 0.0:
                    positive.append(row)
                else:
                    zero_count += 1
            negative.sort(key=lambda r: (r["weight"], r["sq"]))
            positive.sort(key=lambda r: (-r["weight"], r["sq"]))
            cases.append(
                {
                    "z": z,
                    "q": q,
                    "negative": negative,
                    "positive": positive,
                    "zero_count": zero_count,
                    "closed_count": len(negative) + len(positive) + zero_count,
                }
            )
    return {"beta": beta, "q_values": q_values, "z_values": z_values, "cases": cases}


def build_path_statistics(z_values: tuple[str, ...], q_values: tuple[int, ...], beta: float) -> list[dict]:
    stats = []
    for q in q_values:
        for seq in itertools.product(OPS, repeat=q):
            row = {
                "q": q,
                "sq": "[" + "".join(str(x) for x in seq) + "]",
                "appearance_count": 0,
                "negative_count": 0,
                "positive_count": 0,
                "zero_count": 0,
                "signed_weight_sum": 0.0,
                "abs_weight_sum": 0.0,
                "z_sectors": [],
            }
            for z in z_values:
                weight = walk_weight(z, seq, beta)
                if weight is None:
                    continue
                row["appearance_count"] += 1
                row["signed_weight_sum"] += weight
                row["abs_weight_sum"] += abs(weight)
                row["z_sectors"].append(z)
                if weight < 0.0:
                    row["negative_count"] += 1
                elif weight > 0.0:
                    row["positive_count"] += 1
                else:
                    row["zero_count"] += 1
            if row["appearance_count"]:
                row["z_sectors"] = " ".join(row["z_sectors"])
                stats.append(row)
    stats.sort(key=lambda r: (r["q"], -r["appearance_count"], r["sq"]))
    return stats


def write_text_tables(data: dict, out_dir: Path) -> None:
    for case in data["cases"]:
        path = out_dir / f"z_{case['z']}_q_{case['q']}.txt"
        with path.open("w", encoding="utf-8") as handle:
            handle.write(f"z=|{case['z']}> q={case['q']} beta={data['beta']}\n")
            handle.write(f"closed walks: {case['closed_count']} zero weight: {case['zero_count']}\n\n")
            handle.write("negative Sqs\n")
            for row in case["negative"]:
                handle.write(f"{row['sq']:<12} {row['weight']:.12g}\n")
            handle.write("\npositive Sqs\n")
            for row in case["positive"]:
                handle.write(f"{row['sq']:<12} {row['weight']:.12g}\n")


def write_path_statistics(stats: list[dict], out_dir: Path) -> None:
    csv_path = out_dir / "path_appearance_statistics.csv"
    fields = [
        "q",
        "sq",
        "appearance_count",
        "negative_count",
        "positive_count",
        "zero_count",
        "signed_weight_sum",
        "abs_weight_sum",
        "z_sectors",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in stats:
            writer.writerow(row)

    summary: dict[int, dict[str, float]] = {}
    for row in stats:
        q = int(row["q"])
        if q not in summary:
            summary[q] = {
                "appearing_paths": 0,
                "total_appearances": 0,
                "negative_appearances": 0,
                "positive_appearances": 0,
                "zero_appearances": 0,
            }
        summary[q]["appearing_paths"] += 1
        summary[q]["total_appearances"] += int(row["appearance_count"])
        summary[q]["negative_appearances"] += int(row["negative_count"])
        summary[q]["positive_appearances"] += int(row["positive_count"])
        summary[q]["zero_appearances"] += int(row["zero_count"])

    with (out_dir / "path_appearance_summary.txt").open("w", encoding="utf-8") as handle:
        handle.write("q appearing_paths total_appearances negative positive zero\n")
        for q, row in sorted(summary.items()):
            handle.write(
                f"{q} {int(row['appearing_paths'])} {int(row['total_appearances'])} "
                f"{int(row['negative_appearances'])} {int(row['positive_appearances'])} "
                f"{int(row['zero_appearances'])}\n"
            )

    payload = json.dumps({"rows": stats, "q_values": sorted(summary)}, separators=(",", ":"))
    options_q = "\n".join(f'<option value="{q}">q={q}</option>' for q in sorted(summary))
    (out_dir / "path_appearance_statistics.html").write_text(
        f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Path Appearance Statistics</title>
<style>
body {{ margin: 0; font-family: Segoe UI, system-ui, sans-serif; color: #182033; background: #f7f8fb; }}
header {{ padding: 18px 24px; background: white; border-bottom: 1px solid #d8dee8; }}
h1 {{ margin: 0 0 12px; font-size: 22px; }}
label {{ display: grid; gap: 4px; width: 120px; font-size: 13px; color: #657084; }}
select {{ padding: 7px 9px; border: 1px solid #d8dee8; border-radius: 6px; background: white; }}
main {{ padding: 18px 24px 28px; }}
.meta {{ margin-bottom: 12px; color: #657084; font-size: 13px; }}
.table-wrap {{ max-height: calc(100vh - 150px); overflow: auto; background: white; border: 1px solid #d8dee8; border-radius: 8px; }}
table {{ width: 100%; border-collapse: collapse; font-family: Consolas, ui-monospace, monospace; font-size: 13px; }}
th, td {{ padding: 5px 8px; border-bottom: 1px solid #edf0f5; text-align: right; white-space: nowrap; }}
th {{ position: sticky; top: 0; background: #fbfcfe; color: #657084; font-family: Segoe UI, system-ui, sans-serif; }}
th:first-child, td:first-child, th:last-child, td:last-child {{ text-align: left; }}
</style>
</head>
<body>
<header>
  <h1>Path Appearance Statistics</h1>
  <label>walk length<select id="q">{options_q}</select></label>
</header>
<main>
  <div class="meta" id="meta"></div>
  <div class="table-wrap"><table>
    <thead><tr><th>Pauli word</th><th>appears</th><th>neg</th><th>pos</th><th>zero</th><th>sum W</th><th>sum |W|</th><th>z sectors</th></tr></thead>
    <tbody id="rows"></tbody>
  </table></div>
</main>
<script>
const DATA = {payload};
const qSel = document.getElementById('q');
function render() {{
  const q = Number(qSel.value);
  const rows = DATA.rows.filter(r => r.q === q);
  const appearances = rows.reduce((a, r) => a + r.appearance_count, 0);
  document.getElementById('meta').textContent = `q=${{q}} appearing paths=${{rows.length}} total z-sector appearances=${{appearances}}`;
  document.getElementById('rows').innerHTML = rows.map(r => `<tr><td>${{r.sq}}</td><td>${{r.appearance_count}}</td><td>${{r.negative_count}}</td><td>${{r.positive_count}}</td><td>${{r.zero_count}}</td><td>${{Number(r.signed_weight_sum).toFixed(12)}}</td><td>${{Number(r.abs_weight_sum).toFixed(12)}}</td><td>${{r.z_sectors}}</td></tr>`).join('');
}}
qSel.value = DATA.q_values.includes(8) ? '8' : String(DATA.q_values[DATA.q_values.length - 1]);
qSel.addEventListener('change', render);
render();
</script>
</body>
</html>
""",
        encoding="utf-8",
    )


def write_html_report(data: dict, path: Path) -> None:
    payload = json.dumps(data, separators=(",", ":"))
    options_z = "\n".join(
        f'<option value="{html.escape(z)}">|{html.escape(z)}&gt;</option>' for z in data["z_values"]
    )
    options_q = "\n".join(f'<option value="{q}">q={q}</option>' for q in data["q_values"])
    path.write_text(
        f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Exact Ring Walk Enumeration</title>
<style>
:root {{ color-scheme: light; --line: #d8dee8; --muted: #657084; --bg: #f7f8fb; }}
* {{ box-sizing: border-box; }}
body {{ margin: 0; font-family: Segoe UI, system-ui, sans-serif; background: var(--bg); color: #172033; }}
header {{ padding: 18px 24px; border-bottom: 1px solid var(--line); background: white; }}
h1 {{ margin: 0 0 12px; font-size: 22px; font-weight: 650; }}
.controls {{ display: flex; gap: 12px; align-items: center; flex-wrap: wrap; }}
label {{ font-size: 13px; color: var(--muted); display: grid; gap: 4px; }}
select {{ min-width: 120px; padding: 7px 9px; border: 1px solid var(--line); border-radius: 6px; background: white; }}
main {{ padding: 18px 24px 28px; }}
.meta {{ margin-bottom: 12px; color: var(--muted); font-size: 13px; }}
.grid {{ display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 16px; }}
section {{ min-width: 0; background: white; border: 1px solid var(--line); border-radius: 8px; overflow: hidden; }}
h2 {{ margin: 0; padding: 10px 12px; font-size: 15px; border-bottom: 1px solid var(--line); }}
.neg h2 {{ color: #a12828; }}
.pos h2 {{ color: #1d6d3a; }}
.table-wrap {{ max-height: calc(100vh - 190px); overflow: auto; }}
table {{ width: 100%; border-collapse: collapse; font-family: Consolas, ui-monospace, monospace; font-size: 13px; }}
th, td {{ padding: 5px 8px; border-bottom: 1px solid #edf0f5; text-align: left; white-space: nowrap; }}
th {{ position: sticky; top: 0; background: #fbfcfe; color: var(--muted); font-family: Segoe UI, system-ui, sans-serif; font-weight: 600; }}
td:last-child, th:last-child {{ text-align: right; }}
@media (max-width: 760px) {{ .grid {{ grid-template-columns: 1fr; }} .table-wrap {{ max-height: 46vh; }} }}
</style>
</head>
<body>
<header>
  <h1>Exact Closed Walks, 4-Site Ring, 2 Particles</h1>
  <div class="controls">
    <label>z sector<select id="z">{options_z}</select></label>
    <label>walk length<select id="q">{options_q}</select></label>
  </div>
</header>
<main>
  <div class="meta" id="meta"></div>
  <div class="grid">
    <section class="neg"><h2>Negative Sqs</h2><div class="table-wrap"><table><thead><tr><th>Pauli word</th><th>weight</th></tr></thead><tbody id="neg"></tbody></table></div></section>
    <section class="pos"><h2>Positive Sqs</h2><div class="table-wrap"><table><thead><tr><th>Pauli word</th><th>weight</th></tr></thead><tbody id="pos"></tbody></table></div></section>
  </div>
</main>
<script>
const DATA = {payload};
const byCase = new Map(DATA.cases.map(c => [`${{c.z}}|${{c.q}}`, c]));
const zSel = document.getElementById('z');
const qSel = document.getElementById('q');
function renderRows(rows) {{
  return rows.map(r => `<tr><td>${{r.sq}}</td><td>${{Number(r.weight).toFixed(12)}}</td></tr>`).join('');
}}
function render() {{
  const c = byCase.get(`${{zSel.value}}|${{qSel.value}}`);
  document.getElementById('meta').textContent = `z=|${{c.z}}> q=${{c.q}} beta=${{DATA.beta}} closed walks=${{c.closed_count}} zero-weight=${{c.zero_count}} negative=${{c.negative.length}} positive=${{c.positive.length}}`;
  document.getElementById('neg').innerHTML = renderRows(c.negative);
  document.getElementById('pos').innerHTML = renderRows(c.positive);
}}
zSel.value = DATA.z_values.includes('0101') ? '0101' : DATA.z_values[0];
qSel.value = DATA.q_values.includes(4) ? '4' : String(DATA.q_values[0]);
zSel.addEventListener('change', render);
qSel.addEventListener('change', render);
render();
</script>
</body>
</html>
""",
        encoding="utf-8",
    )


def parse_csv_arg(text: str) -> tuple[str, ...]:
    return tuple(item.strip() for item in text.split(",") if item.strip())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, default=7.0)
    parser.add_argument("--q", default="4,6,8", help="comma-separated q values")
    parser.add_argument("--stats-q", default="0,1,2,3,4,5,6,7,8", help="comma-separated q values for path appearance statistics")
    parser.add_argument("--z", default=",".join(DEFAULT_ZS), help="comma-separated 2-particle bitstrings")
    parser.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()

    q_values = tuple(int(q) for q in parse_csv_arg(args.q))
    z_values = parse_csv_arg(args.z)
    data = enumerate_walks(z_values, q_values, args.beta)
    stats_q_values = tuple(int(q) for q in parse_csv_arg(args.stats_q))
    stats = build_path_statistics(z_values, stats_q_values, args.beta)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "exact_ring_walks.json").write_text(json.dumps(data, indent=2), encoding="utf-8")
    write_text_tables(data, args.out_dir)
    write_path_statistics(stats, args.out_dir)
    write_html_report(data, args.out_dir / "exact_ring_walks.html")
    print(f"wrote {args.out_dir / 'exact_ring_walks.html'}")
    print(f"wrote {args.out_dir / 'path_appearance_statistics.csv'}")


if __name__ == "__main__":
    main()
