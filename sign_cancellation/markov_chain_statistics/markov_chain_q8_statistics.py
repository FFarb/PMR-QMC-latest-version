#!/usr/bin/env python3
"""Aggregate q<=8 path statistics from PMR-QMC Markov-chain samples."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_DIR = ROOT / "outputs" / "markov_chain_q8_beta7_100k"


def parse_sq(text: str) -> tuple[int, ...]:
    raw = text.strip()
    if raw.startswith("[") and raw.endswith("]"):
        raw = raw[1:-1]
    raw = raw.replace(",", " ")
    if not raw.strip():
        return ()
    return tuple(int(part) for part in raw.split())


def sq_text(seq: tuple[int, ...]) -> str:
    return "[" + "".join(str(x) for x in seq) + "]"


def sign_label(value: float) -> str:
    if value < 0.0:
        return "negative"
    if value > 0.0:
        return "positive"
    return "zero"


def read_samples(sample_csv: Path, max_q: int) -> list[dict]:
    rows = []
    with sample_csv.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            q = int(row["q"])
            if q > max_q:
                continue
            signed_weight = float(row["signed_weight"])
            rows.append(
                {
                    "sample_id": int(row["sample_id"]),
                    "q": q,
                    "x0": row["x0"],
                    "sq": parse_sq(row["sq"]),
                    "signed_weight": signed_weight,
                    "abs_weight": float(row["abs_weight"]),
                    "sign_label": sign_label(signed_weight),
                }
            )
    return rows


def aggregate_by_path(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[int, tuple[int, ...]], list[dict]] = defaultdict(list)
    for row in rows:
        grouped[(row["q"], row["sq"])].append(row)

    out = []
    for (q, sq), items in grouped.items():
        x0_counts = Counter(row["x0"] for row in items)
        sign_counts = Counter(row["sign_label"] for row in items)
        signed_sum = sum(row["signed_weight"] for row in items)
        abs_sum = sum(row["abs_weight"] for row in items)
        out.append(
            {
                "q": q,
                "sq": sq_text(sq),
                "sample_count": len(items),
                "negative_count": sign_counts["negative"],
                "positive_count": sign_counts["positive"],
                "zero_count": sign_counts["zero"],
                "total_signed_weight": signed_sum,
                "mean_signed_weight": signed_sum / len(items),
                "total_abs_weight": abs_sum,
                "mean_abs_weight": abs_sum / len(items),
                "x0_histogram": " | ".join(f"{x0}:{count}" for x0, count in sorted(x0_counts.items())),
                "first_sample_id": min(row["sample_id"] for row in items),
                "last_sample_id": max(row["sample_id"] for row in items),
            }
        )
    out.sort(key=lambda row: (row["q"], -row["sample_count"], row["sq"]))
    return out


def aggregate_by_q(rows: list[dict], path_rows: list[dict]) -> list[dict]:
    by_q_samples = Counter(row["q"] for row in rows)
    by_q_sign = defaultdict(Counter)
    for row in rows:
        by_q_sign[row["q"]][row["sign_label"]] += 1

    by_q_unique = Counter(row["q"] for row in path_rows)
    q_values = sorted(by_q_samples)
    return [
        {
            "q": q,
            "sample_count": by_q_samples[q],
            "unique_paths": by_q_unique[q],
            "negative_samples": by_q_sign[q]["negative"],
            "positive_samples": by_q_sign[q]["positive"],
            "zero_samples": by_q_sign[q]["zero"],
        }
        for q in q_values
    ]


def write_csv(rows: list[dict], path: Path) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_html(path_rows: list[dict], q_rows: list[dict], path: Path) -> None:
    options = "\n".join(f'<option value="{row["q"]}">q={row["q"]}</option>' for row in q_rows)
    data = {
        "paths": path_rows,
        "summary": q_rows,
    }
    import json

    payload = json.dumps(data, separators=(",", ":"))
    path.write_text(
        f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PMR-QMC Markov Chain q<=8 Path Statistics</title>
<style>
body {{ margin: 0; font-family: Segoe UI, system-ui, sans-serif; background: #f7f8fb; color: #182033; }}
header {{ padding: 18px 24px; background: white; border-bottom: 1px solid #d8dee8; }}
h1 {{ margin: 0 0 12px; font-size: 22px; }}
label {{ display: grid; gap: 4px; width: 120px; font-size: 13px; color: #657084; }}
select {{ padding: 7px 9px; border: 1px solid #d8dee8; border-radius: 6px; background: white; }}
main {{ padding: 18px 24px 28px; }}
.meta {{ margin-bottom: 12px; color: #657084; font-size: 13px; }}
.table-wrap {{ max-height: calc(100vh - 160px); overflow: auto; background: white; border: 1px solid #d8dee8; border-radius: 8px; }}
table {{ width: 100%; border-collapse: collapse; font-family: Consolas, ui-monospace, monospace; font-size: 13px; }}
th, td {{ padding: 5px 8px; border-bottom: 1px solid #edf0f5; text-align: right; white-space: nowrap; }}
th {{ position: sticky; top: 0; background: #fbfcfe; color: #657084; font-family: Segoe UI, system-ui, sans-serif; }}
th:first-child, td:first-child, th:last-child, td:last-child {{ text-align: left; }}
</style>
</head>
<body>
<header>
  <h1>PMR-QMC Markov Chain Path Statistics, q &lt;= 8</h1>
  <label>walk length<select id="q">{options}</select></label>
</header>
<main>
  <div class="meta" id="meta"></div>
  <div class="table-wrap"><table>
    <thead><tr><th>Pauli word</th><th>samples</th><th>neg</th><th>pos</th><th>zero</th><th>mean W</th><th>mean |W|</th><th>x0 histogram</th></tr></thead>
    <tbody id="rows"></tbody>
  </table></div>
</main>
<script>
const DATA = {payload};
const qSel = document.getElementById('q');
function render() {{
  const q = Number(qSel.value);
  const summary = DATA.summary.find(r => r.q === q);
  const rows = DATA.paths.filter(r => r.q === q);
  document.getElementById('meta').textContent = `q=${{q}} samples=${{summary.sample_count}} unique paths=${{summary.unique_paths}} negative=${{summary.negative_samples}} positive=${{summary.positive_samples}} zero=${{summary.zero_samples}}`;
  document.getElementById('rows').innerHTML = rows.map(r => `<tr><td>${{r.sq}}</td><td>${{r.sample_count}}</td><td>${{r.negative_count}}</td><td>${{r.positive_count}}</td><td>${{r.zero_count}}</td><td>${{Number(r.mean_signed_weight).toFixed(12)}}</td><td>${{Number(r.mean_abs_weight).toFixed(12)}}</td><td>${{r.x0_histogram}}</td></tr>`).join('');
}}
qSel.value = DATA.summary.some(r => r.q === 8) ? '8' : String(DATA.summary[DATA.summary.length - 1].q);
qSel.addEventListener('change', render);
render();
</script>
</body>
</html>
""",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, default=DEFAULT_CASE_DIR)
    parser.add_argument("--max-q", type=int, default=8)
    args = parser.parse_args()

    sample_csv = args.case_dir / "experiment_samples.csv"
    if not sample_csv.exists():
        raise SystemExit(f"missing PMR-QMC sample file: {sample_csv}")

    rows = read_samples(sample_csv, args.max_q)
    path_rows = aggregate_by_path(rows)
    q_rows = aggregate_by_q(rows, path_rows)

    write_csv(path_rows, args.case_dir / "markov_chain_path_statistics_q_le_8.csv")
    write_csv(q_rows, args.case_dir / "markov_chain_q_summary_q_le_8.csv")
    write_html(path_rows, q_rows, args.case_dir / "markov_chain_path_statistics_q_le_8.html")
    print(f"read {len(rows)} q<={args.max_q} samples from {sample_csv}")
    print(f"wrote {args.case_dir / 'markov_chain_path_statistics_q_le_8.csv'}")
    print(f"wrote {args.case_dir / 'markov_chain_path_statistics_q_le_8.html'}")


if __name__ == "__main__":
    main()
