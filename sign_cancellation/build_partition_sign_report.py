import csv
import html
import math
import re
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parent
OUTPUTS = ROOT / "outputs"
REPORTS = ROOT / "reports"
ANALYZER = ROOT / "sampled_meron_pairing_observables_v11.exe"

CASES = [
    (2, "100k", 100_000),
    (2, "500k", 500_000),
    (2, "1m", 1_000_000),
    (2, "2m", 2_000_000),
    (3, "100k", 100_000),
    (3, "500k", 500_000),
    (3, "1m", 1_000_000),
    (3, "2m", 2_000_000),
    (4, "100k", 100_000),
    (4, "500k", 500_000),
    (4, "1m", 1_000_000),
    (4, "2m", 2_000_000),
    (5, "100k", 100_000),
    (5, "500k", 500_000),
    (5, "1m", 1_000_000),
    (5, "2m", 2_000_000),
]


def parse_key_values(path: Path) -> dict[str, str]:
    out = {}
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split(maxsplit=1)
        if len(parts) == 2:
            out[parts[0]] = parts[1]
    return out


def parse_raw(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    raw = path.read_text(encoding="utf-8", errors="replace")
    patterns = {
        "mean_sample_sign": r"mean\(sgn\(W\)\)\s*=\s*([-+0-9.eE]+)",
        "mean_q": r"mean\(q\)\s*=\s*([-+0-9.eE]+)",
        "max_q": r"max\(q\)\s*=\s*([-+0-9.eE]+)",
        "wall_time_sec": r"wall-clock cpu time\s*=\s*([-+0-9.eE]+)",
    }
    return {key: (m.group(1) if (m := re.search(pattern, raw)) else "") for key, pattern in patterns.items()}


def run_pairing(case_dir: Path, beta: int) -> dict[str, str]:
    counts = case_dir / "path_measurement_counts_sorted_by_q.csv"
    summary = case_dir / "sampled_meron_pairing_observables_partition_single.txt"
    prefix = case_dir / "leftover_partition_single"
    if not counts.exists():
        raise FileNotFoundError(counts)
    subprocess.run(
        [
            str(ANALYZER),
            str(counts),
            str(beta),
            str(summary),
            "partition_single",
            str(prefix),
        ],
        cwd=ROOT,
        check=True,
    )
    return parse_key_values(summary)


def fmt(value: float, digits: int = 6) -> str:
    if not math.isfinite(value):
        return ""
    if abs(value) >= 1000:
        return f"{value:,.0f}"
    return f"{value:.{digits}g}"


def svg_polyline(points: list[tuple[float, float]], color: str, width: int = 3) -> str:
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    return f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"/>'


def build_chart(rows: list[dict[str, object]], field: str, title: str, colors: dict[str, str]) -> str:
    width, height = 920, 360
    left, right, top, bottom = 72, 26, 34, 54
    betas = [2, 3, 4, 5]
    samples = ["100k", "500k", "1m", "2m"]
    values = [float(r[field]) for r in rows if r.get(field) not in ("", None)]
    ymin = min(values + [0.0])
    ymax = max(values + [1.0])
    if field.endswith("sign"):
        ymin = max(0.0, ymin - 0.04)
        ymax = min(1.02, max(1.0, ymax + 0.01))
    span = max(1e-12, ymax - ymin)

    def x_for(beta: int) -> float:
        return left + (beta - 2) * (width - left - right) / 3

    def y_for(value: float) -> float:
        return top + (ymax - value) * (height - top - bottom) / span

    grid = []
    for beta in betas:
        x = x_for(beta)
        grid.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{height-bottom}" class="grid"/>')
        grid.append(f'<text x="{x:.2f}" y="{height-18}" text-anchor="middle" class="axis">beta {beta}</text>')
    for frac in [0, 0.25, 0.5, 0.75, 1.0]:
        value = ymin + frac * span
        y = y_for(value)
        grid.append(f'<line x1="{left}" y1="{y:.2f}" x2="{width-right}" y2="{y:.2f}" class="grid"/>')
        grid.append(f'<text x="{left-12}" y="{y+4:.2f}" text-anchor="end" class="axis">{fmt(value, 4)}</text>')

    lines = []
    dots = []
    for sample in samples:
        sample_rows = sorted([r for r in rows if r["sample_label"] == sample], key=lambda r: r["beta"])
        points = [(x_for(int(r["beta"])), y_for(float(r[field]))) for r in sample_rows]
        if len(points) >= 2:
            lines.append(svg_polyline(points, colors[sample]))
        for r, (x, y) in zip(sample_rows, points):
            label = f'beta {r["beta"]}, {sample}: {fmt(float(r[field]), 8)}'
            dots.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="{colors[sample]}"><title>{html.escape(label)}</title></circle>')

    legend = []
    lx = left
    for sample in samples:
        legend.append(f'<circle cx="{lx}" cy="18" r="5" fill="{colors[sample]}"/>')
        legend.append(f'<text x="{lx+10}" y="22" class="legend">{sample}</text>')
        lx += 92

    return f"""
    <section class="panel">
      <h2>{html.escape(title)}</h2>
      <svg viewBox="0 0 {width} {height}" role="img" aria-label="{html.escape(title)}">
        {''.join(grid)}
        {''.join(lines)}
        {''.join(dots)}
        {''.join(legend)}
      </svg>
    </section>
    """


def build_html(rows: list[dict[str, object]], out_path: Path) -> None:
    colors = {"100k": "#4f46e5", "500k": "#0891b2", "1m": "#16a34a", "2m": "#dc2626"}
    best = max(rows, key=lambda r: float(r["paired_sign"]))
    worst_original = min(rows, key=lambda r: float(r["original_sign"]))
    median_gain = sorted(float(r["sign_gain"]) for r in rows)[len(rows) // 2]
    table_rows = []
    for r in sorted(rows, key=lambda item: (int(item["beta"]), int(item["samples"]))):
        table_rows.append(
            "<tr>"
            f"<td>{r['beta']}</td>"
            f"<td>{r['sample_label']}</td>"
            f"<td>{fmt(float(r['mean_q']), 5)}</td>"
            f"<td>{fmt(float(r['original_sign']), 8)}</td>"
            f"<td>{fmt(float(r['paired_sign']), 10)}</td>"
            f"<td>{fmt(float(r['sign_gain']), 5)}</td>"
            f"<td>{int(r['accepted_pair_count']):,}</td>"
            f"<td>{int(r['missing_partner_rows']):,}</td>"
            f"<td>{int(r['no_inventory_rows']):,}</td>"
            "</tr>"
        )

    html_text = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>Partition Mirroring Sign Mitigation Report</title>
  <style>
    :root {{
      color-scheme: light;
      --ink: #162033;
      --muted: #617085;
      --line: #d9e0ea;
      --panel: #ffffff;
      --bg: #f5f7fb;
      --accent: #0f766e;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      font-family: Inter, Segoe UI, Arial, sans-serif;
      background: var(--bg);
      color: var(--ink);
    }}
    header {{
      padding: 34px 40px 24px;
      background: #ffffff;
      border-bottom: 1px solid var(--line);
    }}
    h1 {{ margin: 0 0 8px; font-size: 30px; letter-spacing: 0; }}
    h2 {{ margin: 0 0 16px; font-size: 18px; }}
    p {{ margin: 0; color: var(--muted); line-height: 1.45; max-width: 980px; }}
    main {{ padding: 24px 40px 44px; }}
    .cards {{
      display: grid;
      grid-template-columns: repeat(4, minmax(160px, 1fr));
      gap: 12px;
      margin-bottom: 18px;
    }}
    .card, .panel {{
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 8px;
      box-shadow: 0 1px 2px rgba(21, 32, 51, 0.04);
    }}
    .card {{ padding: 16px; }}
    .label {{ color: var(--muted); font-size: 12px; text-transform: uppercase; letter-spacing: .06em; }}
    .value {{ margin-top: 8px; font-size: 24px; font-weight: 700; }}
    .panel {{ padding: 18px; margin-top: 16px; overflow: hidden; }}
    svg {{ width: 100%; height: auto; display: block; }}
    .grid {{ stroke: var(--line); stroke-width: 1; }}
    .axis, .legend {{ fill: var(--muted); font-size: 13px; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
    th, td {{ padding: 9px 10px; border-bottom: 1px solid var(--line); text-align: right; white-space: nowrap; }}
    th:first-child, td:first-child, th:nth-child(2), td:nth-child(2) {{ text-align: left; }}
    th {{ color: var(--muted); font-weight: 600; background: #f9fbfe; }}
    .note {{ margin-top: 10px; font-size: 13px; color: var(--muted); }}
    @media (max-width: 820px) {{
      header, main {{ padding-left: 18px; padding-right: 18px; }}
      .cards {{ grid-template-columns: repeat(2, minmax(140px, 1fr)); }}
      .table-wrap {{ overflow-x: auto; }}
    }}
  </style>
</head>
<body>
  <header>
    <h1>Partition Mirroring Sign Mitigation</h1>
    <p>Uniform t and uniform v, target particle sector 2. The report compares the raw sampled sign against the partition mirroring grouped sign for beta 2 through beta 5 over a multi-sample array.</p>
  </header>
  <main>
    <section class="cards">
      <div class="card"><div class="label">beta range</div><div class="value">2-5</div></div>
      <div class="card"><div class="label">sample array</div><div class="value">100k-2m</div></div>
      <div class="card"><div class="label">worst raw sign</div><div class="value">{fmt(float(worst_original['original_sign']), 5)}</div></div>
      <div class="card"><div class="label">median gain</div><div class="value">{fmt(median_gain, 4)}x</div></div>
    </section>
    {build_chart(rows, "original_sign", "Raw Average Sign", colors)}
    {build_chart(rows, "paired_sign", "Partition Mirroring Average Sign", colors)}
    <section class="panel">
      <h2>Numerical Table</h2>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Beta</th><th>Samples</th><th>Mean q</th><th>Raw sign</th><th>Mirrored sign</th><th>Gain</th><th>Accepted pairs</th><th>Missing rows</th><th>No inventory rows</th>
            </tr>
          </thead>
          <tbody>{''.join(table_rows)}</tbody>
        </table>
      </div>
      <p class="note">Best grouped sign observed: beta {best['beta']} at {best['sample_label']} samples gives {fmt(float(best['paired_sign']), 10)}. Observables H, Hdiag, and Hoffdiag are unchanged by construction in this table-level regrouping.</p>
    </section>
  </main>
</body>
</html>
"""
    out_path.write_text(html_text, encoding="utf-8")


def main() -> None:
    REPORTS.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    for beta, sample_label, samples in CASES:
        label = f"uniform_t_uniform_v_beta{beta}_{sample_label}"
        case_dir = OUTPUTS / label
        if not case_dir.exists():
            raise FileNotFoundError(case_dir)
        pairing = run_pairing(case_dir, beta)
        raw = parse_raw(case_dir / "raw_output.txt")
        original = float(pairing["original_signed_over_abs"])
        paired = float(pairing["paired_signed_over_abs"])
        rows.append(
            {
                "label": label,
                "beta": beta,
                "sample_label": sample_label,
                "samples": samples,
                "mean_q": float(raw.get("mean_q") or "nan"),
                "original_sign": original,
                "paired_sign": paired,
                "sign_gain": paired / original if original else math.inf,
                "accepted_pair_count": int(float(pairing["accepted_pair_count"])),
                "missing_partner_rows": int(float(pairing["missing_partner_rows"])),
                "no_inventory_rows": int(float(pairing["no_inventory_rows"])),
            }
        )

    csv_path = REPORTS / "partition_single_beta_sample_array.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "label",
            "beta",
            "sample_label",
            "samples",
            "mean_q",
            "original_sign",
            "paired_sign",
            "sign_gain",
            "accepted_pair_count",
            "missing_partner_rows",
            "no_inventory_rows",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    html_path = REPORTS / "partition_single_beta_sample_array_report.html"
    build_html(rows, html_path)
    print(csv_path)
    print(html_path)


if __name__ == "__main__":
    main()
