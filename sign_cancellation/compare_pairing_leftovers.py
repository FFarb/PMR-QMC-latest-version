import csv
import html
import re
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CASE_DIR = ROOT / "outputs" / "uniform_t_uniform_v_beta2_100k"


def parse_sq(text: str) -> tuple[int, ...]:
    return tuple(int(x) for x in re.findall(r"-?\d+", text))


def sq_text(seq: tuple[int, ...]) -> str:
    return "".join(str(x) for x in seq)


def load_counts() -> tuple[dict, dict]:
    rows = {}
    by_multiset = defaultdict(list)
    with (CASE_DIR / "path_measurement_counts_sorted_by_q.csv").open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            q = int(row["q"])
            x0 = row["x0"]
            sq = parse_sq(row["sq"])
            key = (q, x0, sq)
            count = float(row["measurement_count"])
            rows[key] = count
            counts = tuple(Counter(sq).get(i, 0) for i in range(4))
            by_multiset[(q, x0, counts)].append((sq, count))
    return rows, by_multiset


def load_leftover(prefix: str, sign: str) -> dict:
    path = CASE_DIR / f"{prefix}_{sign}.csv"
    out = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            q = int(row["q"])
            x0 = row["x0"]
            sq = parse_sq(row["sq"])
            out[(q, x0, sq)] = {
                "remaining": float(row["remaining_count"]),
                "original": float(row["original_count"]),
                "weight": float(row["mean_signed_weight"]),
            }
    return out


def fixed_half(seq: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    mid = len(seq) // 2
    left = seq[:mid]
    right = seq[mid:]
    return left + tuple(reversed(left)), tuple(reversed(right)) + right


def path_mirrors_q4(seq: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    paths = build_q4_paths()
    mirrors = fixed_half(seq)
    ops = paths.get(seq)
    if not ops:
        return mirrors
    return apply_ops(mirrors[0], ops), apply_ops(mirrors[1], ops)


def apply_op(seq: tuple[int, ...], op: tuple[str, int]) -> tuple[int, ...]:
    seq = list(seq)
    if op[0] == "shift":
        k = op[1] % len(seq)
        return tuple(seq[k:] + seq[:k])
    i = op[1]
    seq[i], seq[i + 1] = seq[i + 1], seq[i]
    return tuple(seq)


def apply_ops(seq: tuple[int, ...], ops: list[tuple[str, int]]) -> tuple[int, ...]:
    for op in ops:
        seq = apply_op(seq, op)
    return seq


def build_q4_paths() -> dict:
    from collections import deque

    base = (0, 1, 2, 3)
    paths = {base: []}
    queue = deque([base])
    generators = [("shift", 1), ("swap", 0), ("swap", 1), ("swap", 2)]
    while queue:
        current = queue.popleft()
        for op in generators:
            nxt = apply_op(current, op)
            if nxt in paths:
                continue
            paths[nxt] = paths[current] + [op]
            queue.append(nxt)
    return paths


def partition_partner_multisets(seq: tuple[int, ...]) -> list[tuple[int, int, int, int]]:
    total = Counter(seq)
    half = len(seq) // 2
    keys = []
    for a0 in range(total[0] + 1):
        for a1 in range(total[1] + 1):
            for a2 in range(total[2] + 1):
                for a3 in range(total[3] + 1):
                    picked = (a0, a1, a2, a3)
                    if sum(picked) != half:
                        continue
                    for counts in (
                        tuple(2 * x for x in picked),
                        tuple(2 * (total[i] - picked[i]) for i in range(4)),
                    ):
                        if counts not in keys:
                            keys.append(counts)
    return keys


def top_partition_representatives(q: int, x0: str, sq: tuple[int, ...], by_multiset: dict, limit: int = 8) -> list[str]:
    reps = []
    source = sq_text(sq)
    for counts in partition_partner_multisets(sq):
        for candidate, count in by_multiset.get((q, x0, counts), []):
            if candidate == sq:
                continue
            reps.append((candidate, count))
    reps.sort(key=lambda item: (-item[1], sq_text(item[0])))
    seen = set()
    out = []
    for candidate, count in reps:
        text = sq_text(candidate)
        if text == source or text in seen:
            continue
        seen.add(text)
        out.append(f"{text} ({int(count)})")
        if len(out) >= limit:
            break
    return out


def read_summary(name: str) -> dict[str, str]:
    out = {}
    path = CASE_DIR / name
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split(maxsplit=1)
        if len(parts) == 2:
            out[parts[0]] = parts[1]
    return out


def main() -> None:
    counts, by_multiset = load_counts()
    strict_neg = load_leftover("leftover_forward_path", "negative")
    success_neg = load_leftover("leftover_success_partition", "negative")
    strict_pos = load_leftover("leftover_forward_path", "positive")
    success_pos = load_leftover("leftover_success_partition", "positive")

    strict_only_neg = {
        key: value for key, value in strict_neg.items()
        if key not in success_neg or success_neg[key]["remaining"] < value["remaining"]
    }
    rows = []
    for key, value in strict_only_neg.items():
        q, x0, sq = key
        success_remaining = success_neg.get(key, {}).get("remaining", 0.0)
        cleared = value["remaining"] - success_remaining
        path_pair = path_mirrors_q4(sq) if q == 4 else fixed_half(sq)
        fixed_pair = fixed_half(sq)
        rows.append(
            {
                "q": q,
                "x0": x0,
                "sq": sq,
                "strict_remaining": value["remaining"],
                "success_remaining": success_remaining,
                "cleared_by_success": cleared,
                "strict_pair": " / ".join(sq_text(x) for x in path_pair),
                "strict_pair_counts": " / ".join(str(int(counts.get((q, x0, x), 0))) for x in path_pair),
                "fixed_pair": " / ".join(sq_text(x) for x in fixed_pair),
                "fixed_pair_counts": " / ".join(str(int(counts.get((q, x0, x), 0))) for x in fixed_pair),
                "successful_reps": "; ".join(top_partition_representatives(q, x0, sq, by_multiset)),
            }
        )
    rows.sort(key=lambda r: (-r["cleared_by_success"], r["q"], r["x0"], sq_text(r["sq"])))

    csv_path = CASE_DIR / "single_path_vs_successful_missing_negative.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "q",
            "x0",
            "sq",
            "strict_remaining",
            "success_remaining",
            "cleared_by_success",
            "strict_pair",
            "strict_pair_counts",
            "fixed_pair",
            "fixed_pair_counts",
            "successful_reps",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "sq": sq_text(row["sq"])})

    q_summary = defaultdict(lambda: [0, 0.0, 0.0])
    for row in rows:
        q_summary[row["q"]][0] += 1
        q_summary[row["q"]][1] += row["strict_remaining"]
        q_summary[row["q"]][2] += row["cleared_by_success"]

    strict_summary = read_summary("sampled_meron_pairing_observables_forward_path.txt")
    success_summary = read_summary("sampled_meron_pairing_observables_success_partition.txt")

    html_rows = []
    for row in rows[:250]:
        html_rows.append(
            "<tr>"
            f"<td>{row['q']}</td>"
            f"<td>{html.escape(row['x0'])}</td>"
            f"<td>{html.escape(sq_text(row['sq']))}</td>"
            f"<td>{row['strict_remaining']:.6g}</td>"
            f"<td>{row['success_remaining']:.6g}</td>"
            f"<td>{row['cleared_by_success']:.6g}</td>"
            f"<td>{html.escape(row['strict_pair'])}</td>"
            f"<td>{html.escape(row['strict_pair_counts'])}</td>"
            f"<td>{html.escape(row['successful_reps'])}</td>"
            "</tr>"
        )

    q_rows = []
    for q, (n, strict_rem, cleared) in sorted(q_summary.items()):
        q_rows.append(f"<tr><td>{q}</td><td>{n}</td><td>{strict_rem:.6g}</td><td>{cleared:.6g}</td></tr>")

    html_path = CASE_DIR / "single_path_vs_successful_missing_report.html"
    html_path.write_text(
        f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Single Path vs Successful Pairing Missing List</title>
  <style>
    body {{ font-family: Segoe UI, Arial, sans-serif; margin: 28px; color: #1f2937; }}
    h1 {{ margin-bottom: 8px; }}
    .grid {{ display: grid; grid-template-columns: repeat(3, minmax(180px, 1fr)); gap: 12px; margin: 18px 0; }}
    .card {{ border: 1px solid #d1d5db; border-radius: 8px; padding: 14px; background: #f9fafb; }}
    .label {{ color: #6b7280; font-size: 12px; text-transform: uppercase; }}
    .value {{ font-size: 22px; font-weight: 700; margin-top: 6px; }}
    table {{ border-collapse: collapse; width: 100%; font-size: 13px; margin-top: 14px; }}
    th, td {{ border-bottom: 1px solid #e5e7eb; padding: 8px; text-align: left; vertical-align: top; }}
    th {{ background: #f3f4f6; position: sticky; top: 0; }}
    code {{ background: #f3f4f6; padding: 1px 4px; border-radius: 4px; }}
  </style>
</head>
<body>
  <h1>Single-Path Pairing vs Successful Pairing</h1>
  <p>This report lists negative configurations left by the strict single-path rule that the successful partition-family rule removes or reduces.</p>
  <div class="grid">
    <div class="card"><div class="label">Strict sign</div><div class="value">{float(strict_summary['paired_signed_over_abs']):.10f}</div></div>
    <div class="card"><div class="label">Successful sign</div><div class="value">{float(success_summary['paired_signed_over_abs']):.10f}</div></div>
    <div class="card"><div class="label">Missing negative rows</div><div class="value">{len(rows)}</div></div>
  </div>
  <h2>Missing Mass by q</h2>
  <table><thead><tr><th>q</th><th>rows</th><th>strict remaining</th><th>cleared by successful</th></tr></thead><tbody>{''.join(q_rows)}</tbody></table>
  <h2>Exact Missing Negative Configurations</h2>
  <p>Showing top 250 by count cleared by successful pairing. Full CSV: <code>{csv_path.name}</code>.</p>
  <table>
    <thead><tr><th>q</th><th>x0</th><th>sq</th><th>strict rem</th><th>success rem</th><th>cleared</th><th>strict pair</th><th>strict pair counts</th><th>successful available reps</th></tr></thead>
    <tbody>{''.join(html_rows)}</tbody>
  </table>
</body>
</html>
""",
        encoding="utf-8",
    )

    md_path = ROOT / "single_path_vs_successful_pairing_problem.md"
    top = rows[:20]
    md_lines = [
        "# Single Path vs Successful Pairing Problem",
        "",
        "## Result Gap",
        "",
        f"- strict single-path sign: `{strict_summary['paired_signed_over_abs']}`",
        f"- successful partition-family sign: `{success_summary['paired_signed_over_abs']}`",
        f"- negative rows left by strict but reduced/removed by successful: `{len(rows)}`",
        "",
        "## Missing Mass By q",
        "",
        "| q | rows | strict remaining | cleared by successful |",
        "|---:|---:|---:|---:|",
    ]
    for q, (n, strict_rem, cleared) in sorted(q_summary.items()):
        md_lines.append(f"| {q} | {n} | {strict_rem:.6g} | {cleared:.6g} |")
    md_lines.extend([
        "",
        "## Top Exact Missing Configurations",
        "",
        "| q | x0 | sq | strict remaining | success remaining | strict pair | strict pair counts | successful available reps |",
        "|---:|---|---|---:|---:|---|---|---|",
    ])
    for row in top:
        md_lines.append(
            f"| {row['q']} | {row['x0']} | `{sq_text(row['sq'])}` | {row['strict_remaining']:.6g} | "
            f"{row['success_remaining']:.6g} | `{row['strict_pair']}` | `{row['strict_pair_counts']}` | "
            f"{html.escape(row['successful_reps'])} |"
        )
    md_lines.extend([
        "",
        "## Interpretation",
        "",
        "The strict rule usually fails because it commits to one or two ordered representatives. The successful rule clears the same source configurations when another sampled representative of the same cancellation family is available.",
        "",
        "This shows what is missing from the single-path rule: not a factorial search, but a small deterministic way to choose the right representative when the transported ordered mirror is absent or exhausted.",
    ])
    md_path.write_text("\n".join(md_lines), encoding="utf-8")

    print(csv_path)
    print(html_path)
    print(md_path)


if __name__ == "__main__":
    main()
