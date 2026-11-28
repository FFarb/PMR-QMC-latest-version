import argparse
import csv
import html
from collections import defaultdict
from pathlib import Path


def parse_sq(text: str) -> tuple[int, ...]:
    raw = text.strip().strip("[]").replace(",", " ")
    if not raw:
        return ()
    return tuple(int(part) for part in raw.split())


def sq_text(seq: tuple[int, ...]) -> str:
    return "[" + ", ".join(str(x) for x in seq) + "]"


def half_mirrors(seq: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    mid = len(seq) // 2
    left = seq[:mid]
    right = seq[mid:]
    return left + tuple(reversed(left)), tuple(reversed(right)) + right


def oddeven_mirrors(seq: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    even = seq[::2]
    odd = seq[1::2]
    return even + tuple(reversed(even)), odd + tuple(reversed(odd))


def load_counts(path: Path) -> list[dict]:
    rows = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            seq = parse_sq(row["sq"])
            rows.append(
                {
                    "q": int(row["q"]),
                    "x0": row["x0"],
                    "sq": seq,
                    "count": float(row["measurement_count"]),
                    "mean_signed": float(row["mean_signed_weight"]) if "mean_signed_weight" in row else None,
                    "mean_abs": float(row["mean_abs_weight"]) if "mean_abs_weight" in row else None,
                }
            )
    return rows


def load_pairing(path: Path) -> dict[str, str]:
    data = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.split(maxsplit=1)
            if len(parts) == 2:
                data[parts[0]] = parts[1].strip()
    return data


def key(row: dict) -> tuple[int, str, tuple[int, ...]]:
    return row["q"], row["x0"], row["sq"]


def sign_label(row: dict) -> str:
    if row["mean_signed"] is None:
        return "zero"
    if row["mean_signed"] < 0:
        return "negative"
    if row["mean_signed"] > 0:
        return "positive"
    return "zero"


def apply_pairing(rows: list[dict], mode: str) -> dict[tuple[int, str, tuple[int, ...]], float]:
    lookup = {key(row): row for row in rows}
    remaining = {key(row): row["count"] for row in rows}
    for row in sorted(rows, key=lambda item: (item["q"], -item["count"], item["x0"], item["sq"])):
        source = key(row)
        if sign_label(row) != "negative" or row["q"] <= 0 or row["q"] % 2:
            continue
        if mode == "combined":
            h1, h2 = half_mirrors(row["sq"])
            k1 = (row["q"], row["x0"], h1)
            k2 = (row["q"], row["x0"], h2)
            if k1 in lookup and k2 in lookup:
                group_count = min(remaining[source], remaining[k1] / 0.5, remaining[k2] / 0.5)
                if group_count > 0:
                    remaining[source] -= group_count
                    remaining[k1] -= 0.5 * group_count
                    remaining[k2] -= 0.5 * group_count
                    continue
            o1, o2 = oddeven_mirrors(row["sq"])
            candidates = [(row["q"], row["x0"], o1), (row["q"], row["x0"], o2)]
            candidates = [candidate for candidate in candidates if candidate in lookup]
            if not candidates:
                continue
            partner = max(candidates, key=lambda candidate: remaining[candidate])
            group_count = min(remaining[source], remaining[partner])
            if group_count > 0:
                remaining[source] -= group_count
                remaining[partner] -= group_count
    return remaining


def write_leftover_csv(rows: list[dict], remaining: dict, path: Path, label: str) -> int:
    fields = ["q", "x0", "sq", "remaining_count", "original_count", "mean_signed_weight", "mean_abs_weight"]
    count = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in sorted(rows, key=lambda item: (item["q"], item["x0"], item["sq"])):
            rem = remaining[key(row)]
            if rem <= 0 or sign_label(row) != label:
                continue
            count += 1
            writer.writerow(
                {
                    "q": row["q"],
                    "x0": row["x0"],
                    "sq": sq_text(row["sq"]),
                    "remaining_count": rem,
                    "original_count": row["count"],
                    "mean_signed_weight": row["mean_signed"],
                    "mean_abs_weight": row["mean_abs"],
                }
            )
    return count


def table_for(rows: list[dict], remaining: dict, label: str, q: int, max_rows: int) -> str:
    selected = [
        (remaining[key(row)], row)
        for row in rows
        if row["q"] == q and remaining[key(row)] > 0 and sign_label(row) == label
    ]
    selected.sort(key=lambda item: (-item[0], item[1]["x0"], item[1]["sq"]))
    total_count = sum(count for count, _ in selected)
    parts = [
        f"<h3>{html.escape(label.title())} q={q}</h3>",
        f"<p>Rows: {len(selected)} | Remaining count: {total_count:g}</p>",
        "<table><thead><tr><th>remaining</th><th>original</th><th>x0</th><th>Sq</th><th>mean signed W</th><th>mean abs W</th></tr></thead><tbody>",
    ]
    for count, row in selected[:max_rows]:
        parts.append(
            "<tr>"
            f"<td>{count:g}</td>"
            f"<td>{row['count']:g}</td>"
            f"<td><code>{html.escape(row['x0'])}</code></td>"
            f"<td><code>{html.escape(sq_text(row['sq']))}</code></td>"
            f"<td>{row['mean_signed']:.12g}</td>"
            f"<td>{row['mean_abs']:.12g}</td>"
            "</tr>"
        )
    parts.append("</tbody></table>")
    if len(selected) > max_rows:
        parts.append(f"<p>Showing first {max_rows} rows by remaining count.</p>")
    return "".join(parts)


def write_html(rows: list[dict], remaining: dict, summary: dict, path: Path, max_rows: int) -> None:
    q_values = sorted({row["q"] for row in rows if remaining[key(row)] > 0})
    style = """
body{font-family:Arial,sans-serif;margin:24px;color:#1f2933;background:#fbfbf8}
h1{font-size:24px} h2{margin-top:28px;border-bottom:1px solid #ccc;padding-bottom:6px}
h3{margin-top:22px} table{border-collapse:collapse;width:100%;font-size:12px;background:white}
th,td{border:1px solid #ddd;padding:6px;vertical-align:top} th{background:#f0f2f4;text-align:left}
code{white-space:pre-wrap}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px}
.card{border:1px solid #ddd;background:white;padding:10px}
"""
    parts = ["<!doctype html><html><head><meta charset='utf-8'><title>Leftover Pairing Report</title>", f"<style>{style}</style></head><body>"]
    parts.append("<h1>Leftover Unpaired Configurations After Combined Pairing</h1>")
    parts.append("<div class='grid'>")
    for item in ["original_signed_over_abs", "paired_signed_over_abs", "accepted_pair_count", "accepted_half_count", "accepted_oddeven_count", "missing_partner_rows", "no_inventory_rows"]:
        parts.append(f"<div class='card'><strong>{html.escape(item)}</strong><br>{html.escape(summary.get(item, ''))}</div>")
    parts.append("</div>")
    for label in ["negative", "positive"]:
        parts.append(f"<h2>{label.title()} Leftovers</h2>")
        for q in q_values:
            if any(row["q"] == q and remaining[key(row)] > 0 and sign_label(row) == label for row in rows):
                parts.append(table_for(rows, remaining, label, q, max_rows))
    parts.append("</body></html>")
    path.write_text("".join(parts), encoding="utf-8")


def load_leftover_csv(path: Path, label: str) -> list[dict]:
    rows = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            rows.append(
                {
                    "q": int(row["q"]),
                    "x0": row["x0"],
                    "sq": parse_sq(row["sq"]),
                    "count": float(row["original_count"]),
                    "remaining": float(row["remaining_count"]),
                    "mean_signed": float(row["mean_signed_weight"]),
                    "mean_abs": float(row["mean_abs_weight"]),
                    "label": label,
                }
            )
    return rows


def write_html_from_leftovers(neg_rows: list[dict], pos_rows: list[dict], summary: dict, path: Path, max_rows: int) -> None:
    all_rows = neg_rows + pos_rows
    q_values = sorted({row["q"] for row in all_rows})
    style = """
body{font-family:Arial,sans-serif;margin:24px;color:#1f2933;background:#fbfbf8}
h1{font-size:24px} h2{margin-top:28px;border-bottom:1px solid #ccc;padding-bottom:6px}
h3{margin-top:22px} table{border-collapse:collapse;width:100%;font-size:12px;background:white}
th,td{border:1px solid #ddd;padding:6px;vertical-align:top} th{background:#f0f2f4;text-align:left}
code{white-space:pre-wrap}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px}
.card{border:1px solid #ddd;background:white;padding:10px}
"""
    parts = ["<!doctype html><html><head><meta charset='utf-8'><title>Leftover Pairing Report</title>", f"<style>{style}</style></head><body>"]
    parts.append("<h1>Leftover Unpaired Configurations After Combined Pairing</h1><div class='grid'>")
    for item in ["original_signed_over_abs", "paired_signed_over_abs", "accepted_pair_count", "accepted_half_count", "accepted_oddeven_count", "missing_partner_rows", "no_inventory_rows"]:
        parts.append(f"<div class='card'><strong>{html.escape(item)}</strong><br>{html.escape(summary.get(item, ''))}</div>")
    parts.append("</div>")
    for label, rows in [("negative", neg_rows), ("positive", pos_rows)]:
        parts.append(f"<h2>{label.title()} Leftovers</h2>")
        for q in q_values:
            selected = [row for row in rows if row["q"] == q]
            if not selected:
                continue
            selected.sort(key=lambda row: (-row["remaining"], row["x0"], row["sq"]))
            total = sum(row["remaining"] for row in selected)
            parts.append(f"<h3>{label.title()} q={q}</h3><p>Rows: {len(selected)} | Remaining count: {total:g}</p>")
            parts.append("<table><thead><tr><th>remaining</th><th>original</th><th>x0</th><th>Sq</th><th>mean signed W</th><th>mean abs W</th></tr></thead><tbody>")
            for row in selected[:max_rows]:
                parts.append(
                    "<tr>"
                    f"<td>{row['remaining']:g}</td><td>{row['count']:g}</td>"
                    f"<td><code>{html.escape(row['x0'])}</code></td>"
                    f"<td><code>{html.escape(sq_text(row['sq']))}</code></td>"
                    f"<td>{row['mean_signed']:.12g}</td><td>{row['mean_abs']:.12g}</td>"
                    "</tr>"
                )
            parts.append("</tbody></table>")
            if len(selected) > max_rows:
                parts.append(f"<p>Showing first {max_rows} rows by remaining count.</p>")
    parts.append("</body></html>")
    path.write_text("".join(parts), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-dir", required=True)
    parser.add_argument("--mode", default="combined")
    parser.add_argument("--max-rows-per-q", type=int, default=200)
    args = parser.parse_args()
    case_dir = Path(args.case_dir)
    neg_from_cpp = case_dir / f"leftover_{args.mode}_negative.csv"
    pos_from_cpp = case_dir / f"leftover_{args.mode}_positive.csv"
    if neg_from_cpp.exists() and pos_from_cpp.exists():
        summary = load_pairing(case_dir / f"sampled_meron_pairing_observables_{args.mode}.txt")
        neg_rows = load_leftover_csv(neg_from_cpp, "negative")
        pos_rows = load_leftover_csv(pos_from_cpp, "positive")
        html_path = case_dir / f"leftover_unpaired_{args.mode}_report.html"
        write_html_from_leftovers(neg_rows, pos_rows, summary, html_path, args.max_rows_per_q)
        print(f"negative_rows={len(neg_rows)}")
        print(f"positive_rows={len(pos_rows)}")
        print(neg_from_cpp)
        print(pos_from_cpp)
        print(html_path)
        return
    rows = load_counts(case_dir / "path_measurement_counts_sorted_by_q.csv")
    remaining = apply_pairing(rows, args.mode)
    summary = load_pairing(case_dir / f"sampled_meron_pairing_observables_{args.mode}.txt")
    neg_csv = case_dir / f"leftover_negative_{args.mode}.csv"
    pos_csv = case_dir / f"leftover_positive_{args.mode}.csv"
    neg_rows = write_leftover_csv(rows, remaining, neg_csv, "negative")
    pos_rows = write_leftover_csv(rows, remaining, pos_csv, "positive")
    html_path = case_dir / f"leftover_unpaired_{args.mode}_report.html"
    write_html(rows, remaining, summary, html_path, args.max_rows_per_q)
    print(f"negative_rows={neg_rows}")
    print(f"positive_rows={pos_rows}")
    print(neg_csv)
    print(pos_csv)
    print(html_path)


if __name__ == "__main__":
    main()
