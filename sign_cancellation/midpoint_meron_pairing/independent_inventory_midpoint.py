#!/usr/bin/env python3
"""Independent-cyclic multi-inventory midpoint pairing diagnostic."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from html import escape
from pathlib import Path

from cyclic_midpoint_meron_diagnostic import analyze_cyclic, capacity_for
from midpoint_meron_diagnostic import ROOT, Row, build_positive_capacity, counts, doubled_counts, read_path_count_rows, sig_text, write_csv


def rotate_word(word: str, k: int) -> str:
    if not word:
        return word
    k %= len(word)
    return word[k:] + word[:k]


def read_metric(case_dir: Path, filename: str, field: str) -> float:
    path = case_dir / filename
    if not path.exists():
        return 0.0
    with path.open("r", encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle), None)
    return float(row[field]) if row and field in row else 0.0


def build_independent_inventories(row: Row, capacity: dict) -> tuple[list[dict], list[dict], list[dict]]:
    h = row.q // 2
    seen_a = set()
    seen_b = set()
    a_sigs = []
    b_sigs = []
    cuts = []
    for k in range(row.q):
        rotated = rotate_word(row.sq, k)
        p = rotated[:h]
        q_half = rotated[h:]
        sig_a = doubled_counts(p)
        sig_b = doubled_counts(q_half)
        key_a = (row.x0, row.q, sig_a)
        key_b = (row.x0, row.q, sig_b)
        avail_a = capacity.get(key_a, 0.0)
        avail_b = capacity.get(key_b, 0.0)
        cut = {
            "cut": k,
            "rotated": rotated,
            "P": p,
            "Q": q_half,
            "A_sig": sig_a,
            "B_sig": sig_b,
            "A_available": avail_a,
            "B_available": avail_b,
            "same_cut_capacity": capacity_for(-row.signed_weight, avail_a, avail_b, key_a == key_b),
        }
        cuts.append(cut)
        if sig_a not in seen_a:
            seen_a.add(sig_a)
            a_sigs.append({"sig": sig_a, "cut": k, "available": avail_a})
        if sig_b not in seen_b:
            seen_b.add(sig_b)
            b_sigs.append({"sig": sig_b, "cut": k, "available": avail_b})
    return a_sigs, b_sigs, cuts


def same_cut_best(row: Row, cuts: list[dict]) -> dict:
    best = max(
        cuts,
        key=lambda item: (
            item["same_cut_capacity"],
            item["A_available"] + item["B_available"],
            -item["cut"],
            sig_text(item["A_sig"]),
            sig_text(item["B_sig"]),
        ),
    )
    source_mass = -row.signed_weight
    if best["same_cut_capacity"] >= source_mass - 1e-12:
        reason = "paired"
    elif best["A_available"] <= 1e-12 and best["B_available"] <= 1e-12:
        reason = "both_mirror_families_empty"
    elif best["A_available"] <= 1e-12:
        reason = "A_family_empty"
    elif best["B_available"] <= 1e-12:
        reason = "B_family_empty"
    else:
        reason = "capacity_starved"
    return {
        "cut": best["cut"],
        "P": best["P"],
        "Q": best["Q"],
        "A_sig": best["A_sig"],
        "B_sig": best["B_sig"],
        "A_available": best["A_available"],
        "B_available": best["B_available"],
        "capacity": best["same_cut_capacity"],
        "reason": reason,
    }


def oracle_capacity(source_mass: float, a_sigs: list[dict], b_sigs: list[dict]) -> float:
    total_a = sum(item["available"] for item in a_sigs)
    total_b = sum(item["available"] for item in b_sigs)
    return min(source_mass, 2.0 * total_a, 2.0 * total_b)


def inventory_text(items: list[dict], limit: int = 20) -> str:
    parts = []
    for item in items[:limit]:
        parts.append(f"cut={item['cut']} sig={sig_text(item['sig'])} avail={item['available']:.12g}")
    if len(items) > limit:
        parts.append(f"... {len(items) - limit} more")
    return " || ".join(parts)


def consume_independent_inventory(
    source_mass: float,
    a_sigs: list[dict],
    b_sigs: list[dict],
    remaining_positive_mass: dict,
    x0: str,
    q: int,
) -> tuple[float, float, list[dict]]:
    a_sorted = sorted(a_sigs, key=lambda item: (-item["available"], item["cut"], sig_text(item["sig"])))
    b_sorted = sorted(b_sigs, key=lambda item: (-item["available"], item["cut"], sig_text(item["sig"])))
    i = 0
    j = 0
    consumed = 0.0
    records = []
    remaining_source = source_mass

    while remaining_source > 1e-12 and i < len(a_sorted) and j < len(b_sorted):
        a_item = a_sorted[i]
        b_item = b_sorted[j]
        a_key = (x0, q, a_item["sig"])
        b_key = (x0, q, b_item["sig"])
        a_avail = remaining_positive_mass.get(a_key, 0.0)
        b_avail = remaining_positive_mass.get(b_key, 0.0)
        if a_avail <= 1e-12:
            i += 1
            continue
        if b_avail <= 1e-12:
            j += 1
            continue

        same_family = a_key == b_key
        delta = min(remaining_source, a_avail if same_family else 2.0 * a_avail, b_avail if same_family else 2.0 * b_avail)
        if delta <= 1e-12:
            break

        remaining_source -= delta
        consumed += delta
        if same_family:
            remaining_positive_mass[a_key] = max(0.0, a_avail - delta)
            a_left = remaining_positive_mass[a_key]
            b_left = a_left
        else:
            remaining_positive_mass[a_key] = max(0.0, a_avail - 0.5 * delta)
            remaining_positive_mass[b_key] = max(0.0, b_avail - 0.5 * delta)
            a_left = remaining_positive_mass[a_key]
            b_left = remaining_positive_mass[b_key]

        records.append(
            {
                "A_sig": sig_text(a_item["sig"]),
                "B_sig": sig_text(b_item["sig"]),
                "A_cut": a_item["cut"],
                "B_cut": b_item["cut"],
                "delta": delta,
                "same_cut": int(a_item["cut"] == b_item["cut"]),
                "cut_delta": a_item["cut"] - b_item["cut"],
            }
        )
        if a_left <= 1e-12:
            i += 1
        if b_left <= 1e-12:
            j += 1
    return consumed, remaining_source, records


def compact_records(records: list[dict], limit: int = 20) -> str:
    parts = []
    for item in records[:limit]:
        parts.append(
            f"A_cut={item['A_cut']} B_cut={item['B_cut']} dcut={item['cut_delta']} "
            f"A={item['A_sig']} B={item['B_sig']} delta={item['delta']:.12g}"
        )
    if len(records) > limit:
        parts.append(f"... {len(records) - limit} more")
    return " || ".join(parts)


def explicit_word(word: str) -> str:
    return " ".join(f"X{symbol}" for symbol in word)


def remaining_reason(source_mass: float, consumed: float, a_sigs: list[dict], b_sigs: list[dict]) -> str:
    if consumed >= source_mass - 1e-12:
        return "paired"
    total_a = sum(item["available"] for item in a_sigs)
    total_b = sum(item["available"] for item in b_sigs)
    if total_a <= 1e-12 and total_b <= 1e-12:
        return "both_absent_all_cuts"
    if total_a <= 1e-12:
        return "no_A_any_cut"
    if total_b <= 1e-12:
        return "no_B_any_cut"
    return "true_capacity_starvation"


def analyze_independent(rows: list[Row], case_dir: Path, mode: str, order: str, include_debug_rows: bool = True) -> dict:
    total_abs = sum(row.abs_weight for row in rows)
    total_signed = sum(row.signed_weight for row in rows)
    raw_sign = total_signed / total_abs if total_abs else 0.0
    negative_mass = sum(-row.signed_weight for row in rows if row.signed_weight < 0.0)
    base_capacity = build_positive_capacity(rows)
    remaining_capacity = dict(base_capacity)

    prepared = []
    oracle_paired_mass = 0.0
    same_cut_original_paired_mass = 0.0
    reason_resolved = defaultdict(float)
    stats = defaultdict(float)

    for row in (item for item in rows if item.signed_weight < 0.0):
        source_mass = -row.signed_weight
        a_sigs, b_sigs, cuts = build_independent_inventories(row, base_capacity)
        best = same_cut_best(row, cuts)
        oracle_cap = oracle_capacity(source_mass, a_sigs, b_sigs)
        same_cut_original_paired_mass += best["capacity"]
        oracle_paired_mass += oracle_cap
        reason_resolved[best["reason"]] += max(0.0, oracle_cap - best["capacity"])
        stats["unique_A"] += len(a_sigs)
        stats["unique_B"] += len(b_sigs)
        stats["total_A"] += sum(item["available"] for item in a_sigs)
        stats["total_B"] += sum(item["available"] for item in b_sigs)
        stats["rows"] += 1
        nonzero_options = sum(1 for item in a_sigs if item["available"] > 1e-12) + sum(1 for item in b_sigs if item["available"] > 1e-12)
        item = {
            "row": row,
            "source_mass": source_mass,
            "same_cut": best,
            "oracle_capacity": oracle_cap,
            "nonzero_options": nonzero_options,
        }
        if include_debug_rows:
            item["a_sigs"] = a_sigs
            item["b_sigs"] = b_sigs
        prepared.append(item)

    if order == "hardest_first":
        prepared.sort(key=lambda item: (item["oracle_capacity"], item["nonzero_options"], -item["source_mass"], item["row"].q, item["row"].x0, item["row"].sq))
    elif order == "largest_mass_first":
        prepared.sort(key=lambda item: (-item["source_mass"], item["row"].q, item["row"].x0, item["row"].sq))
    else:
        raise ValueError(f"unknown order: {order}")

    greedy_paired_mass = 0.0
    row_rows = []
    improved_rows = []
    unpaired_rows = []
    by_reason = defaultdict(lambda: {"reason": "", "rows": 0, "source_mass": 0.0, "same_cut_residual": 0.0, "oracle_residual": 0.0, "greedy_residual": 0.0})
    by_q = defaultdict(lambda: {
        "q": "",
        "rows": 0,
        "source_mass": 0.0,
        "same_cut_residual": 0.0,
        "oracle_residual": 0.0,
        "greedy_residual": 0.0,
        "paired_mass": 0.0,
        "num_pairs_found": 0,
        "num_unpaired_after_pairing": 0,
    })
    cut_hist = Counter()
    same_cut_used = 0
    independent_cut_used = 0
    remaining_by_reason = defaultdict(float)
    cancellation_records = []

    for item in prepared:
        row = item["row"]
        if include_debug_rows:
            a_sigs = item["a_sigs"]
            b_sigs = item["b_sigs"]
        else:
            a_sigs, b_sigs, _ = build_independent_inventories(row, base_capacity)
        consumed, residual, records = (0.0, item["source_mass"], [])
        if mode == "greedy":
            consumed, residual, records = consume_independent_inventory(
                item["source_mass"], a_sigs, b_sigs, remaining_capacity, row.x0, row.q
            )
        else:
            consumed = item["oracle_capacity"]
            residual = max(0.0, item["source_mass"] - consumed)
        greedy_paired_mass += consumed
        for record in records:
            cut_hist[record["cut_delta"]] += 1
            if record["same_cut"]:
                same_cut_used += 1
            else:
                independent_cut_used += 1
            cancellation_records.append(
                {
                    "q": row.q,
                    "x0": row.x0,
                    "negative_sq": row.sq,
                    "negative_source_mass": item["source_mass"],
                    "A_cut": record["A_cut"],
                    "B_cut": record["B_cut"],
                    "cut_delta": record["cut_delta"],
                    "A_sig": record["A_sig"],
                    "B_sig": record["B_sig"],
                    "canceled_negative_mass": record["delta"],
                    "positive_A_mass_consumed": record["delta"] if record["A_sig"] == record["B_sig"] else 0.5 * record["delta"],
                    "positive_B_mass_consumed": 0.0 if record["A_sig"] == record["B_sig"] else 0.5 * record["delta"],
                    "same_cut": record["same_cut"],
                }
            )

        same_cut_residual = max(0.0, item["source_mass"] - item["same_cut"]["capacity"])
        oracle_residual = max(0.0, item["source_mass"] - item["oracle_capacity"])
        reason = remaining_reason(item["source_mass"], consumed, a_sigs, b_sigs)
        if residual > 1e-12:
            remaining_by_reason[reason] += residual
        if include_debug_rows:
            row_out = {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "source_mass": item["source_mass"],
                "same_cut_capacity": item["same_cut"]["capacity"],
                "same_cut_reason": item["same_cut"]["reason"],
                "oracle_capacity": item["oracle_capacity"],
                "greedy_consumed": consumed,
                "greedy_residual": residual,
                "improvement_over_same_cut": consumed - item["same_cut"]["capacity"],
                "unique_A_signatures": len(a_sigs),
                "unique_B_signatures": len(b_sigs),
                "nonzero_options": item["nonzero_options"],
                "remaining_reason": reason,
                "same_cut": item["same_cut"]["cut"],
                "same_cut_A_sig": sig_text(item["same_cut"]["A_sig"]),
                "same_cut_B_sig": sig_text(item["same_cut"]["B_sig"]),
                "A_inventory": inventory_text(a_sigs),
                "B_inventory": inventory_text(b_sigs),
                "consumption_records": compact_records(records),
            }
            row_rows.append(row_out)
            if row_out["improvement_over_same_cut"] > 1e-12:
                improved_rows.append(row_out)
            if residual > 1e-12:
                unpaired_rows.append(row_out)

        for bucket, key in [(by_reason, reason), (by_q, str(row.q))]:
            agg = bucket[key]
            if "reason" in agg:
                agg["reason"] = key
            if "q" in agg:
                agg["q"] = key
            agg["rows"] += 1
            agg["source_mass"] += item["source_mass"]
            agg["same_cut_residual"] += same_cut_residual
            agg["oracle_residual"] += oracle_residual
            agg["greedy_residual"] += residual
            if bucket is by_q:
                agg["paired_mass"] += consumed
                agg["num_pairs_found"] += len(records) if mode == "greedy" else int(consumed > 1e-12)
                agg["num_unpaired_after_pairing"] += int(residual > 1e-12)

    same_cut_stored_sign = read_metric(case_dir, "cyclic_midpoint_metrics.csv", "cyclic_midpoint_paired_sign")
    same_cut_stored_residual = read_metric(case_dir, "cyclic_midpoint_metrics.csv", "residual_negative_mass")
    oracle_residual_total = max(0.0, negative_mass - oracle_paired_mass)
    greedy_residual_total = max(0.0, negative_mass - greedy_paired_mass)
    oracle_sign = 1.0 - oracle_residual_total / total_abs if total_abs else 0.0
    greedy_sign = 1.0 - greedy_residual_total / total_abs if total_abs else 0.0
    same_cut_original_residual = max(0.0, negative_mass - same_cut_original_paired_mass)

    row_count = stats["rows"] or 1.0
    metrics = {
        "raw_sign": raw_sign,
        "cyclic_same_cut_sign": same_cut_stored_sign,
        "cyclic_same_cut_residual_negative_mass": same_cut_stored_residual,
        "same_cut_original_inventory_oracle_sign": 1.0 - same_cut_original_residual / total_abs if total_abs else 0.0,
        "independent_inventory_oracle_sign": oracle_sign,
        "independent_inventory_greedy_sign": greedy_sign if mode == "greedy" else 0.0,
        "same_cut_original_residual_negative_mass": same_cut_original_residual,
        "independent_oracle_residual_negative_mass": oracle_residual_total,
        "independent_greedy_residual_negative_mass": greedy_residual_total if mode == "greedy" else 0.0,
        "resolved_A_family_empty_mass": reason_resolved["A_family_empty"],
        "resolved_B_family_empty_mass": reason_resolved["B_family_empty"],
        "resolved_both_empty_mass": reason_resolved["both_mirror_families_empty"],
        "resolved_capacity_starved_mass": reason_resolved["capacity_starved"],
        "remaining_no_A_any_cut_mass": remaining_by_reason["no_A_any_cut"],
        "remaining_no_B_any_cut_mass": remaining_by_reason["no_B_any_cut"],
        "remaining_both_absent_all_cuts_mass": remaining_by_reason["both_absent_all_cuts"],
        "remaining_capacity_starved_mass": remaining_by_reason["true_capacity_starvation"],
        "mean_unique_A_signatures": stats["unique_A"] / row_count,
        "mean_unique_B_signatures": stats["unique_B"] / row_count,
        "mean_total_A_inventory": stats["total_A"] / row_count,
        "mean_total_B_inventory": stats["total_B"] / row_count,
        "fraction_same_cut_used": same_cut_used / (same_cut_used + independent_cut_used) if same_cut_used + independent_cut_used else 0.0,
        "fraction_independent_cut_used": independent_cut_used / (same_cut_used + independent_cut_used) if same_cut_used + independent_cut_used else 0.0,
        "histogram_kA_minus_kB": "; ".join(f"{key}:{value}" for key, value in sorted(cut_hist.items())),
        "mode": mode,
        "order": order,
    }

    row_rows.sort(key=lambda row: (-row["source_mass"], row["q"], row["x0"], row["sq"]))
    improved_rows.sort(key=lambda row: (-row["improvement_over_same_cut"], -row["source_mass"], row["q"], row["x0"], row["sq"]))
    unpaired_rows.sort(key=lambda row: (-row["greedy_residual"], row["q"], row["x0"], row["sq"]))
    by_reason_rows = sorted(by_reason.values(), key=lambda row: (-row["greedy_residual"], -row["source_mass"], row["reason"]))
    by_q_rows = sorted(by_q.values(), key=lambda row: (int(row["q"]) if row["q"] else -1))
    positive_members = defaultdict(list)
    for row in rows:
        if row.signed_weight > 0.0:
            key = (row.x0, row.q, counts(row.sq))
            positive_members[key].append(row)
    remaining_positive_rows = []
    remaining_positive_word_rows = []
    for key, original_mass in sorted(base_capacity.items(), key=lambda item: (item[0][1], item[0][0], sig_text(item[0][2]))):
        remaining_mass = remaining_capacity.get(key, 0.0) if mode == "greedy" else original_mass
        consumed_mass = max(0.0, original_mass - remaining_mass)
        if remaining_mass <= 1e-12 and consumed_mass <= 1e-12:
            continue
        x0, q, sig = key
        members = sorted(positive_members.get(key, []), key=lambda item: (-item.signed_weight, item.sq))
        member_text = " || ".join(
            f"{member.sq}:mass={member.signed_weight:.12g}:count={member.count:.12g}"
            for member in members[:50]
        )
        if len(members) > 50:
            member_text += f" || ... {len(members) - 50} more"
        remaining_positive_rows.append(
            {
                "q": q,
                "x0": x0,
                "signature": sig_text(sig),
                "original_positive_mass": original_mass,
                "consumed_positive_mass": consumed_mass,
                "remaining_positive_mass": remaining_mass,
                "member_word_count": len(members),
                "positive_words_in_family": member_text,
            }
        )
        if remaining_mass > 1e-12:
            for member in members:
                family_fraction = member.signed_weight / original_mass if original_mass > 0.0 else 0.0
                estimated_remaining = remaining_mass * family_fraction
                if estimated_remaining <= 1e-12:
                    continue
                remaining_positive_word_rows.append(
                    {
                        "q": q,
                        "x0": x0,
                        "signature": sig_text(sig),
                        "sq": member.sq,
                        "explicit_path": explicit_word(member.sq),
                        "sampled_positive_mass": member.signed_weight,
                        "sampled_count": member.count,
                        "family_remaining_positive_mass": remaining_mass,
                        "estimated_word_remaining_positive_mass": estimated_remaining,
                    }
                )
    cancellation_records.sort(key=lambda row: (row["q"], row["x0"], row["negative_sq"], -row["canceled_negative_mass"]))
    remaining_positive_word_rows.sort(key=lambda row: (row["q"], row["x0"], -row["estimated_word_remaining_positive_mass"], row["sq"]))
    return {
        "metrics": metrics,
        "rows": row_rows,
        "improved_rows": improved_rows,
        "unpaired_rows": unpaired_rows,
        "by_reason": by_reason_rows,
        "by_q": by_q_rows,
        "remaining_positive_rows": remaining_positive_rows,
        "remaining_positive_word_rows": remaining_positive_word_rows,
        "cancellation_records": cancellation_records,
    }


def table(rows: list[dict], fields: list[str], limit: int) -> str:
    body = []
    for row in rows[:limit]:
        body.append("<tr>" + "".join(f"<td><code>{escape(str(row.get(field, '')))}</code></td>" for field in fields) + "</tr>")
    return "<table><thead><tr>" + "".join(f"<th>{escape(field)}</th>" for field in fields) + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"


def write_html(case_dir: Path, result: dict) -> None:
    metrics = result["metrics"]
    cards = "".join(f"<div class='card'><div>{escape(k)}</div><b>{escape(str(v))}</b></div>" for k, v in metrics.items())
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Independent Inventory Midpoint</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Independent-Cyclic Multi-Inventory Midpoint Pairing</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>By Remaining Reason</h2>{table(result['by_reason'], ['reason','rows','source_mass','same_cut_residual','oracle_residual','greedy_residual'], 100)}</div>
<div class="table-wrap"><h2>By q</h2>{table(result['by_q'], ['q','rows','source_mass','same_cut_residual','oracle_residual','greedy_residual'], 100)}</div>
<div class="table-wrap"><h2>Remaining Positive Inventory by q</h2>{table(result['remaining_positive_rows'], ['q','x0','signature','original_positive_mass','consumed_positive_mass','remaining_positive_mass','member_word_count','positive_words_in_family'], 200)}</div>
<div class="table-wrap"><h2>Explicit Surviving Positive Words</h2>{table(result['remaining_positive_word_rows'], ['q','x0','signature','sq','explicit_path','sampled_positive_mass','family_remaining_positive_mass','estimated_word_remaining_positive_mass'], 300)}</div>
<div class="table-wrap"><h2>Greedy Cancellations by q</h2>{table(result['cancellation_records'], ['q','x0','negative_sq','canceled_negative_mass','A_cut','B_cut','A_sig','B_sig','positive_A_mass_consumed','positive_B_mass_consumed'], 300)}</div>
<div class="table-wrap"><h2>Improved Rows</h2>{table(result['improved_rows'], ['x0','q','sq','source_mass','same_cut_capacity','oracle_capacity','greedy_consumed','greedy_residual','improvement_over_same_cut','same_cut_reason','unique_A_signatures','unique_B_signatures','consumption_records'], 100)}</div>
<div class="table-wrap"><h2>Remaining Unpaired Rows</h2>{table(result['unpaired_rows'], ['x0','q','sq','source_mass','same_cut_capacity','oracle_capacity','greedy_consumed','greedy_residual','remaining_reason','A_inventory','B_inventory'], 100)}</div>
</body></html>
"""
    (case_dir / "independent_inventory_midpoint_report.html").write_text(html, encoding="utf-8")


def write_leftover_markdown(case_dir: Path, result: dict) -> None:
    metrics = result["metrics"]
    by_q = {str(row["q"]): row for row in result["by_q"]}
    positives_by_q = defaultdict(list)
    for row in result["remaining_positive_rows"]:
        positives_by_q[str(row["q"])].append(row)
    positive_words_by_q = defaultdict(list)
    for row in result["remaining_positive_word_rows"]:
        positive_words_by_q[str(row["q"])].append(row)
    canceled_by_q = defaultdict(list)
    for row in result["cancellation_records"]:
        canceled_by_q[str(row["q"])].append(row)
    unpaired_by_q = defaultdict(list)
    for row in result["unpaired_rows"]:
        unpaired_by_q[str(row["q"])].append(row)

    lines = [
        "# Greedy Inventory Leftovers by q",
        "",
        "## Method: independent-cyclic greedy inventory meron pairing",
        "",
        "Input rows are sampled PMR-QMC path statistics `(x0, sq, weight)`. Negative signed rows are the source meron rows to cancel.",
        "",
        "For each negative row, all cyclic midpoint cuts of the source word are inspected. For a cut `k`, the rotated word is split as `P_k Q_k`. The left mirror family is `doubled_counts(P_k)` and the right mirror family is `doubled_counts(Q_k)`.",
        "",
        "Unlike same-cut cyclic midpoint pairing, this diagnostic builds independent left and right inventories. It deduplicates all left signatures over all cuts into `A_inventory`, and all right signatures over all cuts into `B_inventory`. A source row can then be canceled through many `(A_i, B_j)` pairings without enumerating all cut pairs.",
        "",
        "Greedy consumption uses state-specific positive inventory families `(x0, q, signature)`. Canceling negative mass `delta` consumes `delta/2` from the selected A family and `delta/2` from the selected B family, or `delta` once if A and B are the same family.",
        "",
        "Rows are processed in `hardest_first` order: smaller oracle capacity first, then fewer nonzero inventory options, then larger source mass. This reduces starvation, but it is still a greedy allocation rather than a global optimizer.",
        "",
        "## How to read the tables",
        "",
        "- `signature` is only operator counts. Example: `1:2 3:2` means two `1` operators and two `3` operators, but does not specify order.",
        "- `Remaining positive families` is exact at the greedy algorithm's allocation level: `(x0, q, signature)`.",
        "- `Explicit surviving positive words` expands each surviving family into sampled exact path words, for example `1133 -> X1 X1 X3 X3`.",
        "- `estimated remaining +` is proportional inside a family. The exact leftover is the family mass; exact per-word consumption is not defined by this family-level greedy algorithm.",
        "- `Remaining unpaired negatives` are negative rows not fully canceled after greedy consumption.",
        "- `Canceled records` show which negative row was canceled and which A/B signature families supplied the positive mass.",
        "",
        "## Headline numbers",
        "",
        f"- raw sign: `{metrics.get('raw_sign', 0.0)}`",
        f"- independent inventory oracle sign: `{metrics.get('independent_inventory_oracle_sign', 0.0)}`",
        f"- independent inventory greedy sign: `{metrics.get('independent_inventory_greedy_sign', 0.0)}`",
        f"- oracle residual negative mass: `{metrics.get('independent_oracle_residual_negative_mass', 0.0)}`",
        f"- greedy residual negative mass: `{metrics.get('independent_greedy_residual_negative_mass', 0.0)}`",
        f"- remaining no-A-any-cut mass: `{metrics.get('remaining_no_A_any_cut_mass', 0.0)}`",
        f"- remaining no-B-any-cut mass: `{metrics.get('remaining_no_B_any_cut_mass', 0.0)}`",
        f"- remaining both-absent-all-cuts mass: `{metrics.get('remaining_both_absent_all_cuts_mass', 0.0)}`",
        f"- remaining capacity-starved mass: `{metrics.get('remaining_capacity_starved_mass', 0.0)}`",
        f"- fraction independent-cut used: `{metrics.get('fraction_independent_cut_used', 0.0)}`",
        "",
        "## q-sector summary",
        "",
        "| q | source negative mass | paired negative mass | remaining negative mass | pairs found | unpaired rows |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for qrow in sorted(result["by_q"], key=lambda row: int(row["q"]) if row["q"] else -1):
        lines.append(
            f"| {qrow.get('q', '')} | {qrow.get('source_mass', 0.0):.12g} | "
            f"{qrow.get('paired_mass', 0.0):.12g} | {qrow.get('greedy_residual', 0.0):.12g} | "
            f"{qrow.get('num_pairs_found', 0)} | {qrow.get('num_unpaired_after_pairing', 0)} |"
        )
    lines += ["", "## Detailed q sections", ""]
    q_values = sorted(
        set(by_q) | set(positives_by_q) | set(positive_words_by_q) | set(canceled_by_q) | set(unpaired_by_q),
        key=lambda value: int(value),
    )
    for q in q_values:
        qrow = by_q.get(q, {})
        lines += [
            f"## q = {q}",
            "",
            f"- source negative mass: {qrow.get('source_mass', 0.0)}",
            f"- paired negative mass: {qrow.get('paired_mass', 0.0)}",
            f"- remaining negative mass: {qrow.get('greedy_residual', 0.0)}",
            f"- pairs found: {qrow.get('num_pairs_found', 0)}",
            "",
            "### Remaining positive families",
            "",
        ]
        positives = sorted(positives_by_q.get(q, []), key=lambda row: (-row["remaining_positive_mass"], row["x0"], row["signature"]))
        if positives:
            lines.append("| x0 | signature | original + | consumed + | remaining + | positive words |")
            lines.append("|---|---|---:|---:|---:|---|")
            for row in positives[:200]:
                lines.append(
                    f"| `{row['x0']}` | `{row['signature']}` | {row['original_positive_mass']:.12g} | "
                    f"{row['consumed_positive_mass']:.12g} | {row['remaining_positive_mass']:.12g} | "
                    f"`{row['positive_words_in_family']}` |"
                )
            if len(positives) > 200:
                lines.append(f"\n_Omitted {len(positives) - 200} smaller remaining positive families._")
        else:
            lines.append("_No remaining positive inventory._")

        lines += ["", "### Remaining unpaired negatives", ""]
        unpaired = sorted(unpaired_by_q.get(q, []), key=lambda row: -row["greedy_residual"])
        if unpaired:
            lines.append("| x0 | sq | source - | paired | remaining - | reason |")
            lines.append("|---|---|---:|---:|---:|---|")
            for row in unpaired[:200]:
                paired = row["source_mass"] - row["greedy_residual"]
                lines.append(
                    f"| `{row['x0']}` | `{row['sq']}` | {row['source_mass']:.12g} | {paired:.12g} | "
                    f"{row['greedy_residual']:.12g} | `{row['remaining_reason']}` |"
                )
            if len(unpaired) > 200:
                lines.append(f"\n_Omitted {len(unpaired) - 200} smaller unpaired negative rows._")
        else:
            lines.append("_No remaining unpaired negative rows._")

        lines += ["", "### Explicit surviving positive words", ""]
        word_rows = sorted(
            positive_words_by_q.get(q, []),
            key=lambda row: (-row["estimated_word_remaining_positive_mass"], row["x0"], row["sq"]),
        )
        if word_rows:
            grouped = defaultdict(list)
            for row in word_rows:
                grouped[row["x0"]].append(row)
            for x0 in sorted(grouped):
                lines.append(f"#### x0 = `{x0}`")
                lines.append("")
                lines.append("| signature | word | explicit path | sampled + | estimated remaining + |")
                lines.append("|---|---|---|---:|---:|")
                for row in grouped[x0][:300]:
                    lines.append(
                        f"| `{row['signature']}` | `{row['sq']}` | `{row['explicit_path']}` | "
                        f"{row['sampled_positive_mass']:.12g} | {row['estimated_word_remaining_positive_mass']:.12g} |"
                    )
                if len(grouped[x0]) > 300:
                    lines.append(f"\n_Omitted {len(grouped[x0]) - 300} smaller explicit positive words for x0={x0}._")
                lines.append("")
        else:
            lines.append("_No explicit surviving positive words._")

        lines += ["", "### Canceled records", ""]
        canceled = sorted(canceled_by_q.get(q, []), key=lambda row: -row["canceled_negative_mass"])
        if canceled:
            lines.append("| x0 | negative sq | canceled - | A cut | B cut | A signature | B signature |")
            lines.append("|---|---|---:|---:|---:|---|---|")
            for row in canceled[:300]:
                lines.append(
                    f"| `{row['x0']}` | `{row['negative_sq']}` | {row['canceled_negative_mass']:.12g} | "
                    f"{row['A_cut']} | {row['B_cut']} | `{row['A_sig']}` | `{row['B_sig']}` |"
                )
            if len(canceled) > 300:
                lines.append(f"\n_Omitted {len(canceled) - 300} smaller cancellation records._")
        else:
            lines.append("_No canceled records._")
        lines.append("")
    (case_dir / "independent_inventory_leftovers_by_q.md").write_text("\n".join(lines), encoding="utf-8")


def run_case(case_dir: Path, max_q: int | None, mode: str, order: str, summary_only: bool = False) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    result = analyze_independent(rows, case_dir, mode, order, include_debug_rows=not summary_only)
    write_csv([result["metrics"]], case_dir / "independent_inventory_midpoint_summary.csv")
    write_csv(result["by_reason"], case_dir / "independent_inventory_midpoint_by_reason.csv")
    write_csv(result["by_q"], case_dir / "independent_inventory_midpoint_by_q.csv")
    if not summary_only:
        write_csv(result["rows"], case_dir / "independent_inventory_midpoint_rows.csv")
        write_csv(result["improved_rows"], case_dir / "independent_inventory_midpoint_improved_rows.csv")
        write_csv(result["unpaired_rows"], case_dir / "independent_inventory_midpoint_unpaired_rows.csv")
        write_csv(result["remaining_positive_rows"], case_dir / "independent_inventory_remaining_positive_by_q.csv")
        write_csv(result["remaining_positive_word_rows"], case_dir / "independent_inventory_surviving_positive_words_by_q.csv")
        write_csv(result["cancellation_records"], case_dir / "independent_inventory_canceled_records_by_q.csv")
        write_leftover_markdown(case_dir, result)
        write_html(case_dir, result)
    return result["metrics"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    parser.add_argument("--max-q", type=int, default=None)
    parser.add_argument("--mode", choices=["oracle", "greedy"], default="oracle")
    parser.add_argument("--order", choices=["hardest_first", "largest_mass_first"], default="hardest_first")
    parser.add_argument("--summary-only", action="store_true")
    args = parser.parse_args()
    case_dir = args.case_dir if args.case_dir.is_absolute() else ROOT / args.case_dir
    metrics = run_case(case_dir, args.max_q, args.mode, args.order, args.summary_only)
    print(case_dir / "independent_inventory_midpoint_report.html")
    for key in [
        "raw_sign",
        "cyclic_same_cut_sign",
        "independent_inventory_oracle_sign",
        "independent_inventory_greedy_sign",
        "independent_oracle_residual_negative_mass",
        "independent_greedy_residual_negative_mass",
    ]:
        print(f"{key}: {metrics[key]}")


if __name__ == "__main__":
    main()
