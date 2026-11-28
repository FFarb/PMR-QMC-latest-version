#!/usr/bin/env python3
"""Merge MPI greedy-stat shards and compute independent midpoint summary.

Input directory must contain greedy_path_counts_rank_*.csv.
Outputs are written into the same directory:
  path_measurement_counts_sorted_by_q.csv
  greedy_stats_merge_summary.txt
  independent_inventory_midpoint_summary.csv
  independent_inventory_midpoint_by_q.csv
  independent_inventory_midpoint_by_reason.csv
  independent_inventory_sign_summary.txt
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_sq(text: str) -> str:
    raw = text.strip()
    if raw.startswith("[") and raw.endswith("]"):
        raw = raw[1:-1]
    return "".join(part for part in raw.replace(",", " ").split())


def counts(word: str) -> tuple[tuple[str, int], ...]:
    c: dict[str, int] = {}
    for ch in word:
        c[ch] = c.get(ch, 0) + 1
    return tuple(sorted(c.items()))


def doubled_counts(word: str) -> tuple[tuple[str, int], ...]:
    return tuple((k, 2 * v) for k, v in counts(word))


def rotate_word(word: str, k: int) -> str:
    if not word:
        return word
    k %= len(word)
    return word[k:] + word[:k]


def capacity_for(source_mass: float, avail_a: float, avail_b: float, same_family: bool) -> float:
    if same_family:
        return min(source_mass, avail_a)
    return min(source_mass, 2.0 * avail_a, 2.0 * avail_b)


def sig_text(sig: tuple[tuple[str, int], ...]) -> str:
    return " ".join(f"{k}:{v}" for k, v in sig) if sig else "empty"


def merge_shards(run_dir: Path, write_merged: bool) -> list[dict]:
    shards = sorted(run_dir.glob("greedy_path_counts_rank_*.csv"))
    if not shards:
        raise FileNotFoundError(f"no greedy_path_counts_rank_*.csv files found in {run_dir}")

    rows: dict[tuple[str, str, str], dict] = {}
    for shard in shards:
        print(f"[merge] reading {shard.name}", flush=True)
        with shard.open("r", encoding="utf-8", newline="") as handle:
            for raw in csv.DictReader(handle):
                sq = parse_sq(raw["sq"])
                key = (raw["q"], raw["x0"], sq)
                row = rows.setdefault(
                    key,
                    {
                        "q": int(raw["q"]),
                        "x0": raw["x0"],
                        "sq": sq,
                        "measurement_count": 0,
                        "first_sample_id": None,
                        "last_sample_id": None,
                        "total_signed_weight": 0.0,
                        "total_abs_weight": 0.0,
                    },
                )
                count = int(raw["measurement_count"])
                first = int(raw["first_sample_id"])
                last = int(raw["last_sample_id"])
                row["measurement_count"] += count
                row["first_sample_id"] = first if row["first_sample_id"] is None else min(row["first_sample_id"], first)
                row["last_sample_id"] = last if row["last_sample_id"] is None else max(row["last_sample_id"], last)
                row["total_signed_weight"] += float(raw["total_signed_weight"])
                row["total_abs_weight"] += float(raw["total_abs_weight"])

    out_rows = list(rows.values())
    out_rows.sort(key=lambda item: (item["q"], item["x0"], item["sq"]))
    if write_merged:
        out_path = run_dir / "path_measurement_counts_sorted_by_q.csv"
        with out_path.open("w", encoding="utf-8", newline="") as handle:
            fields = [
                "q",
                "x0",
                "sq",
                "measurement_count",
                "first_sample_id",
                "last_sample_id",
                "total_signed_weight",
                "mean_signed_weight",
                "total_abs_weight",
                "mean_abs_weight",
            ]
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for row in out_rows:
                count = row["measurement_count"]
                writer.writerow(
                    {
                        **row,
                        "mean_signed_weight": row["total_signed_weight"] / count if count else 0.0,
                        "mean_abs_weight": row["total_abs_weight"] / count if count else 0.0,
                    }
                )
        print(f"[merge] wrote {out_path}", flush=True)
    return out_rows


def build_positive_capacity(rows: list[dict]) -> dict:
    cap = defaultdict(float)
    for row in rows:
        signed = row["total_signed_weight"]
        if signed > 0.0:
            cap[(row["x0"], row["q"], counts(row["sq"]))] += signed
    return cap


def build_inventories(row: dict, capacity: dict) -> tuple[list[dict], list[dict], list[dict]]:
    q = row["q"]
    h = q // 2
    sq = row["sq"]
    seen_a = set()
    seen_b = set()
    a_sigs = []
    b_sigs = []
    cuts = []
    for k in range(q):
        rot = rotate_word(sq, k)
        p = rot[:h]
        qh = rot[h:]
        sig_a = doubled_counts(p)
        sig_b = doubled_counts(qh)
        key_a = (row["x0"], q, sig_a)
        key_b = (row["x0"], q, sig_b)
        avail_a = capacity.get(key_a, 0.0)
        avail_b = capacity.get(key_b, 0.0)
        cuts.append(
            {
                "cut": k,
                "A_sig": sig_a,
                "B_sig": sig_b,
                "A_available": avail_a,
                "B_available": avail_b,
                "same_cut_capacity": capacity_for(-row["total_signed_weight"], avail_a, avail_b, key_a == key_b),
            }
        )
        if sig_a not in seen_a:
            seen_a.add(sig_a)
            a_sigs.append({"sig": sig_a, "cut": k, "available": avail_a})
        if sig_b not in seen_b:
            seen_b.add(sig_b)
            b_sigs.append({"sig": sig_b, "cut": k, "available": avail_b})
    return a_sigs, b_sigs, cuts


def same_cut_best(row: dict, cuts: list[dict]) -> dict:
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
    source_mass = -row["total_signed_weight"]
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
    return {**best, "reason": reason}


def oracle_capacity(source_mass: float, a_sigs: list[dict], b_sigs: list[dict]) -> float:
    return min(source_mass, 2.0 * sum(x["available"] for x in a_sigs), 2.0 * sum(x["available"] for x in b_sigs))


def consume(source_mass: float, a_sigs: list[dict], b_sigs: list[dict], remaining: dict, x0: str, q: int) -> tuple[float, float, Counter]:
    a_sorted = sorted(a_sigs, key=lambda item: (-item["available"], item["cut"], sig_text(item["sig"])))
    b_sorted = sorted(b_sigs, key=lambda item: (-item["available"], item["cut"], sig_text(item["sig"])))
    i = j = 0
    consumed = 0.0
    left = source_mass
    cut_hist = Counter()
    while left > 1e-12 and i < len(a_sorted) and j < len(b_sorted):
        a = a_sorted[i]
        b = b_sorted[j]
        key_a = (x0, q, a["sig"])
        key_b = (x0, q, b["sig"])
        avail_a = remaining.get(key_a, 0.0)
        avail_b = remaining.get(key_b, 0.0)
        if avail_a <= 1e-12:
            i += 1
            continue
        if avail_b <= 1e-12:
            j += 1
            continue
        same = key_a == key_b
        delta = min(left, avail_a if same else 2.0 * avail_a, avail_b if same else 2.0 * avail_b)
        if delta <= 1e-12:
            break
        left -= delta
        consumed += delta
        if same:
            remaining[key_a] = max(0.0, avail_a - delta)
            a_left = b_left = remaining[key_a]
        else:
            remaining[key_a] = max(0.0, avail_a - 0.5 * delta)
            remaining[key_b] = max(0.0, avail_b - 0.5 * delta)
            a_left = remaining[key_a]
            b_left = remaining[key_b]
        cut_hist[a["cut"] - b["cut"]] += 1
        if a_left <= 1e-12:
            i += 1
        if b_left <= 1e-12:
            j += 1
    return consumed, left, cut_hist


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


def write_csv(rows: list[dict], path: Path) -> None:
    fields = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def analyze(rows: list[dict], run_dir: Path) -> None:
    total_abs = sum(row["total_abs_weight"] for row in rows)
    total_signed = sum(row["total_signed_weight"] for row in rows)
    negative_mass = sum(-row["total_signed_weight"] for row in rows if row["total_signed_weight"] < 0.0)
    base_capacity = build_positive_capacity(rows)
    remaining_capacity = dict(base_capacity)
    prepared = []
    same_cut_mass = 0.0
    oracle_mass = 0.0

    for row in rows:
        if row["q"] == 0 or row["q"] % 2 or row["total_signed_weight"] >= 0.0:
            continue
        source_mass = -row["total_signed_weight"]
        a_sigs, b_sigs, cuts = build_inventories(row, base_capacity)
        best = same_cut_best(row, cuts)
        oracle = oracle_capacity(source_mass, a_sigs, b_sigs)
        same_cut_mass += best["same_cut_capacity"]
        oracle_mass += oracle
        nonzero = sum(1 for item in a_sigs if item["available"] > 1e-12) + sum(1 for item in b_sigs if item["available"] > 1e-12)
        prepared.append((oracle, nonzero, -source_mass, row["q"], row["x0"], row["sq"], row, source_mass, best))

    prepared.sort()
    greedy_mass = 0.0
    by_reason = defaultdict(lambda: {"reason": "", "rows": 0, "source_mass": 0.0, "same_cut_residual": 0.0, "oracle_residual": 0.0, "greedy_residual": 0.0})
    by_q = defaultdict(lambda: {"q": "", "rows": 0, "source_mass": 0.0, "same_cut_residual": 0.0, "oracle_residual": 0.0, "greedy_residual": 0.0})
    remaining_by_reason = defaultdict(float)
    cut_hist = Counter()

    for _, _, _, _, _, _, row, source_mass, best in prepared:
        a_sigs, b_sigs, _ = build_inventories(row, base_capacity)
        oracle = oracle_capacity(source_mass, a_sigs, b_sigs)
        consumed, residual, hist = consume(source_mass, a_sigs, b_sigs, remaining_capacity, row["x0"], row["q"])
        greedy_mass += consumed
        cut_hist.update(hist)
        reason = remaining_reason(source_mass, consumed, a_sigs, b_sigs)
        if residual > 1e-12:
            remaining_by_reason[reason] += residual
        for bucket, key in ((by_reason, reason), (by_q, str(row["q"]))):
            item = bucket[key]
            if "reason" in item:
                item["reason"] = key
            if "q" in item:
                item["q"] = key
            item["rows"] += 1
            item["source_mass"] += source_mass
            item["same_cut_residual"] += max(0.0, source_mass - best["same_cut_capacity"])
            item["oracle_residual"] += max(0.0, source_mass - oracle)
            item["greedy_residual"] += residual

    same_cut_residual = max(0.0, negative_mass - same_cut_mass)
    oracle_residual = max(0.0, negative_mass - oracle_mass)
    greedy_residual = max(0.0, negative_mass - greedy_mass)
    metrics = {
        "raw_sign": total_signed / total_abs if total_abs else 0.0,
        "cyclic_same_cut_sign": 1.0 - same_cut_residual / total_abs if total_abs else 0.0,
        "cyclic_same_cut_residual_negative_mass": same_cut_residual,
        "independent_inventory_oracle_sign": 1.0 - oracle_residual / total_abs if total_abs else 0.0,
        "independent_inventory_greedy_sign": 1.0 - greedy_residual / total_abs if total_abs else 0.0,
        "independent_oracle_residual_negative_mass": oracle_residual,
        "independent_greedy_residual_negative_mass": greedy_residual,
        "remaining_no_A_any_cut_mass": remaining_by_reason["no_A_any_cut"],
        "remaining_no_B_any_cut_mass": remaining_by_reason["no_B_any_cut"],
        "remaining_both_absent_all_cuts_mass": remaining_by_reason["both_absent_all_cuts"],
        "remaining_capacity_starved_mass": remaining_by_reason["true_capacity_starvation"],
        "histogram_kA_minus_kB": "; ".join(f"{k}:{v}" for k, v in sorted(cut_hist.items())),
        "mode": "greedy",
        "order": "hardest_first",
    }
    write_csv([metrics], run_dir / "independent_inventory_midpoint_summary.csv")
    write_csv(sorted(by_reason.values(), key=lambda x: (-x["greedy_residual"], x["reason"])), run_dir / "independent_inventory_midpoint_by_reason.csv")
    write_csv(sorted(by_q.values(), key=lambda x: int(x["q"])), run_dir / "independent_inventory_midpoint_by_q.csv")

    with (run_dir / "independent_inventory_sign_summary.txt").open("w", encoding="utf-8") as handle:
        for key, value in metrics.items():
            handle.write(f"{key}: {value}\n")
    with (run_dir / "greedy_stats_merge_summary.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"unique_rows={len(rows)}\n")
        handle.write(f"total_measurements={sum(row['measurement_count'] for row in rows)}\n")
        handle.write(f"raw_sign={metrics['raw_sign']}\n")
        handle.write(f"negative_mass={negative_mass}\n")
    print(run_dir / "independent_inventory_sign_summary.txt")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--write-merged", action="store_true")
    args = parser.parse_args()
    rows = merge_shards(args.run_dir, args.write_merged)
    analyze(rows, args.run_dir)


if __name__ == "__main__":
    main()
