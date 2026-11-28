#!/usr/bin/env python3
"""Prime-loop local meron pairing diagnostic for sampled PMR-QMC paths."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from dataclasses import dataclass
from html import escape
from pathlib import Path

from midpoint_meron_diagnostic import ROOT, Row, analyze, counts, read_path_count_rows, sig_text, write_csv

sys.path.append(str(ROOT / "exact_enumeration"))
from exact_ring_walks import walk_weight  # noqa: E402


OP_FLIPS = {
    0: (0, 1),
    1: (1, 2),
    2: (0, 3),
    3: (2, 3),
}


@dataclass
class Loop:
    word: str
    start_index: int
    end_index: int
    states: list[str]
    parent_id: int | None
    depth: int
    is_simple: bool
    is_bad: bool


def apply_op(state: str, op: int) -> str:
    bits = list(state)
    for idx in OP_FLIPS[op]:
        bits[idx] = "0" if bits[idx] == "1" else "1"
    return "".join(bits)


def build_trace(x0: str, sq: str) -> list[str]:
    states = [x0]
    curr = x0
    for ch in sq:
        curr = apply_op(curr, int(ch))
        states.append(curr)
    return states


def trace_text(states: list[str]) -> str:
    return "-".join(f"z{i}={state}" for i, state in enumerate(states))


def is_simple_cycle(states: list[str]) -> bool:
    return len(states) >= 3 and states[0] == states[-1] and len(set(states[:-1])) == len(states) - 1


def local_loop_is_bad(start_state: str, word: str) -> bool:
    if len(word) != 4:
        return False
    weight = walk_weight(start_state, tuple(int(ch) for ch in word), beta=1.0)
    return weight is not None and weight < 0.0


def assign_loop_nesting(loops: list[Loop]) -> None:
    for i, loop in enumerate(loops):
        parent_id = None
        parent_span = None
        for j, candidate in enumerate(loops):
            if i == j:
                continue
            contains = candidate.start_index <= loop.start_index and loop.end_index <= candidate.end_index
            if not contains or (candidate.start_index == loop.start_index and candidate.end_index == loop.end_index):
                continue
            span = candidate.end_index - candidate.start_index
            if parent_span is None or span < parent_span:
                parent_id = j
                parent_span = span
        loop.parent_id = parent_id

    def depth_of(index: int) -> int:
        parent = loops[index].parent_id
        if parent is None:
            return 0
        return 1 + depth_of(parent)

    for i, loop in enumerate(loops):
        loop.depth = depth_of(i)


def factorize_loops(x0: str, sq: str) -> tuple[list[str], list[Loop]]:
    trace = build_trace(x0, sq)
    state_stack = [trace[0]]
    op_stack: list[str] = []
    idx_stack = [0]
    pos = {trace[0]: 0}
    loops: list[Loop] = []

    for t, op in enumerate(sq):
        nxt = trace[t + 1]
        op_stack.append(op)
        state_stack.append(nxt)
        idx_stack.append(t + 1)

        if nxt not in pos:
            pos[nxt] = len(state_stack) - 1
            continue

        j = pos[nxt]
        loop_ops = op_stack[j:]
        loop_states = state_stack[j:]
        start_index = idx_stack[j]
        end_index = idx_stack[-1]
        word = "".join(loop_ops)
        simple = is_simple_cycle(loop_states)
        bad = simple and len(word) == 4 and local_loop_is_bad(loop_states[0], word)
        loops.append(Loop(word, start_index, end_index, list(loop_states), None, 0, simple, bad))

        state_stack = state_stack[: j + 1]
        op_stack = op_stack[:j]
        idx_stack = idx_stack[: j + 1]
        idx_stack[-1] = end_index
        pos = {state: index for index, state in enumerate(state_stack)}

    loops.sort(key=lambda loop: (loop.start_index, loop.end_index))
    assign_loop_nesting(loops)
    return trace, loops


def local_mirrors(loop_word: str) -> tuple[str, str]:
    a, b, c, d = loop_word
    return a + b + b + a, d + c + c + d


def build_positive_inventory(rows: list[Row]) -> tuple[dict[tuple[str, int, str], float], dict[tuple[str, int, tuple], float]]:
    exact: dict[tuple[str, int, str], float] = defaultdict(float)
    family: dict[tuple[str, int, tuple], float] = defaultdict(float)
    for row in rows:
        if row.signed_weight <= 0.0:
            continue
        exact[(row.x0, row.q, row.sq)] += row.signed_weight
        family[(row.x0, row.q, counts(row.sq))] += row.signed_weight
    return exact, family


def available_mass(
    x0: str,
    q: int,
    word: str,
    exact_inventory: dict[tuple[str, int, str], float],
    family_inventory: dict[tuple[str, int, tuple], float],
    allow_family_fallback: bool,
) -> tuple[float, str]:
    exact = exact_inventory.get((x0, q, word), 0.0)
    if exact > 0.0 or not allow_family_fallback:
        return exact, "exact"
    return family_inventory.get((x0, q, counts(word)), 0.0), "family"


def consume_mass(
    x0: str,
    q: int,
    word: str,
    amount: float,
    mode: str,
    exact_inventory: dict[tuple[str, int, str], float],
    family_inventory: dict[tuple[str, int, tuple], float],
) -> None:
    if amount <= 0.0:
        return
    if mode == "exact":
        key = (x0, q, word)
        exact_inventory[key] = max(0.0, exact_inventory.get(key, 0.0) - amount)
        family_key = (x0, q, counts(word))
        family_inventory[family_key] = max(0.0, family_inventory.get(family_key, 0.0) - amount)
    else:
        key = (x0, q, counts(word))
        family_inventory[key] = max(0.0, family_inventory.get(key, 0.0) - amount)


def capacity(source_mass: float, avail_a: float, avail_b: float, same_target: bool) -> float:
    if same_target:
        return min(source_mass, avail_a)
    return min(source_mass, 2.0 * avail_a, 2.0 * avail_b)


def build_bad_loop_choices(
    row: Row,
    bad_loops: list[Loop],
    exact_inventory: dict[tuple[str, int, str], float],
    family_inventory: dict[tuple[str, int, tuple], float],
    allow_family_fallback: bool,
) -> list[dict]:
    source_mass = -row.signed_weight
    choices = []
    for loop in bad_loops:
        mirror_a, mirror_b = local_mirrors(loop.word)
        word_a = row.sq[: loop.start_index] + mirror_a + row.sq[loop.end_index :]
        word_b = row.sq[: loop.start_index] + mirror_b + row.sq[loop.end_index :]
        avail_a, mode_a = available_mass(row.x0, row.q, word_a, exact_inventory, family_inventory, allow_family_fallback)
        avail_b, mode_b = available_mass(row.x0, row.q, word_b, exact_inventory, family_inventory, allow_family_fallback)
        target_a = (mode_a, word_a if mode_a == "exact" else counts(word_a))
        target_b = (mode_b, word_b if mode_b == "exact" else counts(word_b))
        same_target = target_a == target_b
        cap = capacity(source_mass, avail_a, avail_b, same_target)
        choices.append(
            {
                "loop": loop,
                "loop_start": loop.start_index,
                "loop_end": loop.end_index,
                "loop_depth": loop.depth,
                "loop_word": loop.word,
                "mirror_A_loop": mirror_a,
                "mirror_B_loop": mirror_b,
                "mirror_A_word": word_a,
                "mirror_B_word": word_b,
                "available_A": avail_a,
                "available_B": avail_b,
                "lookup_A": mode_a,
                "lookup_B": mode_b,
                "capacity": cap,
                "total_available": avail_a + avail_b,
                "same_target": same_target,
            }
        )
    choices.sort(
        key=lambda item: (
            -item["capacity"],
            -item["total_available"],
            item["loop_depth"],
            item["loop_start"],
            item["mirror_A_word"],
            item["mirror_B_word"],
        )
    )
    return choices


def compact_choices(choices: list[dict]) -> str:
    return " || ".join(
        " ".join(
            [
                f"loop={item['loop_start']}:{item['loop_end']}:{item['loop_word']}",
                f"depth={item['loop_depth']}",
                f"A={item['mirror_A_word']}",
                f"B={item['mirror_B_word']}",
                f"A_avail={item['available_A']:.12g}",
                f"B_avail={item['available_B']:.12g}",
                f"cap={item['capacity']:.12g}",
            ]
        )
        for item in choices
    )


def read_existing_metric(case_dir: Path, key: str) -> float:
    path = case_dir / "midpoint_meron_summary.txt"
    if key.startswith("cyclic"):
        cpath = case_dir / "cyclic_midpoint_metrics.csv"
        if cpath.exists():
            with cpath.open("r", encoding="utf-8", newline="") as handle:
                row = next(csv.DictReader(handle))
            return float(row["cyclic_midpoint_paired_sign"])
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("PAIRED SIGN:"):
                return float(line.split(":", 1)[1].strip())
    return 0.0


def analyze_prime(rows: list[Row], allow_family_fallback: bool) -> dict:
    total_abs = sum(row.abs_weight for row in rows)
    total_signed = sum(row.signed_weight for row in rows)
    raw_sign = total_signed / total_abs if total_abs else 0.0
    negative_mass = sum(-row.signed_weight for row in rows if row.signed_weight < 0.0)
    exact_inventory, family_inventory = build_positive_inventory(rows)

    paired_mass = 0.0
    unpaired_rows = []
    factor_rows = []
    mirror_rows = []
    choice_rows = []
    sign_mismatch_rows = []
    failed_loop_sectors: dict[tuple, dict] = {}
    prepared_rows = []

    for row in (item for item in rows if item.signed_weight < 0.0):
        source_mass = -row.signed_weight
        trace, loops = factorize_loops(row.x0, row.sq)
        bad_loops = [loop for loop in loops if loop.is_bad]
        predicted_sign = -1 if len(bad_loops) % 2 else 1
        actual_sign = -1 if row.signed_weight < 0.0 else 1
        if predicted_sign != actual_sign:
            sign_mismatch_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "trace": trace_text(trace),
                    "actual_sign": actual_sign,
                    "predicted_sign": predicted_sign,
                    "bad_loop_count": len(bad_loops),
                    "bad_loops": " ".join(f"{loop.start_index}:{loop.end_index}:{loop.word}" for loop in bad_loops),
                }
            )

        factorization = "; ".join(
            f"{loop.start_index}:{loop.end_index}:{loop.word}:depth={loop.depth}:parent={loop.parent_id}:simple={int(loop.is_simple)}:bad={int(loop.is_bad)}"
            for loop in loops
        )
        factor_rows.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "negative_mass": source_mass,
                "trace": trace_text(trace),
                "factorization": factorization,
                "number_of_bad_loops": len(bad_loops),
                "bad_loop_positions": " ".join(f"{loop.start_index}:{loop.end_index}" for loop in bad_loops),
                "predicted_sign": predicted_sign,
                "actual_sign": actual_sign,
            }
        )
        initial_choices = build_bad_loop_choices(row, bad_loops, exact_inventory, family_inventory, allow_family_fallback)
        hardness = initial_choices[0]["capacity"] if initial_choices else 0.0
        prepared_rows.append(
            {
                "row": row,
                "source_mass": source_mass,
                "trace": trace,
                "loops": loops,
                "bad_loops": bad_loops,
                "factorization": factorization,
                "initial_hardness": hardness,
            }
        )

    prepared_rows.sort(
        key=lambda item: (
            item["initial_hardness"],
            -item["source_mass"],
            -item["row"].q,
            item["row"].x0,
            item["row"].sq,
        )
    )

    for item in prepared_rows:
        row = item["row"]
        source_mass = item["source_mass"]
        trace = item["trace"]
        bad_loops = item["bad_loops"]
        factorization = item["factorization"]
        choices = build_bad_loop_choices(row, bad_loops, exact_inventory, family_inventory, allow_family_fallback)

        for rank, choice in enumerate(choices, start=1):
            choice_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "source_mass": source_mass,
                    "choice_rank": rank,
                    "loop_start": choice["loop_start"],
                    "loop_end": choice["loop_end"],
                    "loop_depth": choice["loop_depth"],
                    "loop_word": choice["loop_word"],
                    "mirror_A_word": choice["mirror_A_word"],
                    "mirror_B_word": choice["mirror_B_word"],
                    "available_A": choice["available_A"],
                    "available_B": choice["available_B"],
                    "capacity": choice["capacity"],
                    "lookup_A": choice["lookup_A"],
                    "lookup_B": choice["lookup_B"],
                }
            )

        if not choices:
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "trace": trace_text(trace),
                    "factorization": factorization,
                    "bad_loops": "",
                    "mirror_A": "",
                    "mirror_B": "",
                    "available_A": 0.0,
                    "available_B": 0.0,
                    "capacity": 0.0,
                    "residual_mass": source_mass,
                    "reason": "no bad q4 primitive loop",
                    "all_bad_loop_choices": "",
                }
            )
            continue

        choice = choices[0]
        loop = choice["loop"]
        mirror_a = choice["mirror_A_loop"]
        mirror_b = choice["mirror_B_loop"]
        word_a = choice["mirror_A_word"]
        word_b = choice["mirror_B_word"]
        avail_a = choice["available_A"]
        avail_b = choice["available_B"]
        mode_a = choice["lookup_A"]
        mode_b = choice["lookup_B"]
        same_target = choice["same_target"]
        cap = choice["capacity"]
        residual = max(0.0, source_mass - cap)

        mirror_rows.append(
            {
                "x0": row.x0,
                "q": row.q,
                "sq": row.sq,
                "loop_start": loop.start_index,
                "loop_end": loop.end_index,
                "loop_word": loop.word,
                "mirror_A_loop": mirror_a,
                "mirror_B_loop": mirror_b,
                "mirror_A_word": word_a,
                "mirror_B_word": word_b,
                "available_A": avail_a,
                "available_B": avail_b,
                "lookup_A": mode_a,
                "lookup_B": mode_b,
                "capacity": cap,
                "source_mass": source_mass,
                "residual_mass": residual,
                "number_of_bad_loops": len(bad_loops),
                "all_bad_loop_positions": " ".join(f"{item.start_index}:{item.end_index}" for item in bad_loops),
                "chosen_loop_depth": loop.depth,
                "all_bad_loop_choices": compact_choices(choices),
            }
        )

        sector_key = (row.x0, loop.word, mirror_a, mirror_b, mode_a, mode_b)
        sector = failed_loop_sectors.setdefault(
            sector_key,
            {
                "x0": row.x0,
                "loop_word": loop.word,
                "mirror_A_loop": mirror_a,
                "mirror_B_loop": mirror_b,
                "lookup_A": mode_a,
                "lookup_B": mode_b,
                "negative_mass": 0.0,
                "paired_mass": 0.0,
                "residual_mass": 0.0,
                "rows": 0,
            },
        )
        sector["negative_mass"] += source_mass
        sector["paired_mass"] += cap
        sector["residual_mass"] += residual
        sector["rows"] += 1

        if cap > 0.0:
            paired_mass += cap
            if same_target:
                consume_mass(row.x0, row.q, word_a, cap, mode_a, exact_inventory, family_inventory)
            else:
                consume_mass(row.x0, row.q, word_a, 0.5 * cap, mode_a, exact_inventory, family_inventory)
                consume_mass(row.x0, row.q, word_b, 0.5 * cap, mode_b, exact_inventory, family_inventory)

        if residual > 1e-12:
            reason = "missing mirror" if avail_a <= 0.0 or avail_b <= 0.0 else "partial capacity"
            unpaired_rows.append(
                {
                    "x0": row.x0,
                    "q": row.q,
                    "sq": row.sq,
                    "trace": trace_text(trace),
                    "factorization": factorization,
                    "bad_loops": " ".join(f"{item.start_index}:{item.end_index}:{item.word}" for item in bad_loops),
                    "mirror_A": word_a,
                    "mirror_B": word_b,
                    "available_A": avail_a,
                    "available_B": avail_b,
                    "capacity": cap,
                    "residual_mass": residual,
                    "reason": reason,
                    "bad_loop_count": len(bad_loops),
                    "all_bad_loop_choices": compact_choices(choices),
                }
            )

    residual_negative = max(0.0, negative_mass - paired_mass)
    prime_sign = 1.0 - residual_negative / total_abs if total_abs else 0.0
    failed_sectors = list(failed_loop_sectors.values())
    for sector in failed_sectors:
        sector["mismatch_ratio"] = sector["residual_mass"] / sector["negative_mass"] if sector["negative_mass"] else 0.0
    failed_sectors.sort(key=lambda row: (-row["residual_mass"], -row["negative_mass"], row["x0"], row["loop_word"]))
    unpaired_rows.sort(key=lambda row: (-row["residual_mass"], row["q"], row["x0"], row["sq"]))
    factor_rows.sort(key=lambda row: (-row["negative_mass"], row["q"], row["x0"], row["sq"]))
    mirror_rows.sort(key=lambda row: (-row["residual_mass"], row["q"], row["x0"], row["sq"]))
    choice_rows.sort(key=lambda row: (-row["source_mass"], row["q"], row["x0"], row["sq"], row["choice_rank"]))
    sign_mismatch_rows.sort(key=lambda row: (row["q"], row["x0"], row["sq"]))
    sign_prediction_total = len(prepared_rows)
    sign_prediction_accuracy = (
        (sign_prediction_total - len(sign_mismatch_rows)) / sign_prediction_total if sign_prediction_total else 1.0
    )

    return {
        "raw_sign": raw_sign,
        "total_abs": total_abs,
        "negative_mass": negative_mass,
        "paired_mass": paired_mass,
        "paired_fraction": paired_mass / negative_mass if negative_mass else 1.0,
        "remaining_fraction": residual_negative / negative_mass if negative_mass else 0.0,
        "residual_negative_mass": residual_negative,
        "prime_loop_paired_sign": prime_sign,
        "sign_mismatches": len(sign_mismatch_rows),
        "sign_prediction_accuracy": sign_prediction_accuracy,
        "unpaired_rows": unpaired_rows,
        "factor_rows": factor_rows,
        "mirror_rows": mirror_rows,
        "choice_rows": choice_rows,
        "sign_mismatch_rows": sign_mismatch_rows,
        "failed_sectors": failed_sectors,
    }


def output_path(case_dir: Path, stem: str, allow_family_fallback: bool, suffix: str) -> Path:
    mode_suffix = "_family_fallback" if allow_family_fallback else ""
    return case_dir / f"{stem}{mode_suffix}{suffix}"


def write_metrics(case_dir: Path, fixed_sign: float, cyclic_sign: float, result: dict, allow_family_fallback: bool) -> dict:
    row = {
        "case": case_dir.name,
        "raw_sign": result["raw_sign"],
        "midpoint_paired_sign": fixed_sign,
        "cyclic_midpoint_paired_sign": cyclic_sign,
        "prime_loop_paired_sign": result["prime_loop_paired_sign"],
        "paired_negative_fraction": result["paired_fraction"],
        "remaining_negative_fraction": result["remaining_fraction"],
        "residual_negative_mass": result["residual_negative_mass"],
        "sign_mismatches": result["sign_mismatches"],
        "sign_prediction_accuracy": result["sign_prediction_accuracy"],
        "lookup_mode": "exact_then_family_fallback" if allow_family_fallback else "exact_generated_words",
    }
    if result["prime_loop_paired_sign"] >= 0.99 and not allow_family_fallback:
        row["success_condition"] = "prime-loop exact pairing explains most sign cancellations"
    elif result["prime_loop_paired_sign"] >= 0.99:
        row["success_condition"] = "local prime-loop structure is correct, but sampled representative inventory requires family fallback"
    else:
        row["success_condition"] = "remaining sign problem requires higher-order loop interactions or non-4 primitive cycles"
    write_csv([row], output_path(case_dir, "prime_loop_pairing_metrics", allow_family_fallback, ".csv"))
    return row


def html_table(rows: list[dict], fields: list[str], limit: int) -> str:
    body = []
    for row in rows[:limit]:
        body.append("<tr>" + "".join(f"<td><code>{escape(str(row.get(field, '')))}</code></td>" for field in fields) + "</tr>")
    return (
        "<table><thead><tr>"
        + "".join(f"<th>{escape(field)}</th>" for field in fields)
        + "</tr></thead><tbody>"
        + "".join(body)
        + "</tbody></table>"
    )


def write_html(case_dir: Path, metrics: dict, result: dict, allow_family_fallback: bool) -> None:
    cards = "".join(f"<div class='card'><div>{escape(k)}</div><b>{escape(str(v))}</b></div>" for k, v in metrics.items())
    html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Prime-Loop Meron Pairing</title>
<style>
body{{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f7f8fb;color:#172033}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-bottom:18px}}
.card{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px}}
.card div{{color:#657084;font-size:12px}} .card b{{font-size:16px}}
.table-wrap{{background:white;border:1px solid #d8dee8;border-radius:8px;padding:12px;margin:16px 0;overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:12px}} th,td{{border:1px solid #edf0f5;padding:6px 8px;white-space:nowrap;vertical-align:top}} th{{background:#fbfcfe;text-align:left}}
code{{font-family:Consolas,monospace}}
</style></head><body>
<h1>Prime-Loop Local Meron Pairing: {escape(case_dir.name)}</h1>
<div class="grid">{cards}</div>
<div class="table-wrap"><h2>Top Remaining Negative Rows</h2>{html_table(result['unpaired_rows'], ['x0','q','sq','residual_mass','reason','bad_loops','mirror_A','mirror_B','available_A','available_B','capacity','factorization'], 50)}</div>
<div class="table-wrap"><h2>Top Failed Bad-Loop Sectors</h2>{html_table(result['failed_sectors'], ['x0','loop_word','mirror_A_loop','mirror_B_loop','negative_mass','paired_mass','residual_mass','mismatch_ratio','rows','lookup_A','lookup_B'], 50)}</div>
<div class="table-wrap"><h2>Generated Mirrors</h2>{html_table(result['mirror_rows'], ['x0','q','sq','loop_start','loop_end','loop_word','mirror_A_word','mirror_B_word','available_A','available_B','capacity','residual_mass','number_of_bad_loops'], 100)}</div>
<div class="table-wrap"><h2>Bad Loop Choices</h2>{html_table(result['choice_rows'], ['x0','q','sq','choice_rank','loop_start','loop_end','loop_depth','loop_word','mirror_A_word','mirror_B_word','available_A','available_B','capacity','lookup_A','lookup_B'], 200)}</div>
<div class="table-wrap"><h2>Sign Prediction Mismatches</h2>{html_table(result['sign_mismatch_rows'], ['x0','q','sq','actual_sign','predicted_sign','bad_loop_count','bad_loops','trace'], 100)}</div>
</body></html>
"""
    output_path(case_dir, "prime_loop_pairing_report", allow_family_fallback, ".html").write_text(html, encoding="utf-8")


def run_case(case_dir: Path, max_q: int | None, allow_family_fallback: bool) -> dict:
    rows = read_path_count_rows(case_dir, max_q)
    fixed_sign = read_existing_metric(case_dir, "fixed") or analyze(rows)["paired_sign"]
    cyclic_sign = read_existing_metric(case_dir, "cyclic")
    result = analyze_prime(rows, allow_family_fallback)
    metrics = write_metrics(case_dir, fixed_sign, cyclic_sign, result, allow_family_fallback)
    write_csv(result["unpaired_rows"], output_path(case_dir, "prime_loop_unpaired_rows", allow_family_fallback, ".csv"))
    write_csv(result["factor_rows"], output_path(case_dir, "prime_loop_factorizations", allow_family_fallback, ".csv"))
    write_csv(result["failed_sectors"], output_path(case_dir, "prime_loop_failed_loops", allow_family_fallback, ".csv"))
    write_csv(result["mirror_rows"], output_path(case_dir, "prime_loop_generated_mirrors", allow_family_fallback, ".csv"))
    write_csv(result["choice_rows"], output_path(case_dir, "prime_loop_bad_loop_choices", allow_family_fallback, ".csv"))
    write_csv(result["sign_mismatch_rows"], output_path(case_dir, "prime_loop_sign_prediction_mismatches", allow_family_fallback, ".csv"))
    write_html(case_dir, metrics, result, allow_family_fallback)
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", action="append", type=Path, default=[])
    parser.add_argument("--case-glob", default="")
    parser.add_argument("--max-q", type=int, default=None)
    parser.add_argument("--allow-family-fallback", action="store_true")
    args = parser.parse_args()

    case_dirs = list(args.case_dir)
    if args.case_glob:
        case_dirs.extend(sorted((ROOT / "outputs").glob(args.case_glob)))
    if not case_dirs:
        raise SystemExit("provide --case-dir or --case-glob")

    for case_dir in case_dirs:
        case_dir = case_dir if case_dir.is_absolute() else ROOT / case_dir
        metrics = run_case(case_dir, args.max_q, args.allow_family_fallback)
        print(f"CASE: {case_dir.name}")
        for key in [
            "raw_sign",
            "midpoint_paired_sign",
            "cyclic_midpoint_paired_sign",
            "prime_loop_paired_sign",
            "paired_negative_fraction",
            "remaining_negative_fraction",
            "residual_negative_mass",
            "sign_prediction_accuracy",
            "success_condition",
        ]:
            print(f"{key}: {metrics[key]}")


if __name__ == "__main__":
    main()
