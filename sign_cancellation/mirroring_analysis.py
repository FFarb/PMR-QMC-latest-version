import argparse
import csv
import itertools
import json
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEFAULT_CASE_DIR = ROOT / "outputs" / "uniform_t_uniform_v_beta5_1m"
DEFAULT_ZERO_REL_TOL = 1e-12
DEFAULT_ZERO_ABS_TOL = 1e-9


@dataclass
class PathRow:
    q: int
    x0: str
    sq: tuple[int, ...]
    count: float
    first_sample_id: int
    last_sample_id: int
    total_signed: float
    total_abs: float
    mean_signed: float
    mean_abs: float
    mean_wrap: float


def parse_sq(text: str) -> tuple[int, ...]:
    raw = text.strip()
    if raw == "[]":
        return ()
    raw = raw.strip("[]").replace(",", " ").strip()
    if not raw:
        return ()
    return tuple(int(part) for part in raw.split())


def sq_text(seq: tuple[int, ...]) -> str:
    return "[" + ", ".join(str(x) for x in seq) + "]"


def mirror_sequences(seq: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    mid = len(seq) // 2
    left = seq[:mid]
    right = seq[mid:]
    return left + tuple(reversed(left)), tuple(reversed(right)) + right


def unique_sequences(seqs: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    seen: set[tuple[int, ...]] = set()
    result: list[tuple[int, ...]] = []
    for seq in seqs:
        if seq in seen:
            continue
        seen.add(seq)
        result.append(seq)
    return result


def mirror_sequence_options(seq: tuple[int, ...], allow_oriented_fallback: bool) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    mid = len(seq) // 2
    left = seq[:mid]
    right = seq[mid:]
    left_primary = left + tuple(reversed(left))
    right_primary = tuple(reversed(right)) + right
    if not allow_oriented_fallback:
        return [left_primary], [right_primary]
    return (
        unique_sequences([left_primary, tuple(reversed(left)) + left]),
        unique_sequences([right_primary, right + tuple(reversed(right))]),
    )


def load_rows(path: Path) -> tuple[list[PathRow], dict[tuple[int, str, tuple[int, ...]], PathRow]]:
    rows: list[PathRow] = []
    lookup: dict[tuple[int, str, tuple[int, ...]], PathRow] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            item = PathRow(
                q=int(row["q"]),
                x0=row["x0"],
                sq=parse_sq(row["sq"]),
                count=float(row["measurement_count"]),
                first_sample_id=int(row["first_sample_id"]),
                last_sample_id=int(row["last_sample_id"]),
                total_signed=float(row["total_signed_weight"]),
                total_abs=float(row["total_abs_weight"]),
                mean_signed=float(row["mean_signed_weight"]),
                mean_abs=float(row["mean_abs_weight"]),
                mean_wrap=float(row["mean_wrap_bond_uses"]),
            )
            key = (item.q, item.x0, item.sq)
            rows.append(item)
            lookup[key] = item
    return rows, lookup


def signed_over_abs(signed: float, abs_weight: float) -> float:
    return signed / abs_weight if abs_weight else 0.0


def compensated_sum(values: list[float]) -> float:
    total = 0.0
    correction = 0.0
    for value in values:
        y = value - correction
        t = total + y
        correction = (t - total) - y
        total = t
    return total


def zero_if_cancellation_residual(value: float, scale: float, rel_tol: float, abs_tol: float) -> tuple[float, bool]:
    threshold = max(abs_tol, rel_tol * scale)
    if abs(value) <= threshold:
        return 0.0, value != 0.0
    return value, False


def select_partner_pair(
    source_key: tuple[int, str, tuple[int, ...]],
    left_options: list[tuple[int, ...]],
    right_options: list[tuple[int, ...]],
    lookup: dict[tuple[int, str, tuple[int, ...]], PathRow],
    remaining_count: dict[tuple[int, str, tuple[int, ...]], float],
) -> tuple[
    tuple[int, str, tuple[int, ...]] | None,
    tuple[int, str, tuple[int, ...]] | None,
    float,
    int,
]:
    q, x0, _ = source_key
    best_left = None
    best_right = None
    best_count = 0.0
    available_pairs = 0
    for left_seq, right_seq in itertools.product(left_options, right_options):
        left_key = (q, x0, left_seq)
        right_key = (q, x0, right_seq)
        if left_key == source_key or right_key == source_key:
            continue
        if left_key not in lookup or right_key not in lookup:
            continue
        needed: dict[tuple[int, str, tuple[int, ...]], float] = {source_key: 1.0, left_key: 0.5}
        needed[right_key] = needed.get(right_key, 0.0) + 0.5
        group_count = min(remaining_count[key] / units for key, units in needed.items())
        available_pairs += 1
        if group_count > best_count:
            best_left = left_key
            best_right = right_key
            best_count = group_count
    return best_left, best_right, best_count, available_pairs


def mirror_availability_summary(
    row: PathRow,
    lookup: dict[tuple[int, str, tuple[int, ...]], PathRow],
    remaining_count: dict[tuple[int, str, tuple[int, ...]], float],
    allow_oriented_fallback: bool,
) -> dict:
    left_options, right_options = mirror_sequence_options(row.sq, allow_oriented_fallback)
    left_rows = []
    right_rows = []
    for seq in left_options:
        key = (row.q, row.x0, seq)
        item = lookup.get(key)
        left_rows.append((seq, item, remaining_count.get(key, 0.0)))
    for seq in right_options:
        key = (row.q, row.x0, seq)
        item = lookup.get(key)
        right_rows.append((seq, item, remaining_count.get(key, 0.0)))
    left_present = sum(1 for _, item, _ in left_rows if item is not None)
    right_present = sum(1 for _, item, _ in right_rows if item is not None)
    left_remaining = sum(rem for _, item, rem in left_rows if item is not None)
    right_remaining = sum(rem for _, item, rem in right_rows if item is not None)
    return {
        "left_options": " | ".join(sq_text(seq) for seq, _, _ in left_rows),
        "right_options": " | ".join(sq_text(seq) for seq, _, _ in right_rows),
        "left_present_options": left_present,
        "right_present_options": right_present,
        "left_remaining_count": left_remaining,
        "right_remaining_count": right_remaining,
        "has_complete_pair": int(left_present > 0 and right_present > 0),
        "has_remaining_complete_pair": int(left_remaining > 0 and right_remaining > 0),
    }


def write_leftover_tables(
    case_dir: Path,
    rows: list[PathRow],
    lookup: dict[tuple[int, str, tuple[int, ...]], PathRow],
    remaining_count: dict[tuple[int, str, tuple[int, ...]], float],
    allow_oriented_fallback: bool,
) -> dict:
    suffix = "oriented_fallback" if allow_oriented_fallback else "tolerant"
    fields = [
        "q",
        "x0",
        "sq",
        "remaining_count",
        "original_count",
        "mean_signed_weight",
        "mean_abs_weight",
        "remaining_signed_weight",
        "remaining_abs_weight",
        "mean_wrap_bond_uses",
        "left_options",
        "right_options",
        "left_present_options",
        "right_present_options",
        "left_remaining_count",
        "right_remaining_count",
        "has_complete_pair",
        "has_remaining_complete_pair",
    ]
    outputs = {
        "negative": case_dir / f"leftover_negative_unpaired_{suffix}.csv",
        "positive": case_dir / f"leftover_positive_unpaired_{suffix}.csv",
    }
    counts = {"negative_rows": 0, "positive_rows": 0, "negative_count": 0.0, "positive_count": 0.0}
    handles = {name: path.open("w", encoding="utf-8", newline="") for name, path in outputs.items()}
    try:
        writers = {name: csv.DictWriter(handle, fieldnames=fields) for name, handle in handles.items()}
        for writer in writers.values():
            writer.writeheader()
        for row in sorted(rows, key=lambda item: (item.q, item.x0, item.sq)):
            key = (row.q, row.x0, row.sq)
            count = remaining_count.get(key, 0.0)
            if count <= 0:
                continue
            if row.mean_signed < 0:
                bucket = "negative"
                counts["negative_rows"] += 1
                counts["negative_count"] += count
            elif row.mean_signed > 0:
                bucket = "positive"
                counts["positive_rows"] += 1
                counts["positive_count"] += count
            else:
                continue
            diag = mirror_availability_summary(row, lookup, remaining_count, allow_oriented_fallback)
            writers[bucket].writerow(
                {
                    "q": row.q,
                    "x0": row.x0,
                    "sq": sq_text(row.sq),
                    "remaining_count": count,
                    "original_count": row.count,
                    "mean_signed_weight": row.mean_signed,
                    "mean_abs_weight": row.mean_abs,
                    "remaining_signed_weight": row.mean_signed * count,
                    "remaining_abs_weight": row.mean_abs * count,
                    "mean_wrap_bond_uses": row.mean_wrap,
                    **diag,
                }
            )
    finally:
        for handle in handles.values():
            handle.close()
    return {
        **counts,
        "leftover_negative_csv": str(outputs["negative"]),
        "leftover_positive_csv": str(outputs["positive"]),
    }


def analyze(
    case_dir: Path,
    zero_rel_tol: float = DEFAULT_ZERO_REL_TOL,
    zero_abs_tol: float = DEFAULT_ZERO_ABS_TOL,
    allow_oriented_fallback: bool = False,
) -> dict:
    path_counts = case_dir / "path_measurement_counts_sorted_by_q.csv"
    rows, lookup = load_rows(path_counts)

    total_count = sum(row.count for row in rows)
    total_signed = sum(row.total_signed for row in rows)
    total_abs = sum(row.total_abs for row in rows)
    count_sign_sum = sum(row.count if row.total_signed > 0 else -row.count if row.total_signed < 0 else 0.0 for row in rows)

    remaining_count = {key: row.count for key, row in lookup.items()}
    transformed_signed = total_signed
    transformed_abs = total_abs

    eligible = 0
    accepted = 0
    missing_partner = 0
    self_mirror = 0
    no_inventory = 0
    group_signed_sum = 0.0
    group_abs_sum = 0.0
    group_count_sum = 0.0
    consumed_negative = 0.0
    consumed_mirror_half_counts = 0.0
    snapped_zero_groups = 0
    snapped_zero_weight_abs_total = 0.0
    examples = []

    negative_rows = sorted(
        (row for row in rows if row.total_signed < 0 and row.q % 2 == 0 and row.q > 0),
        key=lambda row: (row.q, -row.count, row.x0, row.sq),
    )

    group_csv = case_dir / ("mirroring_groups_oriented_fallback.csv" if allow_oriented_fallback else "mirroring_groups_tolerant.csv")
    with group_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "q",
                "x0",
                "source_sq",
                "mirror_left_sq",
                "mirror_right_sq",
                "left_choice_index",
                "right_choice_index",
                "group_count",
                "source_mean_signed",
                "mirror_left_mean_signed",
                "mirror_right_mean_signed",
                "raw_group_signed_weight",
                "group_signed_weight",
                "group_abs_weight",
                "snapped_to_zero",
            ],
        )
        writer.writeheader()

        for row in negative_rows:
            source_key = (row.q, row.x0, row.sq)
            left_options, right_options = mirror_sequence_options(row.sq, allow_oriented_fallback)
            if all((row.q, row.x0, seq) == source_key for seq in left_options) or all((row.q, row.x0, seq) == source_key for seq in right_options):
                self_mirror += 1
                continue
            m1_key, m2_key, group_count, available_pairs = select_partner_pair(
                source_key,
                left_options,
                right_options,
                lookup,
                remaining_count,
            )
            if available_pairs == 0:
                missing_partner += 1
                continue
            eligible += 1
            if m1_key is None or m2_key is None or group_count <= 0:
                no_inventory += 1
                continue
            left = lookup[m1_key]
            right = lookup[m2_key]
            m1 = m1_key[2]
            m2 = m2_key[2]
            left_choice_index = left_options.index(m1)
            right_choice_index = right_options.index(m2)
            needed: dict[tuple[int, str, tuple[int, ...]], float] = {source_key: 1.0, m1_key: 0.5}
            needed[m2_key] = needed.get(m2_key, 0.0) + 0.5

            source_signed = row.mean_signed * group_count
            source_abs = row.mean_abs * group_count
            left_signed = left.mean_signed * 0.5 * group_count
            left_abs = left.mean_abs * 0.5 * group_count
            right_signed = right.mean_signed * 0.5 * group_count
            right_abs = right.mean_abs * 0.5 * group_count
            raw_group_signed = compensated_sum([source_signed, left_signed, right_signed])
            cancellation_scale = source_abs + left_abs + right_abs
            group_signed, snapped = zero_if_cancellation_residual(
                raw_group_signed,
                cancellation_scale,
                zero_rel_tol,
                zero_abs_tol,
            )
            group_abs = abs(group_signed)
            if snapped:
                snapped_zero_groups += 1
                snapped_zero_weight_abs_total += abs(raw_group_signed)

            transformed_signed += group_signed - compensated_sum([source_signed, left_signed, right_signed])
            transformed_abs += group_abs - source_abs - left_abs - right_abs

            for key, units in needed.items():
                remaining_count[key] -= units * group_count

            accepted += 1
            group_count_sum += group_count
            consumed_negative += group_count
            consumed_mirror_half_counts += group_count
            group_signed_sum += group_signed
            group_abs_sum += group_abs

            if len(examples) < 8:
                examples.append(
                    {
                        "q": row.q,
                        "x0": row.x0,
                        "source": sq_text(row.sq),
                        "mirror_left": sq_text(m1),
                        "mirror_right": sq_text(m2),
                        "left_choice_index": left_choice_index,
                        "right_choice_index": right_choice_index,
                        "group_count": group_count,
                        "source_mean_signed": row.mean_signed,
                        "mirror_left_mean_signed": left.mean_signed,
                        "mirror_right_mean_signed": right.mean_signed,
                        "raw_group_signed": raw_group_signed,
                        "group_signed": group_signed,
                        "snapped_to_zero": snapped,
                    }
                )

            writer.writerow(
                {
                    "q": row.q,
                    "x0": row.x0,
                    "source_sq": sq_text(row.sq),
                    "mirror_left_sq": sq_text(m1),
                    "mirror_right_sq": sq_text(m2),
                    "left_choice_index": left_choice_index,
                    "right_choice_index": right_choice_index,
                    "group_count": group_count,
                    "source_mean_signed": row.mean_signed,
                    "mirror_left_mean_signed": left.mean_signed,
                    "mirror_right_mean_signed": right.mean_signed,
                    "raw_group_signed_weight": raw_group_signed,
                    "group_signed_weight": group_signed,
                    "group_abs_weight": group_abs,
                    "snapped_to_zero": int(snapped),
                }
            )

    leftover_summary = write_leftover_tables(case_dir, rows, lookup, remaining_count, allow_oriented_fallback)

    summary = {
        "case_dir": str(case_dir),
        "input_path_count_rows": len(rows),
        "input_measurement_count": total_count,
        "baseline_mean_sample_sign": count_sign_sum / total_count if total_count else 0.0,
        "baseline_signed_over_abs": signed_over_abs(total_signed, total_abs),
        "baseline_total_signed_weight": total_signed,
        "baseline_total_abs_weight": total_abs,
        "allow_oriented_fallback": allow_oriented_fallback,
        "negative_unique_paths_considered": len(negative_rows),
        "negative_measurement_count_considered": sum(row.count for row in negative_rows),
        "accepted_group_rows": accepted,
        "eligible_group_rows_before_inventory": eligible,
        "missing_partner_rows": missing_partner,
        "self_mirror_rows_skipped": self_mirror,
        "no_inventory_rows": no_inventory,
        "accepted_group_count": group_count_sum,
        "consumed_negative_count": consumed_negative,
        "consumed_mirror_half_count_total": consumed_mirror_half_counts,
        "zero_rel_tol": zero_rel_tol,
        "zero_abs_tol": zero_abs_tol,
        "snapped_zero_groups": snapped_zero_groups,
        "snapped_zero_weight_abs_total": snapped_zero_weight_abs_total,
        "group_only_signed_over_abs": signed_over_abs(group_signed_sum, group_abs_sum),
        "transformed_signed_over_abs": signed_over_abs(transformed_signed, transformed_abs),
        "transformed_total_signed_weight": transformed_signed,
        "transformed_total_abs_weight": transformed_abs,
        "group_csv": str(group_csv),
        **leftover_summary,
        "examples": examples,
    }
    summary_name = "mirroring_summary_oriented_fallback.json" if allow_oriented_fallback else "mirroring_summary.json"
    (case_dir / summary_name).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Postprocess PMR-QMC paths with the mirroring meron-pairing proposal.")
    parser.add_argument("--case-dir", default=str(DEFAULT_CASE_DIR), help="Case output directory containing path_measurement_counts_sorted_by_q.csv")
    parser.add_argument("--zero-rel-tol", type=float, default=DEFAULT_ZERO_REL_TOL, help="Relative tolerance for snapping cancellation residuals to zero.")
    parser.add_argument("--zero-abs-tol", type=float, default=DEFAULT_ZERO_ABS_TOL, help="Absolute tolerance for snapping cancellation residuals to zero.")
    parser.add_argument("--allow-oriented-fallback", action="store_true", help="Allow reverse-half mirror orientations such as 1001 for 0110 and 2332 for 3223.")
    args = parser.parse_args()
    summary = analyze(
        Path(args.case_dir),
        zero_rel_tol=args.zero_rel_tol,
        zero_abs_tol=args.zero_abs_tol,
        allow_oriented_fallback=args.allow_oriented_fallback,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
