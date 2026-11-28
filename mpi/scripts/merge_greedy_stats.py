#!/usr/bin/env python3
"""Disk-backed merge of MPI greedy_stats rank shards.

Supports parallel Slurm usage without mpi4py:
  1. each task runs with --rank/--size --partial-only
  2. one final process runs --merge-partials
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
from pathlib import Path


FIELDS = [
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


def connect_db(path: Path) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.execute("PRAGMA journal_mode = OFF")
    conn.execute("PRAGMA synchronous = OFF")
    conn.execute("PRAGMA temp_store = FILE")
    conn.execute("PRAGMA cache_size = -100000")
    conn.execute(
        """
        CREATE TABLE path_counts (
            q INTEGER NOT NULL,
            x0 TEXT NOT NULL,
            sq TEXT NOT NULL,
            measurement_count INTEGER NOT NULL,
            first_sample_id INTEGER NOT NULL,
            last_sample_id INTEGER NOT NULL,
            total_signed_weight REAL NOT NULL,
            total_abs_weight REAL NOT NULL,
            PRIMARY KEY (q, x0, sq)
        )
        """
    )
    return conn


def upsert_rows(conn: sqlite3.Connection, rows: list[tuple]) -> None:
    conn.executemany(
        """
        INSERT INTO path_counts (
            q, x0, sq, measurement_count, first_sample_id, last_sample_id,
            total_signed_weight, total_abs_weight
        )
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(q, x0, sq) DO UPDATE SET
            measurement_count = measurement_count + excluded.measurement_count,
            first_sample_id = MIN(first_sample_id, excluded.first_sample_id),
            last_sample_id = MAX(last_sample_id, excluded.last_sample_id),
            total_signed_weight = total_signed_weight + excluded.total_signed_weight,
            total_abs_weight = total_abs_weight + excluded.total_abs_weight
        """,
        rows,
    )


def merge_files(files: list[Path], conn: sqlite3.Connection) -> int:
    total_input_rows = 0
    batch: list[tuple] = []
    batch_size = 50000
    for path in files:
        print(f"reading {path.name}", flush=True)
        with path.open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                batch.append(
                    (
                        int(row["q"]),
                        row["x0"],
                        row["sq"],
                        int(row["measurement_count"]),
                        int(row["first_sample_id"]),
                        int(row["last_sample_id"]),
                        float(row["total_signed_weight"]),
                        float(row["total_abs_weight"]),
                    )
                )
                total_input_rows += 1
                if len(batch) >= batch_size:
                    upsert_rows(conn, batch)
                    conn.commit()
                    batch.clear()
        if batch:
            upsert_rows(conn, batch)
            conn.commit()
            batch.clear()
    return total_input_rows


def write_csv_from_db(conn: sqlite3.Connection, path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(FIELDS)
        for row in conn.execute(
            """
            SELECT
                q, x0, sq, measurement_count, first_sample_id, last_sample_id,
                total_signed_weight,
                total_signed_weight / measurement_count,
                total_abs_weight,
                total_abs_weight / measurement_count
            FROM path_counts
            ORDER BY q, x0, sq
            """
        ):
            writer.writerow(row)


def write_summary(conn: sqlite3.Connection, path: Path, total_input_rows: int) -> None:
    unique_rows, total_measurements, total_signed, total_abs = conn.execute(
        """
        SELECT COUNT(*), COALESCE(SUM(measurement_count), 0),
               COALESCE(SUM(total_signed_weight), 0.0),
               COALESCE(SUM(total_abs_weight), 0.0)
        FROM path_counts
        """
    ).fetchone()
    negative_mass = conn.execute(
        "SELECT COALESCE(SUM(-total_signed_weight), 0.0) FROM path_counts WHERE total_signed_weight < 0.0"
    ).fetchone()[0]
    with path.open("w", encoding="utf-8") as handle:
        handle.write("=== Greedy Stats Merge Summary ===\n")
        handle.write(f"input_rows={total_input_rows}\n")
        handle.write(f"unique_rows={unique_rows}\n")
        handle.write(f"total_measurements={total_measurements}\n")
        handle.write(f"raw_sign={total_signed / total_abs if total_abs else 0.0:.17g}\n")
        handle.write(f"negative_mass={negative_mass:.17g}\n")
        handle.write("\nq\trows\tmeasurements\traw_sign\n")
        for q, rows, measurements, signed, abs_weight in conn.execute(
            """
            SELECT q, COUNT(*), SUM(measurement_count),
                   SUM(total_signed_weight), SUM(total_abs_weight)
            FROM path_counts
            GROUP BY q
            ORDER BY q
            """
        ):
            sign = signed / abs_weight if abs_weight else 0.0
            handle.write(f"{q}\t{rows}\t{measurements}\t{sign:.17g}\n")


def shard_files(run_dir: Path, rank: int, size: int) -> list[Path]:
    files = sorted(run_dir.glob("greedy_path_counts_rank_*.csv"))
    if not files:
        raise SystemExit(f"no greedy_path_counts_rank_*.csv shards found in {run_dir}")
    return [path for idx, path in enumerate(files) if idx % size == rank]


def run_partial(run_dir: Path, partial_dir: Path, rank: int, size: int) -> None:
    partial_dir.mkdir(parents=True, exist_ok=True)
    files = shard_files(run_dir, rank, size)
    if not files:
        print(f"rank {rank}/{size}: no files assigned", flush=True)
        return
    db_path = partial_dir / f"partial_rank_{rank}.sqlite"
    csv_path = partial_dir / f"partial_rank_{rank}.csv"
    conn = connect_db(db_path)
    total = merge_files(files, conn)
    write_csv_from_db(conn, csv_path)
    write_summary(conn, partial_dir / f"partial_rank_{rank}_summary.txt", total)
    conn.close()
    print(f"rank {rank}/{size}: wrote {csv_path}", flush=True)


def run_final(run_dir: Path, partial_dir: Path, write_csv: bool) -> None:
    partials = sorted(partial_dir.glob("partial_rank_*.csv"))
    if not partials:
        raise SystemExit(f"no partial_rank_*.csv files found in {partial_dir}")
    db_path = run_dir / "greedy_stats_merge.sqlite"
    conn = connect_db(db_path)
    total = merge_files(partials, conn)
    write_summary(conn, run_dir / "greedy_stats_merge_summary.txt", total)
    if write_csv:
        write_csv_from_db(conn, run_dir / "path_measurement_counts_sorted_by_q.csv")
        print(run_dir / "path_measurement_counts_sorted_by_q.csv")
    conn.close()
    print(db_path)
    print(run_dir / "greedy_stats_merge_summary.txt")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--partial-dir", type=Path, default=None)
    parser.add_argument("--rank", type=int, default=0)
    parser.add_argument("--size", type=int, default=1)
    parser.add_argument("--partial-only", action="store_true")
    parser.add_argument("--merge-partials", action="store_true")
    parser.add_argument("--no-csv", action="store_true", help="Skip final full merged CSV export.")
    args = parser.parse_args()

    partial_dir = args.partial_dir or (args.run_dir / "merge_partials")
    if args.partial_only:
        run_partial(args.run_dir, partial_dir, args.rank, args.size)
    elif args.merge_partials:
        run_final(args.run_dir, partial_dir, write_csv=not args.no_csv)
    else:
        conn = connect_db(args.run_dir / "greedy_stats_merge.sqlite")
        total = merge_files(sorted(args.run_dir.glob("greedy_path_counts_rank_*.csv")), conn)
        write_summary(conn, args.run_dir / "greedy_stats_merge_summary.txt", total)
        if not args.no_csv:
            write_csv_from_db(conn, args.run_dir / "path_measurement_counts_sorted_by_q.csv")
        conn.close()


if __name__ == "__main__":
    main()
