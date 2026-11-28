#!/usr/bin/env python3
"""Create average-sign-vs-beta plots from PMR beta trajectory summaries.

Usage:
  python scripts/avg_sign_vs_beta_plot.py --input beta_trajectory
  python scripts/avg_sign_vs_beta_plot.py --input beta_trajectory/H2O
  python scripts/avg_sign_vs_beta_plot.py --input beta_trajectory/H2O/beta_trajectory_summary.txt
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import List, Optional

import matplotlib.pyplot as plt


def resolve_summary_path(input_path: Path) -> Path:
    if input_path.is_file():
        return input_path
    if input_path.is_dir():
        tsv = input_path / "beta_trajectory_summary.tsv"
        txt = input_path / "beta_trajectory_summary.txt"
        if tsv.exists():
            return tsv
        if txt.exists():
            return txt
    raise FileNotFoundError(f"Cannot find summary file from input path: {input_path}")


def maybe_resolve_summary_path(input_path: Path) -> Optional[Path]:
    try:
        return resolve_summary_path(input_path)
    except FileNotFoundError:
        return None


def parse_txt(path: Path) -> List[dict]:
    rows: List[dict] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("==="):
                continue
            if "mpi_ranks" in s and s.startswith("beta "):
                continue
            if "=" in s and s.startswith(
                (
                    "run_tag",
                    "hamiltonian",
                    "beta_trajectory",
                    "beta_start",
                    "beta_final",
                    "beta_step",
                    "slurm_job_id",
                )
            ):
                continue
            parts = s.split(None, 10)
            if len(parts) < 6:
                continue
            try:
                beta = float(parts[0])
                mean_sgn = float(parts[4])
                stdev_sgn = float(parts[5])
            except ValueError:
                continue
            rows.append({"beta": beta, "mean_sgnW": mean_sgn, "stdev_sgnW": stdev_sgn})
    return rows


def parse_tsv(path: Path) -> List[dict]:
    rows: List[dict] = []
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for rec in reader:
            rows.append(
                {
                    "beta": float(rec["beta"]),
                    "mean_sgnW": float(rec["mean_sgnW"]),
                    "stdev_sgnW": float(rec["stdev_sgnW"]),
                }
            )
    return rows


def load_rows(summary_path: Path) -> List[dict]:
    rows = parse_tsv(summary_path) if summary_path.suffix.lower() == ".tsv" else parse_txt(summary_path)
    if not rows:
        raise ValueError(f"No beta rows parsed from: {summary_path}")
    rows.sort(key=lambda r: r["beta"])
    return rows


def write_plot(rows: List[dict], out_png: Path) -> None:
    betas = [r["beta"] for r in rows]
    means = [r["mean_sgnW"] for r in rows]
    errs = [r["stdev_sgnW"] for r in rows]

    plt.figure(figsize=(8, 5))
    plt.errorbar(
        betas,
        means,
        yerr=errs,
        fmt="o-",
        linewidth=1.8,
        markersize=4,
        capsize=3,
        label="PMR-QMC average sign",
    )
    plt.xlabel("beta")
    plt.ylabel("average sign <sgn(W)>")
    plt.title(f"Average Sign vs Beta ({out_png.parent.name})")
    plt.grid(True, alpha=0.25)
    plt.ylim(min(0.0, min(means) - 0.02), 1.01)
    plt.legend(loc="best", fontsize=8)
    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close()


def process_one(summary_path: Path, png_out: Optional[Path]) -> None:
    rows = load_rows(summary_path)
    out_png = png_out if png_out else summary_path.parent / "avg_sign_vs_beta.png"
    out_png.parent.mkdir(parents=True, exist_ok=True)
    write_plot(rows, out_png)
    print(f"Input summary: {summary_path}")
    print(f"PNG saved:     {out_png}")
    print(f"Rows parsed:   {len(rows)}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default="beta_trajectory",
        help="Path to beta_trajectory folder, molecule folder, or summary txt/tsv",
    )
    parser.add_argument(
        "--png-out",
        default=None,
        help="Optional output PNG path (single-input mode only)",
    )
    args = parser.parse_args()

    input_path = Path(args.input).expanduser().resolve()
    one_summary = maybe_resolve_summary_path(input_path)

    if one_summary is not None:
        out_png = Path(args.png_out).expanduser().resolve() if args.png_out else None
        process_one(one_summary, out_png)
        return

    if not input_path.is_dir():
        raise FileNotFoundError(f"Cannot find summary file from input path: {input_path}")

    done = 0
    for sub in sorted(p for p in input_path.iterdir() if p.is_dir()):
        sub_summary = maybe_resolve_summary_path(sub)
        if sub_summary is None:
            continue
        process_one(sub_summary, None)
        done += 1

    if done == 0:
        raise FileNotFoundError(f"No molecule summaries found in directory: {input_path}")
    print(f"Processed molecule folders: {done}")


if __name__ == "__main__":
    main()
