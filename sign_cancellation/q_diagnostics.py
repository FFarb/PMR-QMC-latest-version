#!/usr/bin/env python3
"""Energy-by-q diagnostics layered on existing PMR-QMC and meron pairing."""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PAIRING_DIR = ROOT / "midpoint_meron_pairing"
sys.path.insert(0, str(PAIRING_DIR))

from independent_inventory_midpoint import analyze_independent  # noqa: E402
from midpoint_meron_diagnostic import read_path_count_rows  # noqa: E402


Q_FIELDS = [
    "L", "Nf", "beta", "q", "num_paths_raw", "num_paths_positive_raw",
    "num_paths_negative_raw", "num_pairs_found", "num_unpaired_after_pairing",
    "Z_q_raw_signed", "Z_q_raw_abs", "N_q_raw_signed", "N_q_raw_abs",
    "Z_q_after_pairing", "Z_q_after_pairing_abs", "N_q_after_pairing",
    "N_q_after_pairing_abs", "E_q_local", "E_q_contribution",
    "q_weight_fraction", "q_abs_weight_fraction", "survives_after_pairing",
]


def safe_div(num: float, den: float) -> float:
    return num / den if den != 0.0 else math.nan


def write_csv(rows: list[dict], path: Path, fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or (list(rows[0]) if rows else [])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def parse_sq(text: str) -> str:
    raw = text.strip()
    if raw.startswith("[") and raw.endswith("]"):
        raw = raw[1:-1]
    return "".join(raw.replace(",", " ").split())


def word_class(word: str) -> str:
    counts = defaultdict(int)
    for op in word:
        counts[op] += 1
    return " ".join(f"{op}:{count}" for op, count in sorted(counts.items()))


def load_path_rows(case_dir: Path, max_q: int | None = None) -> list[dict]:
    path = case_dir / "path_measurement_counts_sorted_by_q.csv"
    if not path.exists():
        raise FileNotFoundError(path)
    rows = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for raw in csv.DictReader(handle):
            q = int(raw["q"])
            if max_q is not None and q > max_q:
                continue
            if "total_N_signed_weight" not in raw:
                raise ValueError(
                    f"{path} has no energy numerator columns. Rerun sampling with the updated diagnostic trace."
                )
            rows.append(
                {
                    "q": q,
                    "x0": raw["x0"],
                    "sq": parse_sq(raw["sq"]),
                    "count": int(raw["measurement_count"]),
                    "z_signed": float(raw["total_signed_weight"]),
                    "z_abs": float(raw["total_abs_weight"]),
                    "n_signed": float(raw["total_N_signed_weight"]),
                    "n_abs": float(raw["total_N_abs_weight"]),
                }
            )
    return rows


def exact_energy(L: int, nf: int, beta: float, t: float = 1.0, v: float = 1.0) -> float:
    basis = [state for state in range(1 << L) if state.bit_count() == nf]
    index = {state: i for i, state in enumerate(basis)}
    h = np.zeros((len(basis), len(basis)), dtype=float)
    for col, state in enumerate(basis):
        diag = 0.0
        for site in range(L):
            nxt = (site + 1) % L
            zi = 1.0 if not ((state >> site) & 1) else -1.0
            zj = 1.0 if not ((state >> nxt) & 1) else -1.0
            diag += 0.25 * v * zi * zj
            ni = (state >> site) & 1
            nj = (state >> nxt) & 1
            if ni != nj:
                target = state ^ (1 << site) ^ (1 << nxt)
                if site == L - 1:
                    between = (state >> 1) & ((1 << (L - 2)) - 1)
                    fermion_sign = -1.0 if between.bit_count() % 2 else 1.0
                else:
                    fermion_sign = 1.0
                h[index[target], col] += -t * fermion_sign
        h[col, col] += diag
    evals = np.linalg.eigvalsh(h)
    shifted = np.exp(-beta * (evals - evals.min()))
    return float(np.dot(evals, shifted) / shifted.sum())


def generate_sampling_config(config: dict, path: Path) -> list[dict]:
    samples = int(config.get("samples_per_run", 1_000_000))
    defaults = {
        "n_samples": samples,
        "tsteps": int(config.get("tsteps", 1500)),
        "steps_per_measurement": int(config.get("steps_per_measurement", 5)),
        "max_q_samples": samples,
        "enable_true_loop_updates": int(config.get("enable_true_loop_updates", 0)),
        "enable_multiset_cut_glue": int(config.get("enable_multiset_cut_glue", 0)),
        "multiset_cut_glue_depth_max": int(config.get("multiset_cut_glue_depth_max", 2)),
    }
    cases = []
    metadata = []
    for system in config["systems"]:
        L, nf = int(system["L"]), int(system["Nf"])
        for beta in config["beta_grid"]:
            beta = float(beta)
            beta_tag = str(beta).replace(".", "p")
            label = f"qdiag_L{L}_Nf{nf}_beta{beta_tag}_{samples}"
            cases.append(
                {
                    "label": label,
                    "mode": f"qdiag_L{L}_Nf{nf}",
                    "n_sites": L,
                    "target_particles": nf,
                    "beta": beta,
                    "t_b": [float(config.get("t", 1.0))] * L,
                    "v_b": [float(config.get("v", 1.0))] * L,
                    **(
                        {"max_sampled_q": int(config["max_sampled_q"])}
                        if "max_sampled_q" in config
                        else {}
                    ),
                }
            )
            metadata.append({"L": L, "Nf": nf, "beta": beta, "label": label, "samples": samples})
    path.write_text(json.dumps({"defaults": defaults, "cases": cases}, indent=2), encoding="utf-8")
    return metadata


def pairing_by_q(case_dir: Path) -> dict[int, dict]:
    pairing_rows = read_path_count_rows(case_dir, None)
    result = analyze_independent(pairing_rows, case_dir, "greedy", "hardest_first", include_debug_rows=False)
    return {int(row["q"]): row for row in result["by_q"]}


def analyze_case(meta: dict, case_dir: Path, max_q: int | None = None) -> tuple[list[dict], list[dict], list[dict], dict]:
    rows = load_path_rows(case_dir, max_q)
    paired_q = pairing_by_q(case_dir)
    if max_q is not None:
        paired_q = {q: row for q, row in paired_q.items() if q <= max_q}
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["q"]].append(row)

    totals = {
        "z": sum(row["z_signed"] for row in rows),
        "n": sum(row["n_signed"] for row in rows),
    }
    total_group_abs_z = sum(abs(sum(row["z_signed"] for row in qrows)) for qrows in grouped.values())
    q_rows = []
    word_rows = []
    for q in sorted(grouped):
        items = grouped[q]
        z_signed = sum(row["z_signed"] for row in items)
        z_abs = sum(row["z_abs"] for row in items)
        n_signed = sum(row["n_signed"] for row in items)
        n_abs = sum(row["n_abs"] for row in items)
        pair = paired_q.get(q, {})
        residual = float(pair.get("greedy_residual", 0.0))
        survives = abs(z_signed) > 1e-14 or residual > 1e-14
        q_rows.append(
            {
                "L": meta["L"],
                "Nf": meta["Nf"],
                "beta": meta["beta"],
                "q": q,
                "num_paths_raw": sum(row["count"] for row in items),
                "num_paths_positive_raw": sum(row["count"] for row in items if row["z_signed"] > 0),
                "num_paths_negative_raw": sum(row["count"] for row in items if row["z_signed"] < 0),
                "num_pairs_found": int(pair.get("num_pairs_found", 0)),
                "num_unpaired_after_pairing": int(pair.get("num_unpaired_after_pairing", 0)),
                "Z_q_raw_signed": z_signed,
                "Z_q_raw_abs": z_abs,
                "N_q_raw_signed": n_signed,
                "N_q_raw_abs": n_abs,
                # Pairing is a regrouping within fixed q, so signed q-sector sums are invariant.
                "Z_q_after_pairing": z_signed,
                "Z_q_after_pairing_abs": abs(z_signed),
                "N_q_after_pairing": n_signed,
                "N_q_after_pairing_abs": abs(n_signed),
                "E_q_local": safe_div(n_signed, z_signed),
                "E_q_contribution": safe_div(n_signed, totals["z"]),
                "q_weight_fraction": safe_div(z_signed, totals["z"]),
                "q_abs_weight_fraction": safe_div(abs(z_signed), total_group_abs_z),
                "survives_after_pairing": int(survives),
            }
        )
        classes = defaultdict(list)
        for row in items:
            classes[word_class(row["sq"])].append(row)
        for cls, class_rows in sorted(classes.items()):
            z_word = sum(row["z_signed"] for row in class_rows)
            n_word = sum(row["n_signed"] for row in class_rows)
            word_survives = abs(z_word) > 1e-14
            raw_count = sum(row["count"] for row in class_rows)
            word_rows.append(
                {
                    "L": meta["L"], "Nf": meta["Nf"], "beta": meta["beta"], "q": q,
                    "word_class": cls,
                    "count_raw": raw_count,
                    "count_after_pairing": raw_count if word_survives else 0,
                    "Z_word_after_pairing": z_word,
                    "N_word_after_pairing": n_word,
                    "E_word_local": safe_div(n_word, z_word),
                    "E_word_contribution": safe_div(n_word, totals["z"]),
                    "survives_after_pairing": int(word_survives),
                }
            )

    cumulative = []
    z_cum = n_cum = 0.0
    e_total = safe_div(totals["n"], totals["z"])
    for row in q_rows:
        z_cum += row["Z_q_after_pairing"]
        n_cum += row["N_q_after_pairing"]
        e_cum = safe_div(n_cum, z_cum)
        cumulative.append(
            {
                "L": meta["L"], "Nf": meta["Nf"], "beta": meta["beta"],
                "q_cut": row["q"], "E_cumulative": e_cum, "E_total": e_total,
                "delta_E_vs_full": e_cum - e_total if not math.isnan(e_cum) else math.nan,
                "Z_cumulative": z_cum, "N_cumulative": n_cum,
            }
        )
    q_mean = safe_div(sum(row["q"] * row["Z_q_after_pairing"] for row in q_rows), totals["z"])
    q_mean_abs = safe_div(
        sum(row["q"] * abs(row["Z_q_after_pairing"]) for row in q_rows),
        sum(abs(row["Z_q_after_pairing"]) for row in q_rows),
    )
    exact = exact_energy(meta["L"], meta["Nf"], meta["beta"])
    beta_row = {
        "L": meta["L"], "Nf": meta["Nf"], "beta": meta["beta"],
        "E_total": e_total, "q_mean": q_mean, "q_mean_abs": q_mean_abs,
        "E_exact_ED": exact, "delta_E_vs_ED": e_total - exact,
    }
    return q_rows, cumulative, word_rows, beta_row


def finite_differences(rows: list[dict]) -> list[dict]:
    out = []
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["L"], row["Nf"])].append(row)
    for key, items in grouped.items():
        items.sort(key=lambda row: row["beta"])
        for i, row in enumerate(items):
            lo = 0 if i == 0 else i - 1
            hi = len(items) - 1 if i == len(items) - 1 else i + 1
            db = items[hi]["beta"] - items[lo]["beta"]
            de = safe_div(items[hi]["E_total"] - items[lo]["E_total"], db)
            dq = safe_div(items[hi]["q_mean"] - items[lo]["q_mean"], db)
            dedq = safe_div(de, dq)
            out.append(
                {
                    **row,
                    "dE_dbeta": de,
                    "dqmean_dbeta": dq,
                    "dE_dqmean": dedq,
                    "abs_dE_dqmean": abs(dedq) if not math.isnan(dedq) else math.nan,
                }
            )
    return sorted(out, key=lambda row: (row["L"], row["Nf"], row["beta"]))


def make_plots(q_rows: list[dict], cumulative: list[dict], beta_rows: list[dict], plot_dir: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir.mkdir(parents=True, exist_ok=True)
    systems = sorted({(row["L"], row["Nf"]) for row in beta_rows})
    for L, nf in systems:
        b = [row for row in beta_rows if row["L"] == L and row["Nf"] == nf]
        b.sort(key=lambda row: row["beta"])
        prefix = plot_dir / f"L{L}_Nf{nf}"

        def simple_plot(xkey, ykey, ylabel, suffix):
            plt.figure()
            plt.plot([r[xkey] for r in b], [r[ykey] for r in b], marker="o")
            plt.xlabel(xkey); plt.ylabel(ylabel); plt.grid(True, alpha=.3); plt.tight_layout()
            plt.savefig(f"{prefix}_{suffix}.png", dpi=160); plt.close()

        simple_plot("beta", "E_total", "E_total", "E_total_vs_beta")
        simple_plot("beta", "q_mean", "<q>", "q_mean_vs_beta")
        simple_plot("q_mean", "E_total", "E_total", "E_total_vs_q_mean")
        simple_plot("beta", "dE_dqmean", "dE/d<q>", "dE_dqmean_vs_beta")
        simple_plot("beta", "abs_dE_dqmean", "|dE/d<q>|", "abs_dE_dqmean_vs_beta")

        x = np.arange(len(b))
        width = 0.36
        plt.figure()
        plt.bar(x - width / 2, [r["E_total"] for r in b], width, label="PMR-QMC")
        plt.bar(x + width / 2, [r["E_exact_ED"] for r in b], width, label="Exact ED")
        plt.xticks(x, [str(r["beta"]) for r in b])
        plt.xlabel("beta"); plt.ylabel("Energy"); plt.legend(); plt.grid(True, axis="y", alpha=.3)
        plt.tight_layout(); plt.savefig(f"{prefix}_PMR_vs_ED.png", dpi=160); plt.close()

        qr = [r for r in q_rows if r["L"] == L and r["Nf"] == nf]
        cr = [r for r in cumulative if r["L"] == L and r["Nf"] == nf]
        for field, suffix in [
            ("E_q_contribution", "E_q_contribution_vs_q"),
            ("E_q_local", "E_q_local_vs_q"),
            ("q_weight_fraction", "q_weight_fraction_vs_q"),
            ("Z_q_after_pairing", "Z_q_after_pairing_vs_q"),
            ("N_q_after_pairing", "N_q_after_pairing_vs_q"),
        ]:
            plt.figure()
            for beta in sorted({r["beta"] for r in qr}):
                items = sorted((r for r in qr if r["beta"] == beta), key=lambda r: r["q"])
                plt.plot([r["q"] for r in items], [r[field] for r in items], marker=".", label=str(beta))
            plt.xlabel("q"); plt.ylabel(field); plt.legend(title="beta", fontsize=7); plt.grid(True, alpha=.3)
            plt.tight_layout(); plt.savefig(f"{prefix}_{suffix}.png", dpi=160); plt.close()
        for field, suffix in [("E_cumulative", "E_cumulative_vs_q"), ("delta_E_vs_full", "delta_E_vs_full_vs_q")]:
            plt.figure()
            for beta in sorted({r["beta"] for r in cr}):
                items = sorted((r for r in cr if r["beta"] == beta), key=lambda r: r["q_cut"])
                plt.plot([r["q_cut"] for r in items], [r[field] for r in items], marker=".", label=str(beta))
            plt.xlabel("q_cut"); plt.ylabel(field); plt.legend(title="beta", fontsize=7); plt.grid(True, alpha=.3)
            plt.tight_layout(); plt.savefig(f"{prefix}_{suffix}.png", dpi=160); plt.close()

        betas = sorted({r["beta"] for r in qr})
        qs = sorted({r["q"] for r in qr})
        for field, suffix in [
            ("E_q_contribution", "heatmap_E_q_contribution"),
            ("q_weight_fraction", "heatmap_q_weight_fraction"),
            ("survives_after_pairing", "heatmap_survives"),
        ]:
            matrix = np.full((len(betas), len(qs)), np.nan)
            lookup = {(r["beta"], r["q"]): r[field] for r in qr}
            for i, beta in enumerate(betas):
                for j, q in enumerate(qs):
                    matrix[i, j] = lookup.get((beta, q), np.nan)
            plt.figure(figsize=(max(6, len(qs) * .35), 4))
            plt.imshow(matrix, aspect="auto", origin="lower")
            plt.xticks(range(len(qs)), qs, rotation=90); plt.yticks(range(len(betas)), betas)
            plt.xlabel("q"); plt.ylabel("beta"); plt.colorbar(label=field); plt.tight_layout()
            plt.savefig(f"{prefix}_{suffix}.png", dpi=160); plt.close()


def markdown_table(rows: list[dict], fields: list[str]) -> str:
    lines = ["| " + " | ".join(fields) + " |", "|" + "|".join(["---"] * len(fields)) + "|"]
    for row in rows:
        vals = []
        for field in fields:
            value = row.get(field, "")
            vals.append(f"{value:.8g}" if isinstance(value, float) else str(value))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def write_report(config: dict, q_rows: list[dict], cumulative: list[dict], beta_rows: list[dict], out: Path) -> None:
    lines = [
        "# PMR-QMC Energy by Path Order After Meron Pairing",
        "",
        "## Tested systems",
        "",
        ", ".join(f"`L={s['L']}, Nf={s['Nf']}`" for s in config["systems"]),
        "",
        "## Beta grid",
        "",
        "`" + ", ".join(map(str, config["beta_grid"])) + "`",
        "",
        "## Number of samples per run",
        "",
        str(int(config.get("samples_per_run", 1_000_000))),
        "",
        "Signed `Z_q` and `N_q` are invariant under pairing because the existing pairing acts within fixed q. "
        "The diagnostic reports pairing survival separately and uses grouped absolute q-sector values for the post-pairing absolute columns.",
        "",
        "## Energy vs beta",
        "",
        markdown_table(beta_rows, ["L", "Nf", "beta", "E_total", "E_exact_ED", "delta_E_vs_ED"]),
        "",
        "## Exact diagonalization comparison",
        "",
        markdown_table(
            [
                {
                    **row,
                    "absolute_error": abs(row["delta_E_vs_ED"]),
                    "relative_error": safe_div(abs(row["delta_E_vs_ED"]), abs(row["E_exact_ED"])),
                }
                for row in beta_rows
            ],
            ["L", "Nf", "beta", "E_total", "E_exact_ED", "delta_E_vs_ED", "absolute_error", "relative_error"],
        ),
        "",
        "## <q> vs beta",
        "",
        markdown_table(beta_rows, ["L", "Nf", "beta", "q_mean", "q_mean_abs"]),
        "",
        "## dE/d<q> vs beta",
        "",
        markdown_table(beta_rows, ["L", "Nf", "beta", "dE_dqmean", "abs_dE_dqmean"]),
    ]
    for L, nf in sorted({(r["L"], r["Nf"]) for r in beta_rows}):
        br = [r for r in beta_rows if r["L"] == L and r["Nf"] == nf]
        qr = [r for r in q_rows if r["L"] == L and r["Nf"] == nf]
        cr = [r for r in cumulative if r["L"] == L and r["Nf"] == nf]
        latest = max(br, key=lambda r: r["beta"])
        latest_q = [r for r in qr if r["beta"] == latest["beta"]]
        top = sorted(latest_q, key=lambda r: abs(r["E_q_contribution"]), reverse=True)[:5]
        support = sorted(r["q"] for r in latest_q if r["q_abs_weight_fraction"] >= 1e-3)
        vanishing = sorted(r["q"] for r in latest_q if not r["survives_after_pairing"])
        satur_beta = br[-1]["beta"]
        for prev, curr in zip(br, br[1:]):
            if abs(curr["E_total"] - prev["E_total"]) <= 0.01 * max(1.0, abs(curr["E_total"])):
                satur_beta = curr["beta"]
                break
        sat = min(br, key=lambda r: abs(r["beta"] - satur_beta))
        lines += [
            "", f"## System L={L}, Nf={nf}", "",
            "### Energy contribution by q", "",
            markdown_table(top, ["beta", "q", "E_q_contribution", "E_q_local", "q_weight_fraction"]),
            "",
            "### Cumulative energy by q_cut", "",
            markdown_table([r for r in cr if r["beta"] == latest["beta"]], ["q_cut", "E_cumulative", "delta_E_vs_full"]),
            "",
            f"- q values contributing most at beta={latest['beta']}: {', '.join(str(r['q']) for r in top)}",
            f"- Does q > L contribute? {'yes' if any(r['q'] > L and abs(r['E_q_contribution']) > 1e-6 for r in latest_q) else 'no'}",
            f"- Approximate saturation beta: {satur_beta}",
            f"- <q> at saturation: {sat['q_mean']:.8g}",
            f"- Does dE/d<q> approach zero? {'yes' if abs(latest['dE_dqmean']) < 1e-2 else 'not yet'}",
            f"- Effective q support at beta={latest['beta']} (>=0.1% absolute q weight): {support}",
            f"- q sectors that survive after pairing: {sorted(r['q'] for r in latest_q if r['survives_after_pairing'])}",
            f"- q sectors that vanish after pairing: {vanishing}",
            "",
            "### Main plots",
            "",
            f"- [E_q contribution](plots/L{L}_Nf{nf}_E_q_contribution_vs_q.png)",
            f"- [Cumulative energy](plots/L{L}_Nf{nf}_E_cumulative_vs_q.png)",
            f"- [dE/d<q>](plots/L{L}_Nf{nf}_dE_dqmean_vs_beta.png)",
            f"- [PMR-QMC versus exact ED](plots/L{L}_Nf{nf}_PMR_vs_ED.png)",
        ]
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "configs" / "q_diagnostics.json")
    parser.add_argument("--run-sampling", action="store_true")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results" / "q_diagnostics")
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    generated = args.results_dir / "generated_sampling_config.json"
    args.results_dir.mkdir(parents=True, exist_ok=True)
    metadata = generate_sampling_config(config, generated)
    if args.run_sampling:
        subprocess.run([sys.executable, str(ROOT / "run_experiment.py"), "--config", str(generated)], cwd=ROOT, check=True)

    q_rows, cumulative, word_rows, beta_base = [], [], [], []
    for meta in metadata:
        case_dir = ROOT / "outputs" / meta["label"]
        print(f"analyzing {case_dir.name}", flush=True)
        q_part, c_part, w_part, b_part = analyze_case(meta, case_dir, config.get("max_q_analysis"))
        q_rows.extend(q_part); cumulative.extend(c_part); word_rows.extend(w_part); beta_base.append(b_part)
    beta_rows = finite_differences(beta_base)
    ed_rows = [
        {
            "L": row["L"],
            "Nf": row["Nf"],
            "beta": row["beta"],
            "max_q_analysis": config.get("max_q_analysis", ""),
            "max_sampled_q": config.get("max_sampled_q", ""),
            "E_PMR_QMC": row["E_total"],
            "E_exact_ED": row["E_exact_ED"],
            "delta_E_PMR_minus_ED": row["delta_E_vs_ED"],
            "absolute_error": abs(row["delta_E_vs_ED"]),
            "relative_error": safe_div(abs(row["delta_E_vs_ED"]), abs(row["E_exact_ED"])),
        }
        for row in beta_rows
    ]
    write_csv(q_rows, args.results_dir / "q_summary.csv", Q_FIELDS)
    write_csv(cumulative, args.results_dir / "cumulative_energy_by_q.csv")
    write_csv(beta_rows, args.results_dir / "beta_derivatives.csv")
    write_csv(ed_rows, args.results_dir / "exact_diagonalization_comparison.csv")
    write_csv(word_rows, args.results_dir / "word_class_contributions.csv")
    make_plots(q_rows, cumulative, beta_rows, args.results_dir / "plots")
    write_report(config, q_rows, cumulative, beta_rows, args.results_dir / "report.md")
    print(args.results_dir / "report.md")


if __name__ == "__main__":
    main()
