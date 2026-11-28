#!/usr/bin/env python3
"""Run isolated unwrapped-S central-filter PMR-QMC sweeps and compare with ED."""

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

import q_diagnostics
import run_experiment as runner


ROOT = Path(__file__).resolve().parent
SOURCE_FILES = ("PMRQMC.cpp", "mainQMC.hpp", "divdiff.hpp", "parameters.hpp",
                "prepare.cpp", "hamiltonian.hpp", "experiment_config.hpp")


def isolated_source(dst: Path) -> None:
    dst.mkdir(parents=True, exist_ok=True)
    for name in SOURCE_FILES:
        shutil.copy2(ROOT / "src" / name, dst / name)


def summarize_case(case: runner.ExperimentCase, case_dir: Path, elapsed: float) -> dict:
    blocks = 50
    block_sign = [0.0] * blocks
    block_signed_h = [0.0] * blocks
    block_count = [0] * blocks
    count = 0
    total_signed_h = total_sign = total_q = 0.0
    sample_path = case_dir / "experiment_samples.csv"
    with sample_path.open("r", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            sign = float(row["sign"])
            h_local = float(row["H_local"])
            q = int(row["q"])
            block = min(blocks - 1, count * blocks // case.n_samples)
            block_sign[block] += sign
            block_signed_h[block] += sign * h_local
            block_count[block] += 1
            total_signed_h += sign * h_local
            total_sign += sign
            total_q += q
            count += 1
    if count != case.n_samples:
        raise RuntimeError(f"{case.label}: expected {case.n_samples} rows, got {count}.")
    if total_sign == 0:
        raise RuntimeError(f"{case.label}: zero average-sign denominator.")

    mean_sign = total_sign / count
    sign_bins = [x / n for x, n in zip(block_sign, block_count)]
    sign_mean = sum(sign_bins) / blocks
    sign_se = math.sqrt(sum((x-sign_mean)**2 for x in sign_bins) / (blocks*(blocks-1)))
    loo_e = [(total_signed_h-h)/(total_sign-s)
             for s, h in zip(block_sign, block_signed_h) if total_sign != s]
    if len(loo_e) != blocks:
        raise RuntimeError(f"{case.label}: zero leave-one-block-out denominator.")
    loo_mean = sum(loo_e) / blocks
    energy_se = math.sqrt((blocks-1)/blocks * sum((x-loo_mean)**2 for x in loo_e))
    energy = total_signed_h / total_sign
    exact = q_diagnostics.exact_energy(case.n_sites, case.target_particles, case.beta, 1.0, 1.0)

    raw_path = case_dir / "raw_output.txt"
    raw = raw_path.read_text(encoding="utf-8", errors="replace")
    veto = re.search(r"Central filter vetoes:\s*(\d+)/(\d+) filter evaluations", raw)
    cpu = re.search(r"wall-clock cpu time\s*=\s*([0-9.eE+-]+)", raw)
    raw_energy = re.search(r"Observable #1: H\s+mean\(O\) =\s*([-+0-9.eE]+)", raw)
    return {
        "L": case.n_sites, "Nf": case.target_particles, "beta": case.beta,
        "filter": case.mode, "samples": count, "thermalization_updates": case.tsteps,
        "mean_sign": mean_sign, "mean_sign_se_50_blocks": sign_se,
        "mean_q": total_q/count, "E_QMC": energy, "E_QMC_se_jackknife": energy_se,
        "E_QMC_builtin": float(raw_energy.group(1)) if raw_energy else math.nan,
        "E_ED": exact, "delta_E": energy-exact, "runtime_wall_seconds": elapsed,
        "runtime_cpu_seconds": float(cpu.group(1)) if cpu else math.nan,
        "filter_vetoes": int(veto.group(1)) if veto else -1,
        "filter_evaluations": int(veto.group(2)) if veto else -1,
        "raw_output": str(raw_path), "samples_file": str(sample_path),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-levels", type=int, nargs="+", default=[100_000, 300_000, 500_000],
                        help="Measurements per run at each requested scale.")
    parser.add_argument("--betas", type=float, nargs="+", default=[1.0, 3.0, 5.0, 7.0])
    parser.add_argument("--lengths", type=int, nargs="+", default=[4, 6, 8])
    parser.add_argument("--occupancies", choices=["two", "two_and_holes"], default="two",
                        help="Run Nf=2 only, or both Nf=2 and Nf=L-2 sectors.")
    parser.add_argument("--tsteps", type=int, default=10_000)
    parser.add_argument("--no-control", action="store_true", help="Skip matched runs without the filter.")
    parser.add_argument("--analyze-existing", action="store_true",
                        help="Recompute metrics from existing CSVs without rerunning PMR-QMC.")
    parser.add_argument("--reuse-filtered-100k", type=Path,
                        default=ROOT / "outputs" / "unwrapped_central_filter_L4-8_Nf2_100k")
    parser.add_argument("--out-dir", type=Path,
                        default=ROOT / "outputs" / "central_filter_scaling_L4-8_Nf2")
    args = parser.parse_args()
    if any(n < 50 for n in args.sample_levels) or args.tsteps < 0 or any(L not in (4, 6, 8) for L in args.lengths):
        parser.error("all sample levels must be >=50; lengths must be selected from 4, 6, 8; tsteps must be nonnegative")
    occupancies = {L: ([2, L-2] if args.occupancies == "two_and_holes" else [2]) for L in args.lengths}

    out_dir = args.out_dir.resolve()
    build_src = out_dir / "isolated_src"
    runner.OUTPUTS = out_dir / "cases"
    runner.OUTPUTS.mkdir(parents=True, exist_ok=True)
    if not args.analyze_existing:
        build_src.mkdir(parents=True, exist_ok=True)
        isolated_source(build_src)
        runner.SRC = build_src
        os.environ["PATH"] = str(Path(r"C:\msys64\mingw64\bin")) + os.pathsep + \
            str(Path(r"C:\msys64\usr\bin")) + os.pathsep + os.environ.get("PATH", "")

    filter_modes = [("filtered", True)]
    if not args.no_control:
        filter_modes.append(("control", False))
    config = {
        "filters": [name for name, _ in filter_modes],
        "systems": [{"L": L, "Nf": nf} for L in args.lengths for nf in occupancies[L]],
        "betas": args.betas, "sample_levels_per_run": args.sample_levels,
        "thermalization_updates_per_run": args.tsteps,
        "t_bond_values": "all 1.0", "v_bond_values": "all 1.0",
        "qmax": "existing storage limit only; no extra q cutoff",
        "source_copy": str(build_src),
        "reused_filtered_100k_from": str(args.reuse_filtered_100k.resolve()),
    }
    (out_dir / "run_config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")

    prepare_built = False
    results = []
    old_metrics = {}
    if (out_dir / "metrics.csv").exists():
        with (out_dir / "metrics.csv").open("r", encoding="utf-8", newline="") as stream:
            old_metrics = {(r["filter"], int(r["L"]), int(r["Nf"]), float(r["beta"]), int(r["samples"])): r
                           for r in csv.DictReader(stream)}
    for filter_name, filter_enabled in filter_modes:
        for length in args.lengths:
          for target_particles in occupancies[length]:
            for beta in args.betas:
                for sample_count in args.sample_levels:
                    tag = str(beta).replace(".", "p")
                    prefix = "unwrapped_filter" if filter_enabled else "unfiltered_control"
                    label = f"{prefix}_L{length}_Nf{target_particles}_beta{tag}_{sample_count}"
                    case = runner.ExperimentCase(
                        label=label, mode="unwrapped_central_filter" if filter_enabled else "unfiltered_control",
                        t_b=[1.0]*length, v_b=[1.0]*length, n_sites=length, target_particles=target_particles,
                        beta=beta, n_samples=sample_count, tsteps=args.tsteps,
                        steps_per_measurement=5, max_q_samples=sample_count, max_sampled_q=None,
                        enable_true_loop_updates=0, enable_multiset_cut_glue=0,
                        multiset_cut_glue_depth_max=2,
                    )
                    case_dir = runner.OUTPUTS / label
                    reused = False
                    if filter_enabled and sample_count == 100_000 and target_particles == 2:
                        old_dir = args.reuse_filtered_100k.resolve() / "cases" / label
                        if (old_dir / "experiment_samples.csv").exists():
                            case_dir = old_dir
                            reused = True
                    sample_csv = case_dir / "experiment_samples.csv"
                    complete = False
                    if sample_csv.exists():
                        with sample_csv.open("r", encoding="utf-8", newline="") as stream:
                            complete = sum(1 for _ in csv.DictReader(stream)) == sample_count

                    if not args.analyze_existing and not complete:
                        case_dir.mkdir(parents=True, exist_ok=True)
                        runner.write_experiment_config(case, case_dir)
                        runner.patch_parameters(case)
                        runner.write_hamiltonian_file(case)
                        start = time.perf_counter()
                        if not prepare_built:
                            runner.run_command(["g++", "-O2", "-std=c++17", "-o", "prepare.exe", "prepare.cpp"], cwd=runner.SRC)
                            prepare_built = True
                        runner.run_command([str(runner.SRC / "prepare.exe"), runner.hamiltonian_filename(case)], cwd=runner.SRC)
                        flags = ["-DENABLE_CENTRAL_STATE_FILTER=1"] if filter_enabled else []
                        runner.run_command(["g++", "-O2", "-std=c++17", *flags,
                                            "-o", "PMRQMC.exe", "PMRQMC.cpp"], cwd=runner.SRC)
                        runner.run_command([str(runner.SRC / "PMRQMC.exe")], cwd=case_dir,
                                           stdout_path=case_dir / "raw_output.txt")
                        runner.summarize_raw_output(case_dir / "raw_output.txt", case_dir / "summary.txt", case)
                        elapsed = time.perf_counter() - start
                    else:
                        key = (filter_name, length, target_particles, beta, sample_count)
                        if reused:
                            key = ("filtered", length, target_particles, beta, sample_count)
                        elapsed = float(old_metrics.get(key, {}).get("runtime_wall_seconds", "nan"))

                    result = summarize_case(case, case_dir, elapsed)
                    result["filter"] = filter_name
                    result["samples_file"] = str(sample_csv)
                    results.append(result)
                    print(f"[done] {filter_name} L={length} beta={beta:g} n={sample_count}: "
                          f"sign={result['mean_sign']:.6f}, E={result['E_QMC']:.8f} +/- "
                          f"{result['E_QMC_se_jackknife']:.3g}, ED={result['E_ED']:.8f}", flush=True)
                    with (out_dir / "metrics.csv").open("w", newline="", encoding="utf-8") as stream:
                        writer = csv.DictWriter(stream, fieldnames=list(results[0]))
                        writer.writeheader()
                        writer.writerows(results)

    lines = ["# Central-Filter Scaling and Unfiltered Controls", "",
             f"Systems: " + ", ".join(f"L={L}, Nf={nf}" for L in args.lengths for nf in occupancies[L]) +
             f". Betas: {', '.join(map(str,args.betas))}.",
             f"Sample levels per run: {', '.join(f'{n:,}' for n in args.sample_levels)}; thermalization updates per run: {args.tsteps:,}.",
             "Hamiltonian: uniform periodic spinless-fermion ring, t_i=v_i=1.0. No additional q cutoff was set.",
             "", "| Filter | L | beta | samples | average sign +/- block SE | <q> | E_QMC +/- jackknife SE | built-in H | E_ED | delta E | vetoes | wall s |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for row in results:
        lines.append(f"| {row['filter']} | {row['L']} | {row['beta']:g} | {row['samples']:,} | "
                     f"{row['mean_sign']:.6f} +/- {row['mean_sign_se_50_blocks']:.3g} | {row['mean_q']:.3f} | "
                     f"{row['E_QMC']:.9f} +/- {row['E_QMC_se_jackknife']:.3g} | {row['E_QMC_builtin']:.9f} | {row['E_ED']:.9f} | "
                     f"{row['delta_E']:+.5g} | {row['filter_vetoes']} | {row['runtime_wall_seconds']:.1f} |")
    lines.extend(["", "Energy uses the PMR-QMC sample estimator `sum(sign * H_local) / sum(sign)`. `H_local` is already sampled from the |W|-weighted Markov chain; multiplying by `signed_weight` again would double-weight samples.",
                  "Raw sample CSV and run logs are in `cases/`; the machine-readable summary is `metrics.csv`.",
                  "`E_QMC_builtin` independently records the executable's built-in H estimator. Errors use 50 contiguous blocks and may not capture long autocorrelation times.",
                  "Old unfiltered runs were not available as a complete matched set for all requested L and beta values; the control rows here are newly sampled with the filter disabled.", ""])
    (out_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"[report] {out_dir / 'report.md'}")


if __name__ == "__main__":
    main()
