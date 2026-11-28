#!/usr/bin/env python3
"""Run an isolated L=4 central-state-exclusion PMR-QMC experiment."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import sys
from pathlib import Path

import q_diagnostics
import run_experiment


ROOT = Path(__file__).resolve().parent
DEFAULT_OUT = ROOT / "outputs" / "central_state_exclusion_L4_Nf2_100k"
SOURCE_FILES = (
    "PMRQMC.cpp",
    "mainQMC.hpp",
    "divdiff.hpp",
    "parameters.hpp",
    "prepare.cpp",
    "hamiltonian.hpp",
    "experiment_config.hpp",
)


def make_isolated_source(build_src: Path, filter_enabled: bool) -> None:
    build_src.mkdir(parents=True, exist_ok=True)
    for name in SOURCE_FILES:
        shutil.copy2(ROOT / "src" / name, build_src / name)

    params_path = build_src / "parameters.hpp"
    params = params_path.read_text(encoding="ascii")
    filter_value = 1 if filter_enabled else 0
    params += f"\n#undef EXPERIMENT_EXCLUDE_CENTRAL_CROSSINGS\n#define EXPERIMENT_EXCLUDE_CENTRAL_CROSSINGS {filter_value}\n"
    params_path.write_text(params, encoding="ascii")

    qmc_path = build_src / "mainQMC.hpp"
    qmc = qmc_path.read_text(encoding="utf-8")
    counter_anchor = "unsigned long long accepted_fundamental_cycles = 0; // accepted cycle-completion moves"
    if qmc.count(counter_anchor) != 1:
        raise RuntimeError("Could not uniquely locate the global update counters.")
    qmc = qmc.replace(
        counter_anchor,
        counter_anchor + "\nunsigned long long central_filter_rejections = 0;\nunsigned long long central_crossing_measurements = 0;\nbool current_path_visits_both_central_states = false;",
        1,
    )
    trace_match = re.search(
        r"void build_state_trace\(const std::bitset<N>& start, int q, const int\* seq, std::vector<std::bitset<N>>& states\)\{.*?\n\}",
        qmc,
        flags=re.DOTALL,
    )
    if trace_match is None:
        raise RuntimeError("Could not locate build_state_trace() in isolated source.")
    helper = trace_match.group(0) + """

bool central_filter_allows(){
#if EXPERIMENT_EXCLUDE_CENTRAL_CROSSINGS
	if(current_path_visits_both_central_states){
		central_filter_rejections++;
		return false;
	}
#endif
	return true;
}
"""
    qmc = qmc[:trace_match.start()] + helper + qmc[trace_match.end():]

    replacements = [
        (
            "if(REALW(currD) != 0 && val(rng) < Metropolis(newWeight*Rfactor)){ // final accept",
            "if(central_filter_allows() && REALW(currD) != 0 && val(rng) < Metropolis(newWeight*Rfactor)){ // final accept",
        ),
        (
            "GetEnergies(); newWeight = UpdateWeightReplace(oldE,currEnergy); // update weight for new z\n\t\tif(val(rng) < Metropolis(newWeight)){ // accept",
            "GetEnergies(); newWeight = UpdateWeightReplace(oldE,currEnergy); // update weight for new z\n\t\tif(central_filter_allows() && val(rng) < Metropolis(newWeight)){ // accept",
        ),
        (
            "newWeight = UpdateWeight(); // propose spin flip\n\t\tif(val(rng) < Metropolis(newWeight)) { z = lattice; currWeight = newWeight;}",
            "newWeight = UpdateWeight(); // propose spin flip\n\t\tif(central_filter_allows() && val(rng) < Metropolis(newWeight)) { z = lattice; currWeight = newWeight;}",
        ),
    ]
    for old, new in replacements:
        if qmc.count(old) != 1:
            raise RuntimeError(f"Could not uniquely locate source patch anchor: {old!r}")
        qmc = qmc.replace(old, new, 1)

    csv_header_anchor = "H_local,N_signed_weight,N_abs_weight,currD_real"
    if qmc.count(csv_header_anchor) != 1:
        raise RuntimeError("Could not uniquely locate the measurement CSV header.")
    qmc = qmc.replace(csv_header_anchor, "H_local,N_signed_weight,N_abs_weight,H_offdiag,N_offdiag_signed_weight,currD_real", 1)
    row_anchor = "\t\t<< fabs(signed_weight * h_local) << \",\"\n\t\t<< std::real(currD) << \",\""
    if qmc.count(row_anchor) != 1:
        raise RuntimeError("Could not uniquely locate measurement CSV weight fields.")
    qmc = qmc.replace(
        row_anchor,
        "\t\t<< fabs(signed_weight * h_local) << \",\"\n\t\t<< h_offdiag << \",\"\n\t\t<< signed_weight * h_offdiag << \",\"\n\t\t<< std::real(currD) << \",\"",
        1,
    )
    signature_anchor = "void write_experiment_sample(double sgn, double h_local){"
    if qmc.count(signature_anchor) != 1:
        raise RuntimeError("Could not uniquely locate write_experiment_sample signature.")
    qmc = qmc.replace(signature_anchor, "void write_experiment_sample(double sgn, double h_local, double h_offdiag){", 1)
    measure_anchor = "write_experiment_sample(sgn, measure_H());"
    if qmc.count(measure_anchor) != 1:
        raise RuntimeError("Could not uniquely locate measurement call site.")
    qmc = qmc.replace(measure_anchor, "write_experiment_sample(sgn, measure_H(), measure_Hoffdiag());", 1)

    energies_anchor = "\tcurrD = currD_partial[0] = 1; // reset diagonal product and prefix products\n\tfor(int i=0;i<q;i++){ // walk through operator sequence"
    energies_update = """\tconst std::bitset<N> center_a("0101");
\tconst std::bitset<N> center_b("1010");
\tbool saw_center_a = false, saw_center_b = false;
\tauto record_central_state = [&](const std::bitset<N>& state){
\t\tif(state == center_a) saw_center_a = true;
\t\tif(state == center_b) saw_center_b = true;
\t};
\trecord_central_state(lattice);
\tcurrD = currD_partial[0] = 1; // reset diagonal product and prefix products
\tfor(int i=0;i<q;i++){ // walk through operator sequence""".replace("\\t", "\t")
    if qmc.count(energies_anchor) != 1:
        raise RuntimeError("Could not uniquely locate GetEnergies() path traversal.")
    qmc = qmc.replace(energies_anchor, energies_update, 1)
    op_anchor = "\t\tApplyOperator(Sq[i]); // update lattice to next z_i\n\t\tcurrD *= calc_d(Sq[i]);"
    if qmc.count(op_anchor) != 1:
        raise RuntimeError("Could not uniquely locate operator application in GetEnergies().")
    qmc = qmc.replace(
        op_anchor,
        "\t\tApplyOperator(Sq[i]); // update lattice to next z_i\n\t\trecord_central_state(lattice);\n\t\tcurrD *= calc_d(Sq[i]);",
        1,
    )
    end_energy_anchor = "\tEnergies[q] = CalcEnergy(); currEnergy = Energies[0]; // final energy + cache Ez0"
    if qmc.count(end_energy_anchor) != 1:
        raise RuntimeError("Could not uniquely locate final state in GetEnergies().")
    qmc = qmc.replace(
        end_energy_anchor,
        end_energy_anchor + "\n\trecord_central_state(lattice);\n\tcurrent_path_visits_both_central_states = saw_center_a && saw_center_b;",
        1,
    )

    sample_anchor = "void write_experiment_sample(double sgn, double h_local, double h_offdiag){\n\tif(experiment_trace_count >= EXPERIMENT_MAX_Q_SAMPLES) return;"
    if qmc.count(sample_anchor) != 1:
        raise RuntimeError("Could not uniquely locate write_experiment_sample() in isolated source.")
    qmc = qmc.replace(
        sample_anchor,
        sample_anchor + "\n\tif(current_path_visits_both_central_states) central_crossing_measurements++;",
        1,
    )
    qmc_path.write_text(qmc, encoding="utf-8")

    driver = build_src / "PMRQMC.cpp"
    main = driver.read_text(encoding="utf-8")
    anchor = "\tprint_true_loop_acceptance_rates(static_cast<unsigned long long>(steps), true);\n"
    if main.count(anchor) != 1:
        raise RuntimeError("Could not locate final acceptance summary in isolated PMRQMC.cpp.")
    main = main.replace(
        anchor,
        anchor + '\tstd::cout << "central_filter_rejections = " << central_filter_rejections << std::endl;\n'
        '\tstd::cout << "central_crossing_measurements = " << central_crossing_measurements << std::endl;\n',
        1,
    )
    driver.write_text(main, encoding="utf-8")


def jackknife_ratio(rows: list[dict], blocks: int = 50) -> float:
    if len(rows) < blocks * 2:
        return math.nan
    z_total = sum(row["signed_weight"] for row in rows)
    n_total = sum(row["N_signed_weight"] for row in rows)
    estimates = []
    for block in range(blocks):
        lo = len(rows) * block // blocks
        hi = len(rows) * (block + 1) // blocks
        block_z = sum(row["signed_weight"] for row in rows[lo:hi])
        block_n = sum(row["N_signed_weight"] for row in rows[lo:hi])
        denom = z_total - block_z
        if denom == 0:
            return math.nan
        estimates.append((n_total - block_n) / denom)
    mean = sum(estimates) / blocks
    return math.sqrt((blocks - 1) / blocks * sum((value - mean) ** 2 for value in estimates))


def run_streamed_case(case: run_experiment.ExperimentCase, expected_samples: int) -> dict:
    case_dir = run_experiment.OUTPUTS / case.label
    case_dir.mkdir(parents=True, exist_ok=True)
    run_experiment.write_experiment_config(case, case_dir)
    run_experiment.patch_parameters(case)
    run_experiment.write_hamiltonian_file(case)
    run_experiment.compile_case(case)
    raw_output = case_dir / "raw_output.txt"
    run_experiment.run_command(
        [str(run_experiment.SRC / "PMRQMC.exe")],
        cwd=case_dir,
        stdout_path=raw_output,
    )
    run_experiment.summarize_raw_output(raw_output, case_dir / "summary.txt", case)

    blocks = 50
    block_z = [0.0] * blocks
    block_n = [0.0] * blocks
    block_offdiag_n = [0.0] * blocks
    count = 0
    total_z = total_n = total_offdiag_n = sum_sign = sum_q = 0.0
    with (case_dir / "experiment_samples.csv").open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            idx = count
            count += 1
            z = float(row["signed_weight"])
            n = float(row["N_signed_weight"])
            offdiag_n = float(row["N_offdiag_signed_weight"])
            total_z += z
            total_n += n
            total_offdiag_n += offdiag_n
            sum_sign += float(row["sign"])
            sum_q += int(row["q"])
            block = min(blocks - 1, idx * blocks // expected_samples)
            block_z[block] += z
            block_n[block] += n
            block_offdiag_n[block] += offdiag_n

    if count != expected_samples:
        raise RuntimeError(f"Expected {expected_samples} measurements, found {count} in {case.label}.")
    leave_one_out = []
    offdiag_leave_one_out = []
    for z, n in zip(block_z, block_n):
        if total_z == z:
            raise RuntimeError(f"Zero signed-weight denominator after deleting a block in {case.label}.")
        leave_one_out.append((total_n - n) / (total_z - z))
    for z, n in zip(block_z, block_offdiag_n):
        offdiag_leave_one_out.append((total_offdiag_n - n) / (total_z - z))
    loo_mean = sum(leave_one_out) / blocks
    jackknife_se = math.sqrt(
        (blocks - 1) / blocks * sum((value - loo_mean) ** 2 for value in leave_one_out)
    )
    offdiag_loo_mean = sum(offdiag_leave_one_out) / blocks
    offdiag_jackknife_se = math.sqrt(
        (blocks - 1) / blocks * sum((value - offdiag_loo_mean) ** 2 for value in offdiag_leave_one_out)
    )
    raw = raw_output.read_text(encoding="utf-8", errors="replace")
    rejection_match = re.search(r"central_filter_rejections\s*=\s*(\d+)", raw)
    crossing_match = re.search(r"central_crossing_measurements\s*=\s*(\d+)", raw)
    energy = total_n / total_z if total_z else math.nan
    exact = q_diagnostics.exact_energy(4, 2, case.beta, 1.0, 1.0)
    return {
        "L": 4,
        "Nf": 2,
        "beta": case.beta,
        "measurements": count,
        "tsteps": case.tsteps,
        "mean_sign": sum_sign / count,
        "mean_q": sum_q / count,
        "central_crossing_measurements": int(crossing_match.group(1)) if crossing_match else -1,
        "central_filter_rejections": int(rejection_match.group(1)) if rejection_match else -1,
        "E_PMRQMC": energy,
        "E_offdiag": total_offdiag_n / total_z if total_z else math.nan,
        "E_offdiag_jackknife_se_50_blocks": offdiag_jackknife_se,
        "E_exact_ED": exact,
        "delta_E": energy - exact,
        "jackknife_se_50_blocks": jackknife_se,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=100_000, help="Total measurements across beta values.")
    parser.add_argument("--betas", type=float, nargs="+", default=[1.0, 3.0, 5.0])
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--tsteps", type=int, default=10_000, help="Thermalization updates per beta; minimum 10,000.")
    parser.add_argument("--no-filter", action="store_true", help="Run the matched control without central-state exclusion.")
    args = parser.parse_args()
    if args.samples < len(args.betas) or any(beta <= 0 for beta in args.betas) or args.tsteps < 10_000:
        parser.error("samples must cover every beta, beta values must be positive, and tsteps must be at least 10,000")

    counts = [args.samples // len(args.betas)] * len(args.betas)
    for i in range(args.samples % len(args.betas)):
        counts[i] += 1
    out_dir = args.out_dir.resolve()
    msys_gxx = Path(r"C:\msys64\mingw64\bin")
    if msys_gxx.is_dir():
        os.environ["PATH"] = str(msys_gxx) + os.pathsep + os.environ.get("PATH", "")
    build_src = out_dir / "isolated_src"
    samples_dir = out_dir / "samples"
    reports_dir = out_dir / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)
    filter_enabled = not args.no_filter
    make_isolated_source(build_src, filter_enabled)
    run_experiment.SRC = build_src
    run_experiment.OUTPUTS = samples_dir
    run_experiment.REPORTS = reports_dir

    config = {
        "system": {"L": 4, "Nf": 2},
        "betas": args.betas,
        "total_measurements": args.samples,
        "measurements_per_beta": counts,
        "tsteps_per_beta": args.tsteps,
        "t": 1.0,
        "v": 1.0,
        "qmax": 999,
        "filter": "exclude paths whose trace visits both 0101 and 1010" if filter_enabled else "disabled control",
        "source_variant": str(build_src),
    }
    (out_dir / "experiment_config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")

    results = []
    for beta, n_samples in zip(args.betas, counts):
        prefix = "central_exclusion" if filter_enabled else "central_control"
        label = f"{prefix}_L4_Nf2_beta{str(beta).replace('.', 'p')}_{n_samples}"
        case = run_experiment.ExperimentCase(
            label=label,
            mode="central_state_exclusion" if filter_enabled else "central_state_control",
            t_b=[1.0] * 4,
            v_b=[1.0] * 4,
            n_sites=4,
            target_particles=2,
            beta=beta,
            n_samples=n_samples,
            tsteps=args.tsteps,
            steps_per_measurement=5,
            max_q_samples=n_samples,
            max_sampled_q=999,
            enable_true_loop_updates=0,
            enable_multiset_cut_glue=0,
            multiset_cut_glue_depth_max=2,
        )
        mode_label = "central-filter" if filter_enabled else "unfiltered-control"
        print(f"[{mode_label}] beta={beta:g}, measurements={n_samples}, Tsteps={args.tsteps}", flush=True)
        results.append(run_streamed_case(case, n_samples))

    fields = list(results[0])
    with (reports_dir / "central_state_exclusion_vs_ED.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)
    lines = [
        "# Central-State Filter/Control Run: L=4, Nf=2",
        "",
        f"Total measurements: {sum(row['measurements'] for row in results):,}.",
        f"Thermalization: {args.tsteps:,} update steps per beta.",
        "Filter enabled: rejects candidates whose trace visits both `0101` and `1010`." if filter_enabled else "Filter disabled: ordinary PMR-QMC updates; central crossings are counted for comparison.",
        "The main source tree and its default build are not modified by this experiment.",
        "",
        "| beta | samples | Tsteps | mean sign | <q> | samples with both centers | rejected proposals | E(PMR-QMC) | E(offdiag) | offdiag SE | E(ED) | delta E |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in results:
        lines.append(
            "| {beta:g} | {measurements:,} | {tsteps:,} | {mean_sign:.6f} | {mean_q:.4f} | {central_crossing_measurements} | {central_filter_rejections} | {E_PMRQMC:.9f} | {E_offdiag:.9f} | {E_offdiag_jackknife_se_50_blocks:.3g} | {E_exact_ED:.9f} | {delta_E:+.6g} |".format(**row)
        )
    lines.extend(
        [
            "",
            "## Interpretation and caveat",
            "",
            "A forbidden proposal is rejected at the update stage; the chain remains at its current allowed configuration and proceeds. Measurements are not silently discarded. Exact cancellation of the removed class in the partition-weight sum does not establish cancellation in the energy numerator, so the ED comparison is the key correctness check." if filter_enabled else "This is the matched ordinary-sampling control. Its energy and sign are compared with the filtered run at the same beta and measurement count.",
            "",
            "The central-state flags are accumulated during the existing `GetEnergies()` trace pass. The final membership check is O(1); arbitrary sequence edits still require the existing O(q) energy/trace traversal.",
            "",
            "## Artifacts",
            "",
            "- `central_state_exclusion_vs_ED.csv`",
            "- `../experiment_config.json`",
            "- `../samples/` contains streamed per-beta samples and raw PMR-QMC output.",
            "- `../isolated_src/` is the isolated build; the regular `src/` was not edited.",
        ]
    )
    report_path = reports_dir / "report.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report_path)
    for row in results:
        print(row)


if __name__ == "__main__":
    main()
