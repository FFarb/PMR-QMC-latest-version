import csv
import re
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from run_experiment import ExperimentCase, compile_case, format_array, patch_parameters, write_hamiltonian_file


ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
OUTPUTS = ROOT / "outputs"


@dataclass
class ScalingRun:
    label: str
    samples: int


def write_experiment_config(case: ExperimentCase, case_dir: Path) -> None:
    text = "\n".join(
        [
            "#pragma once",
            f'#define EXPERIMENT_MODE_NAME "{case.mode}"',
            f'#define EXPERIMENT_T_PARAMS "{format_array(case.t_b)}"',
            f'#define EXPERIMENT_V_PARAMS "{format_array(case.v_b)}"',
            f'#define EXPERIMENT_TRACE_FILENAME "{(case_dir / "experiment_samples.csv").as_posix()}"',
            "#define EXPERIMENT_TARGET_PARTICLES 2",
            f"#define EXPERIMENT_MAX_Q_SAMPLES {case.max_q_samples}ULL",
            "",
        ]
    )
    (SRC / "experiment_config.hpp").write_text(text, encoding="ascii")


def run_command(command: list[str], cwd: Path, stdout_path: Path | None = None) -> None:
    if stdout_path is None:
        subprocess.run(command, cwd=cwd, check=True)
        return
    with stdout_path.open("w", encoding="utf-8") as handle:
        subprocess.run(command, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT, check=True)


def summarize_raw(raw_path: Path) -> dict[str, str]:
    raw = raw_path.read_text(encoding="utf-8", errors="replace")
    out = {}
    for key, pattern in [
        ("mean_sample_sign", r"mean\(sgn\(W\)\)\s*=\s*([-+0-9.eE]+)"),
        ("mean_q", r"mean\(q\)\s*=\s*([-+0-9.eE]+)"),
        ("max_q", r"max\(q\)\s*=\s*([-+0-9.eE]+)"),
        ("wall_time_sec", r"wall-clock cpu time\s*=\s*([-+0-9.eE]+)"),
    ]:
        match = re.search(pattern, raw)
        out[key] = match.group(1) if match else ""
    return out


def build_path_counts(sample_csv: Path, path_counts_csv: Path) -> int:
    counts: dict[tuple[int, str, str], int] = defaultdict(int)
    with sample_csv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            counts[(int(row["q"]), row["x0"], row["sq"])] += 1
    with path_counts_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["q", "x0", "sq", "measurement_count"])
        for (q, x0, sq), count in sorted(counts.items(), key=lambda item: (item[0][0], item[0][1], item[0][2])):
            writer.writerow([q, x0, sq, count])
    return len(counts)


def run_case(item: ScalingRun) -> dict[str, str]:
    case = ExperimentCase(
        label=item.label,
        mode="uniform_t_uniform_v",
        t_b=[1.0, 1.0, 1.0, 1.0],
        v_b=[1.0, 1.0, 1.0, 1.0],
        beta=2.0,
        n_samples=item.samples,
        tsteps=2000,
        steps_per_measurement=5,
        max_q_samples=item.samples,
        enable_true_loop_updates=0,
        enable_multiset_cut_glue=0,
        multiset_cut_glue_depth_max=2,
    )
    case_dir = OUTPUTS / item.label
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    write_experiment_config(case, case_dir)
    patch_parameters(case)
    write_hamiltonian_file(case)
    compile_case()
    raw_output = case_dir / "raw_output.txt"
    run_command([str(SRC / "PMRQMC.exe")], cwd=case_dir, stdout_path=raw_output)
    path_rows = build_path_counts(case_dir / "experiment_samples.csv", case_dir / "path_measurement_counts_sorted_by_q.csv")
    summary = summarize_raw(raw_output)
    summary.update({"label": item.label, "samples": str(item.samples), "path_rows": str(path_rows)})
    return summary


def main() -> None:
    runs = [
        ScalingRun("uniform_t_uniform_v_beta2_100k", 100_000),
        ScalingRun("uniform_t_uniform_v_beta2_5m", 5_000_000),
        ScalingRun("uniform_t_uniform_v_beta2_10m", 10_000_000),
    ]
    rows = []
    for item in runs:
        rows.append(run_case(item))
        print(rows[-1])
    summary_path = OUTPUTS / "beta2_scaling_qmc_summary.csv"
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        fields = ["label", "samples", "mean_sample_sign", "mean_q", "max_q", "wall_time_sec", "path_rows"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(summary_path)


if __name__ == "__main__":
    main()
