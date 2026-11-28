import argparse
import csv
import itertools
import json
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from html import escape
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
OUTPUTS = ROOT / "outputs"
REPORTS = ROOT / "reports"
CONFIGS = ROOT / "configs"

AGG_FIELDS = [
    "mode",
    "label",
    "q",
    "sign_label",
    "sq",
    "sample_count",
    "fraction_within_q",
    "total_signed_weight",
    "mean_signed_weight",
    "mean_abs_weight",
    "mean_wrap_bond_uses",
    "x0_histogram",
    "t_parameters",
    "v_parameters",
]

MEASUREMENT_FIELDS = [
    "sample_id",
    "q",
    "x0",
    "sq",
    "sign",
    "abs_weight",
    "signed_weight",
    "H_local",
    "N_signed_weight",
    "N_abs_weight",
    "currD_real",
    "currD_imag",
    "wrap_bond_uses",
    "mode",
    "t_params",
    "v_params",
]

PATH_COUNT_FIELDS = [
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
    "total_N_signed_weight",
    "mean_N_signed_weight",
    "total_N_abs_weight",
    "mean_N_abs_weight",
    "mean_wrap_bond_uses",
    "mode",
    "t_parameters",
    "v_parameters",
]


@dataclass
class ExperimentCase:
    label: str
    mode: str
    t_b: list[float]
    v_b: list[float]
    n_sites: int
    target_particles: int
    beta: float
    n_samples: int
    tsteps: int
    steps_per_measurement: int
    max_q_samples: int
    max_sampled_q: int | None
    enable_true_loop_updates: int
    enable_multiset_cut_glue: int
    multiset_cut_glue_depth_max: int


def load_config(path: Path) -> tuple[dict, list[ExperimentCase]]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    defaults = raw.get("defaults", {})
    cases: list[ExperimentCase] = []
    for item in raw["cases"]:
        merged = dict(defaults)
        merged.update(item)
        cases.append(
            ExperimentCase(
                label=merged["label"],
                mode=merged["mode"],
                t_b=[float(x) for x in merged["t_b"]],
                v_b=[float(x) for x in merged["v_b"]],
                n_sites=int(merged.get("n_sites", 4)),
                target_particles=int(merged.get("target_particles", 2)),
                beta=float(merged.get("beta", 4.0)),
                n_samples=int(merged.get("n_samples", 4000)),
                tsteps=int(merged.get("tsteps", 2000)),
                steps_per_measurement=int(merged.get("steps_per_measurement", 5)),
                max_q_samples=int(merged.get("max_q_samples", 4000)),
                max_sampled_q=int(merged["max_sampled_q"]) if "max_sampled_q" in merged else None,
                enable_true_loop_updates=int(merged.get("enable_true_loop_updates", 0)),
                enable_multiset_cut_glue=int(merged.get("enable_multiset_cut_glue", 0)),
                multiset_cut_glue_depth_max=int(merged.get("multiset_cut_glue_depth_max", 2)),
            )
        )
    return raw, cases


def format_array(values: list[float]) -> str:
    return "[" + ",".join(f"{value:.12g}" for value in values) + "]"


def write_experiment_config(case: ExperimentCase, case_dir: Path) -> None:
    text = "\n".join(
        [
            "#pragma once",
            f'#define EXPERIMENT_MODE_NAME "{case.mode}"',
            f'#define EXPERIMENT_T_PARAMS "{format_array(case.t_b)}"',
            f'#define EXPERIMENT_V_PARAMS "{format_array(case.v_b)}"',
            f'#define EXPERIMENT_TRACE_FILENAME "{(case_dir / "experiment_samples.csv").as_posix()}"',
            f"#define EXPERIMENT_TARGET_PARTICLES {case.target_particles}",
            f"#define EXPERIMENT_MAX_Q_SAMPLES {case.max_q_samples}ULL",
            "",
        ]
    )
    (SRC / "experiment_config.hpp").write_text(text, encoding="ascii")


def patch_parameters(case: ExperimentCase) -> None:
    params = (SRC / "parameters.hpp").read_text(encoding="ascii")
    steps = max(case.n_samples * case.steps_per_measurement, 2500)
    replacements = {
        r"(?m)^\s*#define\s+Tsteps\s+\d+.*$": f"#define Tsteps {case.tsteps}               // number of Monte-Carlo initial equilibration updates",
        r"(?m)^\s*#define\s+steps\s+\d+.*$": f"#define steps  {steps}              // number of Monte-Carlo updates",
        r"(?m)^\s*#define\s+stepsPerMeasurement\s+\d+.*$": f"#define stepsPerMeasurement {case.steps_per_measurement}       // number of Monte-Carlo updates per measurement",
        r"(?m)^\s*#define\s+beta_default\s+[-0-9.]+.*$": f"#define beta_default   {case.beta:.12g}          // default inverse temperature (can be overridden at runtime)",
        r"(?m)^\s*#define\s+ENABLE_TRUE_LOOP_UPDATES\s+[01].*$": f"#define ENABLE_TRUE_LOOP_UPDATES {case.enable_true_loop_updates}     // 1: enable inner-loop reversal + loop-exchange updates in composite mode",
        r"(?m)^\s*#define\s+ENABLE_MULTISET_CUT_GLUE\s+[01].*$": f"#define ENABLE_MULTISET_CUT_GLUE {case.enable_multiset_cut_glue}     // 1: enable generalized cut-and-glue multistep update",
        r"(?m)^\s*#define\s+MULTISET_CUT_GLUE_DEPTH_MAX\s+\d+.*$": f"#define MULTISET_CUT_GLUE_DEPTH_MAX {case.multiset_cut_glue_depth_max}  // depth in do_multiset_cut_glue(depth_max)",
    }
    if case.max_sampled_q is not None:
        replacements[r"(?m)^\s*#define\s+qmax\s+\d+.*$"] = (
            f"#define qmax     {case.max_sampled_q + 1}                "
            f"// storage bound; sampled q is restricted to <= {case.max_sampled_q}"
        )
    for pattern, repl in replacements.items():
        params = re.sub(pattern, repl, params)
    (SRC / "parameters.hpp").write_text(params, encoding="ascii")


def hopping_terms_for_bond(i: int, j: int, t: float, n_sites: int, wrap: bool) -> list[str]:
    coeff = -0.5 * t
    if wrap:
        z_terms = " ".join(f"{site+1} Z" for site in range(i + 1, j))
        return [
            f"{coeff:.16g} {i+1} X {z_terms} {j+1} X",
            f"{coeff:.16g} {i+1} Y {z_terms} {j+1} Y",
        ]
    return [
        f"{coeff:.16g} {i+1} X {j+1} X",
        f"{coeff:.16g} {i+1} Y {j+1} Y",
    ]


def interaction_term_for_bond(i: int, j: int, v: float) -> str:
    coeff = 0.25 * v
    return f"{coeff:.16g} {i+1} Z {j+1} Z"


def write_hamiltonian_file(case: ExperimentCase) -> None:
    if len(case.t_b) != case.n_sites or len(case.v_b) != case.n_sites:
        raise ValueError(f"{case.label}: t_b and v_b must each have {case.n_sites} entries")
    bonds = [(i, i + 1, False) for i in range(case.n_sites - 1)]
    bonds.append((0, case.n_sites - 1, True))
    lines: list[str] = []
    for b, (i, j, wrap) in enumerate(bonds):
        lines.extend(hopping_terms_for_bond(i, j, case.t_b[b], case.n_sites, wrap))
        lines.append(interaction_term_for_bond(i, j, case.v_b[b]))
    (SRC / hamiltonian_filename(case)).write_text("\n".join(lines) + "\n", encoding="ascii")


def hamiltonian_filename(case: ExperimentCase) -> str:
    return f"tv_ring_{case.n_sites}site.txt"


def run_command(command: list[str], cwd: Path, stdout_path: Path | None = None) -> None:
    if stdout_path is None:
        subprocess.run(command, cwd=cwd, check=True)
        return
    with stdout_path.open("w", encoding="utf-8") as handle:
        subprocess.run(command, cwd=cwd, stdout=handle, stderr=subprocess.STDOUT, check=True)


def compile_case(case: ExperimentCase) -> None:
    run_command(["g++", "-O2", "-std=c++17", "-o", "prepare.exe", "prepare.cpp"], cwd=SRC)
    run_command([str(SRC / "prepare.exe"), hamiltonian_filename(case)], cwd=SRC)
    run_command(["g++", "-O2", "-std=c++17", "-o", "PMRQMC.exe", "PMRQMC.cpp"], cwd=SRC)


def parse_sq(raw: str) -> list[int]:
    text = raw.strip()[1:-1].strip()
    if not text:
        return []
    return [int(part) for part in text.split()]


def sq_to_text(sq_list: list[int]) -> str:
    return "[" + ", ".join(str(x) for x in sq_list) + "]"


def read_samples(sample_csv: Path) -> list[dict]:
    rows: list[dict] = []
    if not sample_csv.exists():
        return rows
    with sample_csv.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            row["sample_id"] = int(row["sample_id"])
            row["q"] = int(row["q"])
            row["sign"] = float(row["sign"])
            row["abs_weight"] = float(row["abs_weight"])
            row["signed_weight"] = float(row["signed_weight"])
            row["H_local"] = float(row.get("H_local", "nan"))
            row["N_signed_weight"] = float(row.get("N_signed_weight", "nan"))
            row["N_abs_weight"] = float(row.get("N_abs_weight", "nan"))
            row["currD_real"] = float(row["currD_real"])
            row["currD_imag"] = float(row["currD_imag"])
            row["wrap_bond_uses"] = int(row["wrap_bond_uses"])
            row["sq_list"] = parse_sq(row["sq"])
            rows.append(row)
    return rows


def summarize_raw_output(raw_path: Path, summary_path: Path, case: ExperimentCase) -> None:
    raw = raw_path.read_text(encoding="utf-8", errors="replace").splitlines()
    keep = []
    for pattern in ["Parameters:", "mean(sgn(W))", "mean(q)", "max(q)", "wall-clock cpu time"]:
        keep.extend(line for line in raw if pattern in line)
    text = "\n".join(
        [
            f"LABEL={case.label}",
            f"MODE={case.mode}",
            f"T_B={format_array(case.t_b)}",
            f"V_B={format_array(case.v_b)}",
            f"BETA={case.beta}",
            f"N_SAMPLES={case.n_samples}",
            "",
            *keep,
            "",
            "Last output lines:",
            *raw[-20:],
        ]
    )
    summary_path.write_text(text, encoding="utf-8")


def aggregate_sq_statistics(case: ExperimentCase, sample_rows: list[dict]) -> list[dict]:
    results: list[dict] = []
    for q in sorted({row["q"] for row in sample_rows}):
        q_rows = [row for row in sample_rows if row["q"] == q]
        total_q = len(q_rows)
        grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
        for row in q_rows:
            sign_label = "positive" if row["signed_weight"] > 0 else "negative" if row["signed_weight"] < 0 else "zero"
            grouped[(sq_to_text(row["sq_list"]), sign_label)].append(row)
        for (sq, sign_label), rows in sorted(grouped.items(), key=lambda item: (-len(item[1]), item[0][1], item[0][0])):
            count = len(rows)
            total_signed_weight = sum(row["signed_weight"] for row in rows)
            mean_signed_weight = total_signed_weight / count
            mean_abs_weight = sum(row["abs_weight"] for row in rows) / count
            mean_wrap = sum(row["wrap_bond_uses"] for row in rows) / count
            x0_counts = Counter(row["x0"] for row in rows)
            x0_hist = " | ".join(f"{state}:{freq}" for state, freq in sorted(x0_counts.items()))
            results.append(
                {
                    "mode": case.mode,
                    "label": case.label,
                    "q": q,
                    "sign_label": sign_label,
                    "sq": sq,
                    "sample_count": count,
                    "fraction_within_q": (count / total_q) if total_q else 0.0,
                    "total_signed_weight": total_signed_weight,
                    "mean_signed_weight": mean_signed_weight,
                    "mean_abs_weight": mean_abs_weight,
                    "mean_wrap_bond_uses": mean_wrap,
                    "x0_histogram": x0_hist,
                    "t_parameters": format_array(case.t_b),
                    "v_parameters": format_array(case.v_b),
                }
            )
    return results


def sorted_measurement_rows(sample_rows: list[dict]) -> list[dict]:
    return sorted(sample_rows, key=lambda row: (row["q"], row["sq_list"], row["x0"], row["sample_id"]))


def write_sorted_measurements(sample_rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MEASUREMENT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for row in sorted_measurement_rows(sample_rows):
            out = dict(row)
            out["sq"] = sq_to_text(row["sq_list"])
            writer.writerow(out)


def aggregate_path_counts(case: ExperimentCase, sample_rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[int, str, str], list[dict]] = defaultdict(list)
    for row in sample_rows:
        grouped[(row["q"], row["x0"], sq_to_text(row["sq_list"]))].append(row)
    results: list[dict] = []
    for (q, x0, sq), rows in sorted(grouped.items(), key=lambda item: (item[0][0], item[0][2], item[0][1])):
        count = len(rows)
        total_signed_weight = sum(row["signed_weight"] for row in rows)
        total_abs_weight = sum(row["abs_weight"] for row in rows)
        total_n_signed = sum(row["N_signed_weight"] for row in rows)
        total_n_abs = sum(row["N_abs_weight"] for row in rows)
        results.append(
            {
                "q": q,
                "x0": x0,
                "sq": sq,
                "measurement_count": count,
                "first_sample_id": min(row["sample_id"] for row in rows),
                "last_sample_id": max(row["sample_id"] for row in rows),
                "total_signed_weight": total_signed_weight,
                "mean_signed_weight": total_signed_weight / count,
                "total_abs_weight": total_abs_weight,
                "mean_abs_weight": total_abs_weight / count,
                "total_N_signed_weight": total_n_signed,
                "mean_N_signed_weight": total_n_signed / count,
                "total_N_abs_weight": total_n_abs,
                "mean_N_abs_weight": total_n_abs / count,
                "mean_wrap_bond_uses": sum(row["wrap_bond_uses"] for row in rows) / count,
                "mode": case.mode,
                "t_parameters": format_array(case.t_b),
                "v_parameters": format_array(case.v_b),
            }
        )
    return results


def write_path_counts(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PATH_COUNT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_aggregate_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=AGG_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def histogram_card(rows: list[dict], q: int, sign_label: str, card_id: str) -> str:
    filtered = [row for row in rows if row["q"] == q and row["sign_label"] == sign_label]
    color = "#d44b4b" if sign_label == "negative" else "#4b78d4"
    title = f"q = {q} {sign_label} Sq histogram"
    if not filtered:
        return f"<div class='card'><h3>{escape(title)}</h3><p>No Monte Carlo samples.</p></div>"
    max_count = max(row["sample_count"] for row in filtered)
    bars = []
    for row in filtered:
        width = max(2, int(100 * row["sample_count"] / max_count))
        bars.append(
            "<div class='hist-row'>"
            f"<div class='hist-sq'><code>{escape(row['sq'])}</code></div>"
            f"<div class='hist-bar-wrap'><div class='hist-bar' style='width:{width}%; background:{color};'></div></div>"
            f"<div class='hist-count'>{row['sample_count']}</div>"
            "</div>"
        )
    return f"<div class='card' id='{escape(card_id)}'><h3>{escape(title)}</h3>{''.join(bars)}</div>"


def summary_card(case: ExperimentCase, rows: list[dict], sample_rows: list[dict]) -> str:
    total = len(sample_rows)
    q4 = sum(1 for row in sample_rows if row["q"] == 4)
    q6 = sum(1 for row in sample_rows if row["q"] == 6)
    neg = sum(1 for row in sample_rows if row["signed_weight"] < 0)
    pos = sum(1 for row in sample_rows if row["signed_weight"] > 0)
    return (
        "<div class='summary-grid'>"
        f"<div class='card'><h3>Case</h3><p>{escape(case.label)}</p><p>{escape(case.mode)}</p></div>"
        f"<div class='card'><h3>Parameters</h3><p>t = {escape(format_array(case.t_b))}</p><p>V = {escape(format_array(case.v_b))}</p></div>"
        f"<div class='card'><h3>Monte Carlo Samples</h3><p>Total q in {{4,6}}: {total}</p><p>q = 4: {q4}</p><p>q = 6: {q6}</p></div>"
        f"<div class='card'><h3>Sign Split</h3><p>Positive: {pos}</p><p>Negative: {neg}</p><p>Aggregated Sq rows: {len(rows)}</p></div>"
        "</div>"
    )


def table_html(rows: list[dict], q: int, table_id: str) -> str:
    filtered = [row for row in rows if row["q"] == q]
    headers = [
        "sign_label",
        "sq",
        "sample_count",
        "fraction_within_q",
        "total_signed_weight",
        "mean_signed_weight",
        "mean_abs_weight",
        "mean_wrap_bond_uses",
        "x0_histogram",
        "t_parameters",
        "v_parameters",
    ]
    parts = [f"<div class='table-wrap'><h3>q = {q} aggregated Monte Carlo table</h3><div class='meta'>Rows: {len(filtered)}</div>"]
    parts.append(f"<table id='{escape(table_id)}'><thead><tr>")
    parts.extend(f"<th onclick=\"sortTable('{escape(table_id)}',{i})\">{escape(h)}</th>" for i, h in enumerate(headers))
    parts.append("</tr></thead><tbody>")
    for row in filtered:
        cls = "negative-row" if row["sign_label"] == "negative" else "positive-row"
        parts.append(f"<tr class='{cls}'>")
        parts.extend(f"<td><code>{escape(str(row[h]))}</code></td>" for h in headers)
        parts.append("</tr>")
    parts.append("</tbody></table></div>")
    return "".join(parts)


def report_html(case_data: dict[str, dict]) -> str:
    labels = list(case_data.keys())
    if not labels:
        return "<!doctype html><html><body><h1>Monte Carlo Sq Report</h1><p>No data.</p></body></html>"
    css = """
body{font-family:Segoe UI,Arial,sans-serif;margin:24px;background:#f4f1e8;color:#1f1f1b;}
h1{margin:0 0 10px 0;}
.sub{margin:0 0 20px 0;color:#5f5b50;}
.tabs{display:flex;flex-wrap:wrap;gap:10px;margin-bottom:18px;}
.tab-button{border:1px solid #bfb8aa;background:#ebe3d1;padding:10px 14px;cursor:pointer;font-weight:600;}
.tab-button.active{background:#185948;color:#fff;border-color:#185948;}
.tab-panel{display:none;}
.tab-panel.active{display:block;}
.summary-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:14px;margin-bottom:18px;}
.card{background:#fff;border:1px solid #d8d1c2;padding:14px;}
.card h3{margin:0 0 10px 0;}
.hist-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(480px,1fr));gap:16px;margin-bottom:18px;}
.hist-row{display:grid;grid-template-columns:minmax(180px,1.5fr) 1fr 50px;gap:10px;align-items:center;margin:8px 0;}
.hist-bar-wrap{background:#ece7da;height:18px;}
.hist-bar{height:18px;}
.hist-count{text-align:right;}
.hist-sq code{white-space:pre-wrap;font-size:12px;}
.table-wrap{background:#fff;border:1px solid #d8d1c2;padding:14px;overflow:auto;margin-bottom:18px;}
.meta{margin-bottom:10px;color:#5f5b50;}
table{border-collapse:collapse;width:100%;font-size:12px;background:#fff;}
th,td{border:1px solid #dad4c7;padding:7px 9px;vertical-align:top;}
th{background:#efe8d7;cursor:pointer;position:sticky;top:0;}
tr.negative-row{background:#ffe1e1;}
tr.positive-row{background:#dee8ff;}
code{font-family:Consolas,monospace;white-space:pre-wrap;}
"""
    js = """
function openTab(label){
  document.querySelectorAll('.tab-button').forEach(b=>b.classList.remove('active'));
  document.querySelectorAll('.tab-panel').forEach(p=>p.classList.remove('active'));
  document.getElementById('btn-'+label).classList.add('active');
  document.getElementById('panel-'+label).classList.add('active');
}
function sortTable(tableId,n){
  const table=document.getElementById(tableId);
  const rows=[...table.tBodies[0].rows];
  const asc=table.getAttribute('data-sort-col')!=n||table.getAttribute('data-sort-dir')!='asc';
  rows.sort((a,b)=>{
    const av=a.cells[n].innerText;
    const bv=b.cells[n].innerText;
    const an=parseFloat(av), bn=parseFloat(bv);
    if(!Number.isNaN(an)&&!Number.isNaN(bn)) return asc?an-bn:bn-an;
    return asc?av.localeCompare(bv):bv.localeCompare(av);
  });
  for(const row of rows) table.tBodies[0].appendChild(row);
  table.setAttribute('data-sort-col',n);
  table.setAttribute('data-sort-dir',asc?'asc':'desc');
}
"""
    parts = [
        "<!doctype html><html><head><meta charset='utf-8'><title>Monte Carlo Sq Report</title>",
        f"<style>{css}</style><script>{js}</script></head><body>",
        "<h1>Monte Carlo Sq Report</h1>",
        "<p class='sub'>Histograms are built from sampled operator strings directly. Red bars are negative-weight strings. Blue bars are positive-weight strings.</p>",
        "<div class='tabs'>",
    ]
    for i, label in enumerate(labels):
        active = " active" if i == 0 else ""
        safe = escape(label)
        parts.append(f"<button id='btn-{safe}' class='tab-button{active}' onclick=\"openTab('{safe}')\">{safe}</button>")
    parts.append("</div>")
    for i, label in enumerate(labels):
        active = " active" if i == 0 else ""
        safe = escape(label)
        case = case_data[label]["case"]
        agg_rows = case_data[label]["agg_rows"]
        sample_rows = case_data[label]["sample_rows"]
        parts.append(f"<section id='panel-{safe}' class='tab-panel{active}'>")
        parts.append(summary_card(case, agg_rows, sample_rows))
        parts.append("<div class='hist-grid'>")
        parts.append(histogram_card(agg_rows, 4, "negative", f"{label}-q4-neg"))
        parts.append(histogram_card(agg_rows, 4, "positive", f"{label}-q4-pos"))
        parts.append(histogram_card(agg_rows, 6, "negative", f"{label}-q6-neg"))
        parts.append(histogram_card(agg_rows, 6, "positive", f"{label}-q6-pos"))
        parts.append("</div>")
        parts.append(table_html(agg_rows, 4, f"{label}-q4-table"))
        parts.append(table_html(agg_rows, 6, f"{label}-q6-table"))
        parts.append("</section>")
    parts.append("</body></html>")
    return "".join(parts)


def run_once(case: ExperimentCase, case_dir: Path) -> tuple[list[dict], Path]:
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    write_experiment_config(case, case_dir)
    patch_parameters(case)
    write_hamiltonian_file(case)
    compile_case(case)
    raw_output = case_dir / "raw_output.txt"
    run_command([str(SRC / "PMRQMC.exe")], cwd=case_dir, stdout_path=raw_output)
    summarize_raw_output(raw_output, case_dir / "summary.txt", case)
    return read_samples(case_dir / "experiment_samples.csv"), raw_output


def ensure_q_samples(case: ExperimentCase, case_dir: Path) -> list[dict]:
    current = case
    for _ in range(3):
        sample_rows, _ = run_once(current, case_dir)
        if sample_rows:
            return sample_rows
        current = replace(
            current,
            n_samples=current.n_samples * 4,
            max_q_samples=current.max_q_samples * 4,
        )
    return sample_rows


def run_case(case: ExperimentCase) -> dict:
    case_dir = OUTPUTS / case.label
    sample_rows = ensure_q_samples(case, case_dir)
    agg_rows = aggregate_sq_statistics(case, sample_rows)
    path_rows = aggregate_path_counts(case, sample_rows)
    write_sorted_measurements(sample_rows, case_dir / "all_measurements_sorted_by_q.csv")
    write_path_counts(path_rows, case_dir / "path_measurement_counts_sorted_by_q.csv")
    agg_csv = case_dir / "sq_monte_carlo_statistics.csv"
    write_aggregate_csv(agg_rows, agg_csv)
    single_html = case_dir / "comparison_report.html"
    single_data = {case.label: {"case": case, "agg_rows": agg_rows, "sample_rows": sample_rows}}
    single_html.write_text(report_html(single_data), encoding="utf-8")
    return {"case": case, "agg_rows": agg_rows, "sample_rows": sample_rows}


def write_combined_outputs(case_data: dict[str, dict]) -> None:
    REPORTS.mkdir(parents=True, exist_ok=True)
    all_rows = [row for item in case_data.values() for row in item["agg_rows"]]
    combined_csv = REPORTS / "combined_sq_monte_carlo_statistics.csv"
    write_aggregate_csv(all_rows, combined_csv)
    (REPORTS / "combined_report.html").write_text(report_html(case_data), encoding="utf-8")


def pattern_rank_tuple(values: list[int]) -> tuple[int, ...]:
    unique_sorted = sorted(set(values))
    rank_map = {value: idx + 1 for idx, value in enumerate(unique_sorted)}
    return tuple(rank_map[value] for value in values)


def all_order_patterns() -> list[tuple[int, ...]]:
    patterns = {pattern_rank_tuple(list(p)) for p in itertools.product(range(1, 5), repeat=4)}
    return sorted(patterns)


def values_from_pattern(pattern: tuple[int, ...]) -> list[int]:
    return list(pattern)


def pattern_label(prefix: str, pattern: tuple[int, ...]) -> str:
    rel = "=".join(str(pattern[0:1][0]) for _ in [])
    pieces = [str(pattern[0])]
    for prev, curr in zip(pattern, pattern[1:]):
        pieces.append(("=" if curr == prev else "<") + str(curr))
    return prefix + "_" + "".join(pieces)


def pattern_text(pattern: tuple[int, ...]) -> str:
    pieces = [str(pattern[0])]
    for prev, curr in zip(pattern, pattern[1:]):
        pieces.append(("=" if curr == prev else "<") + str(curr))
    return "".join(pieces)


def generate_full_case_family(defaults: dict) -> dict:
    patterns = all_order_patterns()
    cases = []
    for pattern in patterns:
        values = values_from_pattern(pattern)
        tag = pattern_text(pattern)
        cases.append(
            {
                "label": f"mode1_t_{tag}",
                "mode": "mode1_heterogeneous_t_only",
                "t_b": values,
                "v_b": [1, 1, 1, 1],
            }
        )
        cases.append(
            {
                "label": f"mode2_v_{tag}",
                "mode": "mode2_heterogeneous_v_only",
                "t_b": [1, 1, 1, 1],
                "v_b": values,
            }
        )
    for t_pattern in patterns:
        for v_pattern in patterns:
            t_values = values_from_pattern(t_pattern)
            v_values = values_from_pattern(v_pattern)
            cases.append(
                {
                    "label": f"mode3_t_{pattern_text(t_pattern)}__v_{pattern_text(v_pattern)}",
                    "mode": "mode3_heterogeneous_t_and_v",
                    "t_b": t_values,
                    "v_b": v_values,
                }
            )
    generated = {"defaults": defaults, "cases": cases}
    target = CONFIGS / "generated_all_order_patterns.json"
    target.write_text(json.dumps(generated, indent=2), encoding="utf-8")
    return generated


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the sign cancellation experiment.")
    parser.add_argument("--config", default=str(CONFIGS / "example_experiment.json"), help="Path to experiment JSON config.")
    parser.add_argument("--generate-all-patterns", action="store_true", help="Generate a config covering all bond-order patterns and use it.")
    args = parser.parse_args()
    config_path = Path(args.config)
    raw, cases = load_config(config_path)
    if args.generate_all_patterns:
        raw = generate_full_case_family(raw.get("defaults", {}))
        config_path = CONFIGS / "generated_all_order_patterns.json"
        _, cases = load_config(config_path)
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)
    case_data: dict[str, dict] = {}
    for case in cases:
        case_data[case.label] = run_case(case)
    write_combined_outputs(case_data)
    print(f"Finished {len(cases)} cases.")
    print(f"Combined CSV: {REPORTS / 'combined_sq_monte_carlo_statistics.csv'}")
    print(f"Combined HTML: {REPORTS / 'combined_report.html'}")


if __name__ == "__main__":
    main()
