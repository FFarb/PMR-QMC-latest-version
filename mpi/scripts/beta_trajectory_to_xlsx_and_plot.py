#!/usr/bin/env python3
"""Parse PMR beta trajectory summary and export XLSX + energy-vs-beta plot.

Usage:
  python scripts/beta_trajectory_to_xlsx_and_plot.py --input beta_trajectory
  python scripts/beta_trajectory_to_xlsx_and_plot.py --input beta_trajectory/beta_trajectory_summary.txt
"""

from __future__ import annotations

import argparse
import csv
import re
from xml.sax.saxutils import escape as xml_escape
from zipfile import ZIP_DEFLATED, ZipFile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib.pyplot as plt


OBS_RE = re.compile(
    r"^\s*(?P<name>.+?)\s*:\s*mean=(?P<mean>[-+0-9.eE]+)\s+std=(?P<std>[-+0-9.eE]+)\s*$"
)
ENERGY_RE = re.compile(r"^\s*(?P<label>[^:#]+?)\s*:\s*(?P<value>[-+0-9.eE]+)")


def resolve_input_path(input_path: Path) -> Path:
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


def maybe_resolve_input_path(input_path: Path) -> Optional[Path]:
    try:
        return resolve_input_path(input_path)
    except FileNotFoundError:
        return None


def find_reference_energy_file(out_dir: Path) -> Optional[Path]:
    candidates = [
        out_dir / "energies.txt",
        out_dir / "energy.txt",
        out_dir / f"energies{out_dir.name}.txt",
        out_dir / f"energy{out_dir.name}.txt",
    ]
    for path in candidates:
        if path.exists():
            return path
    matches = sorted(
        p for p in out_dir.iterdir()
        if p.is_file() and p.name.lower().startswith(("energy", "energies")) and p.suffix.lower() == ".txt"
    )
    return matches[0] if matches else None


def parse_reference_energies(energies_path: Optional[Path]) -> List[Tuple[str, float]]:
    refs: List[Tuple[str, float]] = []
    if energies_path is None or not energies_path.exists():
        return refs
    with energies_path.open("r", encoding="utf-8") as f:
        for line in f:
            m = ENERGY_RE.match(line.strip())
            if not m:
                continue
            refs.append((m.group("label").strip(), float(m.group("value"))))
    return refs


def parse_observables(obs_blob: str) -> Dict[str, Tuple[float, float]]:
    parsed: Dict[str, Tuple[float, float]] = {}
    for part in obs_blob.split(";"):
        token = part.strip()
        if not token:
            continue
        m = OBS_RE.match(token)
        if not m:
            continue
        name = m.group("name")
        mean_v = float(m.group("mean"))
        std_v = float(m.group("std"))
        parsed[name] = (mean_v, std_v)
    return parsed


def parse_txt_table(path: Path) -> List[dict]:
    rows: List[dict] = []
    with path.open("r", encoding="utf-8") as f:
        lines = f.readlines()
    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("===") or "=" in stripped and stripped.startswith(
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
        if stripped.startswith("beta ") and "mpi_ranks" in stripped:
            continue

        parts = stripped.split(None, 10)
        if len(parts) < 11:
            continue
        try:
            beta = float(parts[0])
        except ValueError:
            continue

        row = {
            "beta": beta,
            "mpi_ranks": int(parts[1]),
            "samples_per_cpu": int(parts[2]),
            "total_samples": int(float(parts[3])),
            "mean_sgnW": float(parts[4]),
            "stdev_sgnW": float(parts[5]),
            "mean_q": float(parts[6]),
            "max_q": float(parts[7]),
            "total_cpu_time_s": float(parts[8]),
            "wall_time_s": float(parts[9]),
            "observables_raw": parts[10].strip(),
        }
        row["observables"] = parse_observables(row["observables_raw"])
        rows.append(row)
    return rows


def parse_tsv(path: Path) -> List[dict]:
    rows: List[dict] = []
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for rec in reader:
            row = {
                "beta": float(rec["beta"]),
                "mpi_ranks": int(float(rec["mpi_ranks"])),
                "samples_per_cpu": int(float(rec["samples_per_cpu"])),
                "total_samples": int(float(rec["total_samples"])),
                "mean_sgnW": float(rec["mean_sgnW"]),
                "stdev_sgnW": float(rec["stdev_sgnW"]),
                "mean_q": float(rec["mean_q"]),
                "max_q": float(rec["max_q"]),
                "total_cpu_time_s": float(rec["total_cpu_time_s"]),
                "wall_time_s": float(rec["wall_time_s"]),
                "observables_raw": rec.get("observables", "").strip(),
            }
            row["observables"] = parse_observables(row["observables_raw"])
            rows.append(row)
    return rows


def load_rows(summary_path: Path) -> List[dict]:
    if summary_path.suffix.lower() == ".tsv":
        rows = parse_tsv(summary_path)
    else:
        rows = parse_txt_table(summary_path)
    if not rows:
        raise ValueError(f"No beta rows parsed from: {summary_path}")
    rows.sort(key=lambda r: r["beta"])
    return rows


def collect_observable_names(rows: List[dict]) -> List[str]:
    names: List[str] = []
    seen = set()
    for row in rows:
        for name in row["observables"].keys():
            if name not in seen:
                seen.add(name)
                names.append(name)
    return names


def write_xlsx(rows: List[dict], out_xlsx: Path) -> None:
    base_cols = [
        "beta",
        "mpi_ranks",
        "samples_per_cpu",
        "total_samples",
        "mean_sgnW",
        "stdev_sgnW",
        "mean_q",
        "max_q",
        "total_cpu_time_s",
        "wall_time_s",
    ]
    obs_names = collect_observable_names(rows)
    obs_cols: List[str] = []
    for name in obs_names:
        obs_cols.append(f"{name} mean")
        obs_cols.append(f"{name} std")

    header = base_cols + obs_cols
    grid: List[List[object]] = [header]

    for row in rows:
        out_row = [row[c] for c in base_cols]
        for name in obs_names:
            mean_std = row["observables"].get(name)
            if mean_std is None:
                out_row.extend([None, None])
            else:
                out_row.extend([mean_std[0], mean_std[1]])
        grid.append(out_row)

    widths: List[int] = [len(str(h)) for h in header]
    for r in grid[1:]:
        for i, v in enumerate(r):
            if v is None:
                continue
            widths[i] = max(widths[i], len(str(v)))
    widths = [min(w + 2, 45) for w in widths]

    def col_ref(idx_1_based: int) -> str:
        n = idx_1_based
        s = ""
        while n > 0:
            n, rem = divmod(n - 1, 26)
            s = chr(65 + rem) + s
        return s

    def cell_xml(row_idx: int, col_idx: int, value: object) -> str:
        ref = f"{col_ref(col_idx)}{row_idx}"
        if value is None:
            return f'<c r="{ref}"/>'
        if isinstance(value, (int, float)):
            return f'<c r="{ref}"><v>{value}</v></c>'
        txt = xml_escape(str(value))
        return f'<c r="{ref}" t="inlineStr"><is><t>{txt}</t></is></c>'

    rows_xml: List[str] = []
    for r_idx, row in enumerate(grid, start=1):
        cells = "".join(cell_xml(r_idx, c_idx, v) for c_idx, v in enumerate(row, start=1))
        rows_xml.append(f'<row r="{r_idx}">{cells}</row>')
    sheet_data_xml = "".join(rows_xml)

    cols_xml = "".join(
        f'<col min="{i}" max="{i}" width="{w}" customWidth="1"/>'
        for i, w in enumerate(widths, start=1)
    )

    content_types = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
  <Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
  <Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>
"""

    rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>
</Relationships>
"""

    workbook = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
          xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
    <sheet name="beta_trajectory" sheetId="1" r:id="rId1"/>
  </sheets>
</workbook>
"""

    workbook_rels = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>
"""

    styles = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>
  <fills count="1"><fill><patternFill patternType="none"/></fill></fills>
  <borders count="1"><border/></borders>
  <cellStyleXfs count="1"><xf/></cellStyleXfs>
  <cellXfs count="1"><xf xfId="0"/></cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>
"""

    sheet = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <cols>{cols_xml}</cols>
  <sheetData>{sheet_data_xml}</sheetData>
</worksheet>
"""

    core = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties"
                   xmlns:dc="http://purl.org/dc/elements/1.1/"
                   xmlns:dcterms="http://purl.org/dc/terms/"
                   xmlns:dcmitype="http://purl.org/dc/dcmitype/"
                   xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
  <dc:title>PMR beta trajectory</dc:title>
  <dc:creator>beta_trajectory_to_xlsx_and_plot.py</dc:creator>
</cp:coreProperties>
"""

    app = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"
            xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">
  <Application>Python</Application>
</Properties>
"""

    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(out_xlsx, "w", compression=ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", rels)
        zf.writestr("xl/workbook.xml", workbook)
        zf.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        zf.writestr("xl/worksheets/sheet1.xml", sheet)
        zf.writestr("xl/styles.xml", styles)
        zf.writestr("docProps/core.xml", core)
        zf.writestr("docProps/app.xml", app)


def extract_energy(rows: List[dict]) -> Tuple[List[float], List[float]]:
    betas: List[float] = []
    energies: List[float] = []
    for row in rows:
        obs = row["observables"]
        if "H" not in obs:
            continue
        betas.append(row["beta"])
        energies.append(obs["H"][0])
    if not betas:
        raise ValueError("No 'H' observable found. Cannot build energy-vs-beta plot.")
    return betas, energies


def write_plot(rows: List[dict], out_png: Path, reference_energies: Optional[List[Tuple[str, float]]] = None) -> None:
    betas, energies = extract_energy(rows)
    plt.figure(figsize=(8, 5))
    plt.plot(betas, energies, marker="o", linewidth=1.8, markersize=4, label="PMR-QMC (H mean)")
    if reference_energies:
        palette = list(plt.cm.tab10.colors) + list(plt.cm.Set2.colors)
        for idx, (label, value) in enumerate(reference_energies):
            color = palette[idx % len(palette)]
            plt.axhline(
                y=value,
                color=color,
                linestyle="--",
                linewidth=1.4,
                alpha=0.95,
                label=f"{label} = {value:.6f}",
            )
    plt.xlabel("beta")
    plt.ylabel("energy (H mean)")
    plt.title(f"Energy vs Beta ({out_png.parent.name})")
    plt.grid(True, alpha=0.25)
    plt.legend(loc="best", fontsize=8)
    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default="beta_trajectory",
        help="Path to beta_trajectory folder or to beta_trajectory_summary.txt/.tsv",
    )
    parser.add_argument(
        "--xlsx-out",
        default=None,
        help="Optional XLSX output path (default: next to input summary)",
    )
    parser.add_argument(
        "--png-out",
        default=None,
        help="Optional PNG output path (default: next to input summary)",
    )
    args = parser.parse_args()

    input_path = Path(args.input).expanduser().resolve()
    summary_path = maybe_resolve_input_path(input_path)
    if summary_path is not None:
        rows = load_rows(summary_path)
        out_dir = summary_path.parent
        out_xlsx = (
            Path(args.xlsx_out).expanduser().resolve()
            if args.xlsx_out
            else out_dir / "beta_trajectory_table.xlsx"
        )
        out_png = (
            Path(args.png_out).expanduser().resolve()
            if args.png_out
            else out_dir / "energy_vs_beta.png"
        )
        reference_path = find_reference_energy_file(out_dir)
        reference_energies = parse_reference_energies(reference_path)
        write_xlsx(rows, out_xlsx)
        write_plot(rows, out_png, reference_energies)
        print(f"Input summary: {summary_path}")
        print(f"XLSX saved:    {out_xlsx}")
        print(f"PNG saved:     {out_png}")
        if reference_path:
            print(f"References:    {reference_path}")
        print(f"Rows parsed:   {len(rows)}")
        return

    if not input_path.is_dir():
        raise FileNotFoundError(f"Cannot find summary file from input path: {input_path}")

    done = 0
    for sub in sorted(p for p in input_path.iterdir() if p.is_dir()):
        sub_summary = maybe_resolve_input_path(sub)
        if sub_summary is None:
            continue
        rows = load_rows(sub_summary)
        out_dir = sub_summary.parent
        out_xlsx = out_dir / "beta_trajectory_table.xlsx"
        out_png = out_dir / "energy_vs_beta.png"
        reference_path = find_reference_energy_file(out_dir)
        reference_energies = parse_reference_energies(reference_path)
        write_xlsx(rows, out_xlsx)
        write_plot(rows, out_png, reference_energies)
        done += 1
        print(f"[{sub.name}] XLSX: {out_xlsx}")
        print(f"[{sub.name}] PNG:  {out_png}")
        if reference_path:
            print(f"[{sub.name}] References: {reference_path}")
        print(f"[{sub.name}] Rows: {len(rows)}")

    if done == 0:
        raise FileNotFoundError(f"No molecule summaries found in directory: {input_path}")
    print(f"Processed molecule folders: {done}")


if __name__ == "__main__":
    main()
