import argparse
import json
import os
import re
from datetime import datetime


FCI_TARGET = -1.137  # Ha, sanity check for H2 STO-3G R=0.7414 ?


def _extract_mean_std(stdout_text: str):
    # Try to locate Observable H block first
    lines = stdout_text.splitlines()
    in_h = False
    mean = None
    std = None

    for line in lines:
        if "Observable" in line and "H" in line:
            in_h = True
            continue
        if in_h:
            m = re.search(r"mean\(O\)\s*=\s*([-+\d.eE]+)", line)
            s = re.search(r"std\.dev\.\(O\)\s*=\s*([-+\d.eE]+)", line)
            if m:
                mean = float(m.group(1))
            if s:
                std = float(s.group(1))
            if mean is not None and std is not None:
                return mean, std

    # Fallback: global search
    m = re.search(r"mean\(O\)\s*=\s*([-+\d.eE]+)", stdout_text)
    s = re.search(r"std\.dev\.\(O\)\s*=\s*([-+\d.eE]+)", stdout_text)
    if m and s:
        return float(m.group(1)), float(s.group(1))

    raise RuntimeError("Could not find mean(O) and std.dev.(O) in stdout")


def main():
    parser = argparse.ArgumentParser(description="Verify H2 PMR-QMC run")
    parser.add_argument("--run-dir", required=True, help="Run directory containing stdout.txt")
    args = parser.parse_args()

    stdout_path = os.path.join(args.run_dir, "stdout.txt")
    if not os.path.exists(stdout_path):
        raise FileNotFoundError("stdout.txt not found in run directory")

    with open(stdout_path, "r", encoding="utf-8") as f:
        stdout_text = f.read()

    mean, std = _extract_mean_std(stdout_text)

    meta_path = os.path.join(args.run_dir, "metadata.json")
    if os.path.exists(meta_path):
        with open(meta_path, "r", encoding="utf-8") as f:
            metadata = json.load(f)
    else:
        metadata = {}

    spin_sha_path = os.path.join(args.run_dir, "spin_ham.sha256")
    spin_sha = None
    if os.path.exists(spin_sha_path):
        with open(spin_sha_path, "r", encoding="utf-8") as f:
            spin_sha = f.read().strip()

    report = []
    report.append(f"# H2 PMR-QMC Report")
    report.append("")
    report.append(f"Generated: {datetime.utcnow().isoformat()}Z")
    report.append("")
    report.append("## Molecule")
    report.append(f"Name: {metadata.get('name', 'H2')}")
    report.append(f"Basis: {metadata.get('basis', 'sto-3g')}")
    report.append(f"Charge: {metadata.get('charge', 0)}")
    report.append(f"Multiplicity: {metadata.get('multiplicity', 1)}")
    report.append(f"Units: {metadata.get('units', 'angstrom')}")
    report.append(f"R: {metadata.get('R', '0.7414')} A")
    report.append("")
    report.append("## Integrals")
    report.append(f"hpq: {metadata.get('hpq', 'hpq.npy')} sha256={metadata.get('hpq_sha256', 'unknown')}")
    report.append(f"gpqrs: {metadata.get('gpqrs', 'gpqrs.npy')} sha256={metadata.get('gpqrs_sha256', 'unknown')}")
    report.append("Mapping hpq -> MolecularData.one_body_integrals")
    report.append("Mapping gpqrs -> MolecularData.two_body_integrals")
    report.append("")
    report.append("## Spin Hamiltonian")
    if spin_sha:
        report.append(f"spin_ham.sha256: {spin_sha}")
    report.append("")
    report.append("## PMR-QMC Result")
    report.append(f"E = {mean:.8f} +/- {std:.8f} Ha")
    report.append("")
    report.append("## Sanity Check")
    delta = mean - FCI_TARGET
    report.append(f"FCI target (H2 STO-3G R=0.7414 A): {FCI_TARGET:.6f} Ha")
    report.append(f"Delta (PMR-QMC - FCI): {delta:.8f} Ha")

    report_path = os.path.join(args.run_dir, "report.md")
    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(report) + "\n")

    print(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
