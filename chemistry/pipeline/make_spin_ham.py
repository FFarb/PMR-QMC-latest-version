import argparse
import hashlib
import math
import os
import sys

# Resolve the converter from this self-contained pipeline directory.
PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
if PIPELINE_DIR not in sys.path:
    sys.path.insert(0, PIPELINE_DIR)


from fermion_to_spin import convert_fermion_to_spin


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def _is_finite(x: float) -> bool:
    return math.isfinite(x)


def main():
    parser = argparse.ArgumentParser(description="Convert fermion_ham.txt to spin_ham.txt for prepare.cpp")
    parser.add_argument("--fermion", default="fermion_ham.txt", help="Input fermion Hamiltonian")
    parser.add_argument("--out", default="spin_ham.txt", help="Output spin Hamiltonian")
    parser.add_argument("--sha", default="spin_ham.sha256", help="Output sha256 file")
    args = parser.parse_args()

    spin_terms = convert_fermion_to_spin(args.fermion, output_file="spin_ham_raw.txt")

    lines = []
    for pauli_string, coeff in sorted(spin_terms.items(), key=lambda kv: (len(kv[0]), kv[0])):
        if abs(coeff.imag) > 1e-10:
            raise ValueError(f"Complex coefficient encountered: {coeff}")
        c = float(coeff.real)
        if not _is_finite(c):
            raise ValueError("NaN/Inf coefficient encountered")

        if pauli_string:
            parts = []
            for site, pauli in pauli_string:
                # Convert 0-based to 1-based indices for prepare.cpp
                parts.append(f"{site + 1} {pauli}")
            line = f"{c:.16g} " + " ".join(parts)
        else:
            line = f"{c:.16g}"
        lines.append(line)

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
        f.write("\n")

    sha = _sha256_file(args.out)
    with open(args.sha, "w", encoding="utf-8") as f:
        f.write(sha + "\n")

    print(f"Wrote {args.out} and {args.sha}")


if __name__ == "__main__":
    main()
