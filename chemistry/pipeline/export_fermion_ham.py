import argparse
import json
import os
import sys
from typing import List, Tuple


def _load_metadata(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def _term_key(term: Tuple[Tuple[int, int], ...]):
    # Sort by length then by indices and creation flag
    return (len(term), term)


def _format_fermion_term(term: Tuple[Tuple[int, int], ...]) -> str:
    if not term:
        return "[]"
    parts = []
    for idx, action in term:
        if action == 1:
            parts.append(f"{idx}^")
        else:
            parts.append(f"{idx}")
    return "[" + " ".join(parts) + "]"


def main():
    parser = argparse.ArgumentParser(description="Export fermionic Hamiltonian from cached MolecularData")
    parser.add_argument("--metadata", default="metadata.json", help="Path to metadata.json")
    parser.add_argument("--out", default="fermion_ham.txt", help="Output fermion Hamiltonian file")
    args = parser.parse_args()

    # Avoid MKL threading crashes on Windows when importing numpy/openfermion.
    os.environ.setdefault("MKL_THREADING_LAYER", "SEQUENTIAL")
    os.environ.setdefault("OMP_NUM_THREADS", "1")

    try:
        from openfermion import MolecularData, get_fermion_operator
    except Exception as exc:
        raise RuntimeError("openfermion is required") from exc

    meta = _load_metadata(args.metadata)
    cache_file = meta.get("cache_file")
    if not cache_file or not os.path.exists(cache_file):
        raise FileNotFoundError("Cached MolecularData file not found. Run of_build_molecule.py first.")

    cache_dir = os.path.dirname(cache_file)
    internal_name = meta.get("internal_name")
    basis = meta.get("basis")
    charge = meta.get("charge")
    multiplicity = meta.get("multiplicity")
    geometry = meta.get("geometry")

    molecule = MolecularData(
        geometry=geometry,
        basis=basis,
        multiplicity=multiplicity,
        charge=charge,
        description=internal_name,
        data_directory=cache_dir,
    )
    molecule.load()

    mol_ham = molecule.get_molecular_hamiltonian()
    fermion_op = get_fermion_operator(mol_ham)

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("# Fermionic Hamiltonian (OpenFermion -> custom format)\n")
        for term, coeff in sorted(fermion_op.terms.items(), key=lambda kv: _term_key(kv[0])):
            if abs(coeff) == 0:
                continue
            term_str = _format_fermion_term(term)
            # Write real/complex as Python complex literal if needed
            if abs(coeff.imag) < 1e-12:
                coeff_str = f"{coeff.real:.16g}"
            else:
                coeff_str = f"{coeff.real:.16g}{coeff.imag:+.16g}j"
            f.write(f"{coeff_str} {term_str}\n")

    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
