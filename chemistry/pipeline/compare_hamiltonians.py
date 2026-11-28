#!/usr/bin/env python3
"""Compare the generated LiH fermion and Pauli text forms with references."""

from __future__ import annotations

import argparse
import ast
from collections import defaultdict
from pathlib import Path


def parse_spin(path: Path) -> dict[tuple[tuple[int, str], ...], float]:
    terms: dict[tuple[tuple[int, str], ...], float] = defaultdict(float)
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        fields = line.split()
        coeff = float(fields[0])
        word = tuple((int(fields[i]) - 1, fields[i + 1].upper()) for i in range(1, len(fields), 2))
        terms[word] += coeff
    return {key: value for key, value in terms.items() if abs(value) > 1e-13}


def parse_fermion(path: Path) -> dict[tuple[tuple[int, bool], ...], complex]:
    terms: dict[tuple[tuple[int, bool], ...], complex] = defaultdict(complex)
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        fields = line.split(maxsplit=1)
        coeff = complex(ast.literal_eval(fields[0]))
        word = ()
        if len(fields) > 1:
            body = fields[1].strip()
            if not (body.startswith("[") and body.endswith("]")):
                raise ValueError(f"Unsupported fermion term: {line}")
            items = body[1:-1].split()
            word = tuple((int(x.rstrip("^")), x.endswith("^")) for x in items)
        terms[word] += coeff
    return {key: value for key, value in terms.items() if abs(value) > 1e-12}


def compare(name: str, fresh: dict, reference: dict, tolerance: float) -> bool:
    keys = set(fresh) | set(reference)
    max_diff = max((abs(fresh.get(k, 0) - reference.get(k, 0)) for k in keys), default=0.0)
    missing = sum(k not in fresh for k in reference)
    extra = sum(k not in reference for k in fresh)
    ok = missing == 0 and extra == 0 and max_diff <= tolerance
    print(f"{name}: fresh={len(fresh)} reference={len(reference)} missing={missing} extra={extra} max_abs_diff={max_diff:.3g} {'PASS' if ok else 'FAIL'}")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fresh-dir", type=Path, required=True)
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--tolerance", type=float, default=2e-10)
    args = parser.parse_args()
    ok_f = compare("fermion", parse_fermion(args.fresh_dir / "fermion_ham.txt"),
                   parse_fermion(args.reference_dir / "fermion_ham.txt"), args.tolerance)
    ok_s = compare("Pauli", parse_spin(args.fresh_dir / "spin_ham.txt"),
                   parse_spin(args.reference_dir / "LiH.txt"), args.tolerance)
    return 0 if ok_f and ok_s else 1


if __name__ == "__main__":
    raise SystemExit(main())
