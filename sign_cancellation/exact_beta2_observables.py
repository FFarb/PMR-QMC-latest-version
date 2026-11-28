import itertools
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent


P_MASKS = [0b0011, 0b0110, 0b1001, 0b1100]
D0_COEFF = [0.25, 0.25, 0.25, 0.25]
D0_PRODUCT = [0b0011, 0b0110, 0b1100, 0b1001]
D_COEFF = [[-0.5, 0.5], [-0.5, 0.5], [-0.5, 0.5], [-0.5, 0.5]]
D_PRODUCT = [[0b0000, 0b0011], [0b0000, 0b0110], [0b0110, 0b1111], [0b0000, 0b1100]]


def parity_factor(product: int, state: int) -> int:
    # Matches C++: -double(2 * (((product & ~state).count()) % 2) - 1) * coeff
    return -(2 * ((product & (~state & 0b1111)).bit_count() % 2) - 1)


def diag_energy(state: int) -> float:
    return sum(parity_factor(product, state) * coeff for coeff, product in zip(D0_COEFF, D0_PRODUCT))


def d_value(state: int, op: int) -> float:
    return sum(
        parity_factor(product, state) * coeff
        for coeff, product in zip(D_COEFF[op], D_PRODUCT[op])
    )


def build_matrices() -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int]]:
    basis = [state for state in range(16) if state.bit_count() == 2]
    index = {state: i for i, state in enumerate(basis)}
    hdiag = np.zeros((len(basis), len(basis)), dtype=float)
    hoff = np.zeros_like(hdiag)
    for state in basis:
        col = index[state]
        hdiag[col, col] = diag_energy(state)
        for op, mask in enumerate(P_MASKS):
            out = state ^ mask
            if out not in index:
                continue
            row = index[out]
            hoff[row, col] += d_value(out, op)
    return hdiag + hoff, hdiag, hoff, basis


def thermal_observable(op: np.ndarray, evals: np.ndarray, evecs: np.ndarray, beta: float) -> float:
    boltz = np.exp(-beta * evals)
    z = boltz.sum()
    op_eigen = evecs.T @ op @ evecs
    return float(np.sum(np.diag(op_eigen) * boltz) / z)


def main() -> None:
    beta = 2.0
    h, hdiag, hoff, basis = build_matrices()
    evals, evecs = np.linalg.eigh(h)
    rows = [
        ("beta", beta),
        ("basis_states", " ".join(format(state, "04b") for state in basis)),
        ("eigenvalues", " ".join(f"{value:.17g}" for value in evals)),
        ("exact_H", thermal_observable(h, evals, evecs, beta)),
        ("exact_Hdiag", thermal_observable(hdiag, evals, evecs, beta)),
        ("exact_Hoffdiag", thermal_observable(hoff, evals, evecs, beta)),
    ]
    out = ROOT / "outputs" / "uniform_t_uniform_v_beta2_1m" / "exact_beta2_observables.txt"
    out.write_text("\n".join(f"{key} {value}" for key, value in rows) + "\n", encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()
