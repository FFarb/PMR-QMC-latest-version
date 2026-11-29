"""Build isolated serial probes and compare PMR samples with exact Pauli matrices."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import io
from itertools import product
import json
from math import factorial
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "mpi/src"
HAMILTONIANS = ROOT / "mpi/hamiltonians"
CASES = {
    "h2": ("H2.txt", 10, 2, -1, -1),
    "h2_hot": ("H2.txt", 1, 2, -1, -1),
    "h2_cold": ("H2.txt", 30, 2, -1, -1),
    "h2_full": ("H2.txt", 10, -1, -1, -1),
    "he": ("He.txt", 5, -1, -1, -1),
    "cycle": (None, 1, -1, -1, -1),
    "fields": (None, 2, -1, -1, -1),
    "complex": (None, 1, -1, -1, -1),
    "phase": (None, 1, -1, -1, -1),
    "ring4": ("heisenberg_ring_4.txt", 2, 2, -1, -1),
    "ring4_cold": ("heisenberg_ring_4.txt", 10, 2, -1, -1),
    "ring4_full": ("heisenberg_ring_4.txt", 3, -1, -1, -1),
    "triangle": ("H_ZZ+XX_triangle.txt", 1, -1, -1, -1),
    "triangle_cold": ("H_ZZ+XX_triangle.txt", 3, -1, -1, -1),
    "tv8": ("tv_ring_8site_uniform.txt", 2, 4, -1, -1),
    "projected": ("tv_ring_8site_uniform.txt", 2, -1, 3, 3),
    "lih": ("LiH.txt", 10, -1, 4, 4),
    "lih_total_hot": ("LiH.txt", 2, 8, -1, -1),
    "lih_total_cold": ("LiH.txt", 10, 8, -1, -1),
    "be": ("Be.txt", 5, -1, 3, 3),
    "n2": ("N2.txt", 3, -1, 3, 3),
    "n2_cold": ("N2.txt", 10, -1, 3, 3),
}
TOY = {
    "cycle": "-1 1 X\n-1 2 X\n-1 1 X 2 X\n",
    "fields": "-0.8 1 X\n-0.6 2 X\n-0.4 1 X 2 X\n0.3 1 Z\n-0.7 2 Z\n0.2 1 Z 2 Z\n",
    "complex": "2 1 X\n1 1 Y\n1 2 X\n1 1 X 2 X\n0.3 1 Z\n",
    "phase": "1 1 Y\n1 2 X\n1 1 X 2 X\n0.3 1 Z\n",
}


def pauli_matrix(source, total, even, odd, sparse=False):
    # Standard |0> has Z=+1. Complement to match the sampler's Z-positive bits.
    terms = [line.split() for line in source.splitlines() if line.strip()]
    n = max(int(site) for term in terms for site in term[1::2])
    full_mask = (1 << n) - 1
    even_mask = sum(1 << j for j in range(0, n, 2))
    odd_mask = full_mask ^ even_mask
    allowed = [
        positive ^ full_mask for positive in range(1 << n)
        if (total < 0 or positive.bit_count() == total)
        and (even < 0 or ((positive & even_mask).bit_count() == even
                          and (positive & odd_mask).bit_count() == odd))
    ]
    states = np.array(allowed, dtype=np.int64)
    lookup = np.full(1 << n, -1, dtype=np.int64)
    lookup[states] = np.arange(len(states))
    shape = (len(states), len(states))
    if sparse:
        from scipy.sparse import coo_matrix, csr_matrix
        h = csr_matrix(shape, dtype=complex)
        data, destinations, starts = [], [], []
    else:
        h = np.zeros(shape, dtype=complex)
    for index, term in enumerate(terms):
        dest = states.copy()
        amplitude = np.full(len(states), float(term[0]), dtype=complex)
        for site, pauli in zip(term[1::2], term[2::2]):
            mask = 1 << (int(site) - 1)
            z = 1 - 2 * ((states & mask) != 0)
            if pauli in ("X", "Y"):
                dest ^= mask
            if pauli == "Y":
                amplitude *= 1j * z
            if pauli == "Z":
                amplitude *= z
        rows = lookup[dest]
        keep = rows >= 0
        if sparse:
            data.append(amplitude[keep])
            destinations.append(rows[keep])
            starts.append(np.nonzero(keep)[0])
            if index % 64 == 63 or index == len(terms)-1:
                h += coo_matrix((np.concatenate(data), (np.concatenate(destinations),
                                 np.concatenate(starts))), shape=shape).tocsr()
                data.clear()
                destinations.clear()
                starts.clear()
        else:
            h[rows[keep], np.nonzero(keep)[0]] += amplitude[keep]
    return h


def sparse_reference(source, beta, total, even, odd):
    """Independent stochastic trace estimates for the 14,400-state N2 sector."""
    from scipy.sparse import diags, eye
    from scipy.sparse.linalg import eigsh, expm_multiply

    matrix = pauli_matrix(source, total, even, odd, sparse=True)
    if abs(matrix - matrix.getH()).max() > 1e-12 or abs(matrix.imag).max() > 1e-12:
        raise ValueError("The sparse reference requires a real symmetric Hamiltonian")
    h = matrix.real.tocsr()
    off = h - diags(h.diagonal())
    h_abs = diags(h.diagonal()) - abs(off)
    if beta >= 10:
        rng = np.random.default_rng(77)
        def spectrum(a):
            levels, vecs = eigsh(a, k=32, which="SA", tol=1e-10,
                                 v0=rng.normal(size=h.shape[0]))
            order = np.argsort(levels)
            return levels[order], vecs[:, order]
        levels, vecs = spectrum(h)
        absolute_levels, _ = spectrum(h_abs)
        shift = float(levels[0])
        weight = np.exp(-beta*(levels-shift))
        absolute = np.exp(-beta*(absolute_levels-shift))
        remaining = h.shape[0] - len(levels)
        z_tail = remaining*weight[-1]/weight.sum()
        abs_tail = remaining*absolute[-1]/absolute.sum()
        return {"dimension": h.shape[0], "E0": shift, "method": "low-spectrum trace",
                "levels_per_trace": len(levels), "relative_trace_tail_bounds": [z_tail, abs_tail],
                "sign": float(weight.sum()/absolute.sum()), "E": float(weight @ levels/weight.sum()),
                "Hoff": float(weight @ np.sum(vecs*(off @ vecs), axis=0)/weight.sum())}
    shift = float(eigsh(h, k=1, which="SA", return_eigenvectors=False, tol=1e-10,
                        v0=np.random.default_rng(77).normal(size=h.shape[0]))[0])
    identity = eye(h.shape[0], format="csr")
    propagators = [(-beta/2) * (matrix - shift*identity) for matrix in (h, h_abs)]
    rng = np.random.default_rng(92301)
    rows = []
    for _ in range(12):
        probes = rng.choice([-1.0, 1.0], size=(h.shape[0], 8))
        physical, absolute = [expm_multiply(a, probes, traceA=float(a.diagonal().sum()))
                              for a in propagators]
        rows.extend(zip((physical**2).sum(axis=0), (absolute**2).sum(axis=0),
                        (physical*(h @ physical)).sum(axis=0),
                        (physical*(off @ physical)).sum(axis=0)))
    rows = np.asarray(rows)
    sums = rows.sum(axis=0)
    leave_out = sums - rows
    jackknife = leave_out[:, [0, 2, 3]] / leave_out[:, [1, 0, 0]]
    errors = np.sqrt((len(rows)-1)/len(rows) * ((jackknife-jackknife.mean(axis=0))**2).sum(axis=0))
    return {"dimension": h.shape[0], "E0": shift, "method": "stochastic exact-matrix trace",
            "probes": len(rows), "sign": float(sums[0]/sums[1]), "E": float(sums[2]/sums[0]),
            "Hoff": float(sums[3]/sums[0]), "trace_se": dict(zip(("sign", "E", "Hoff"), errors))}


def exact_reference(source, beta, total, even, odd):
    h = pauli_matrix(source, total, even, odd)
    if not np.allclose(h, h.conj().T, rtol=0, atol=1e-12):
        raise ValueError("Hamiltonian is not Hermitian")
    diagonal = np.diag(h).real
    off = h - np.diag(diagonal)
    levels, vecs = np.linalg.eigh(h)
    weights = np.exp(-beta * (levels - levels[0]))
    energy = weights @ levels / weights.sum()
    diag_energy = diagonal @ (np.abs(vecs) ** 2 @ weights) / weights.sum()
    sign = None
    if not np.any((abs(off.real) > 1e-14) & (abs(off.imag) > 1e-14)):
        real, imag = abs(off.real), abs(off.imag)
        z_abs = sum(np.exp(-beta * (np.linalg.eigvalsh(np.diag(diagonal) - real + phase * imag)
                                    - levels[0])).sum() for phase in (-1, 1)) / 2
        sign = float(weights.sum() / z_abs)
    return {"dimension": h.shape[0], "E": float(energy), "Hoff": float(energy-diag_energy),
            "sign": sign, "E0": float(levels[0])}


def estimates(raw):
    data = np.genfromtxt(io.BytesIO(raw), delimiter=",", names=True)
    sign = data["sign"]
    if sign.sum() == 0:
        raise ValueError("zero sign denominator")
    blocks = np.array_split(np.stack([sign, sign * data["H"], sign * data["Hoff"]], axis=1), 50)
    totals = np.array([b.sum(axis=0) for b in blocks])
    all_totals = totals.sum(axis=0)
    leave_out = all_totals - totals
    estimates = [sign.mean(), *(all_totals[1:] / all_totals[0])]
    jackknife = np.column_stack([
        leave_out[:, 0] / (len(sign) - np.array([len(b) for b in blocks])),
        leave_out[:, 1:] / leave_out[:, :1],
    ])
    errors = np.sqrt(49 / 50 * ((jackknife - jackknife.mean(axis=0)) ** 2).sum(axis=0))
    return {key: {"mean": float(mean), "se": float(error)}
            for key, mean, error in zip(("sign", "E", "Hoff"), estimates, errors)}


def configuration_check(raw, cap, beta):
    weights = {}
    for q in range(cap):
        for word in product(range(3), repeat=q):
            mask = 0
            for op in word:
                mask ^= op + 1
            if mask == 0:
                label = "w" + "".join(map(str, word))
                for root in range(4):
                    weights[str(root), label] = beta**q / factorial(q)
    counts = Counter((row["root"], row["word"])
                     for row in csv.DictReader(io.StringIO(raw.decode())))
    if set(counts) - set(weights):
        raise ValueError("Observed an illegal closed word")
    norm = sum(weights.values())
    samples = counts.total()
    return {"states": len(weights), "observed": len(counts), "q_max": cap - 1,
            "E_truncated": -sum((len(k[1])-1)*w for k, w in weights.items())/(beta*norm),
            "total_variation": sum(abs(counts[k]/samples - w/norm) for k, w in weights.items())/2}


def run(args):
    compiler = Path(shutil.which(args.compiler) or args.compiler).resolve()
    env = dict(os.environ, PATH=str(compiler.parent) + os.pathsep + os.environ["PATH"])
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    prepare = out / "prepare.exe"
    src = ROOT / "sign_cancellation/src" if args.sign_fork else SRC
    subprocess.run([compiler, "-O2", "-std=c++17", src / "prepare.cpp", "-o", prepare], env=env, check=True)
    def run_case(name):
        if args.sign_fork:
            length, total = map(int, name.split(":"))
            if length not in (4, 6, 8) or total not in (2, length-2):
                raise ValueError("The filter audit requires L=4/6/8 and a two-particle or two-hole sector")
            beta, even, odd = 5, -1, -1
            source = (src / f"tv_ring_{length}site.txt").read_text()
        else:
            filename, beta, total, even, odd = CASES[name]
            source = (HAMILTONIANS / filename).read_text() if filename else TOY[name]
        exact = (sparse_reference if name.startswith("n2") else exact_reference)(source, beta, total, even, odd)
        case = out / name.replace(":", "_")
        case.mkdir(exist_ok=True)
        for header in ("mainQMC.hpp", "divdiff.hpp"):
            shutil.copyfile(src / header, case / header)
        parameters = (src / "parameters.hpp").read_text()
        if args.sign_fork:
            config = (src / "experiment_config.hpp").read_text()
            config = re.sub(r"(?m)^#define EXPERIMENT_TARGET_PARTICLES .*",
                            f"#define EXPERIMENT_TARGET_PARTICLES {total}", config)
            (case / "experiment_config.hpp").write_text(config)
            overrides = {"qmax": args.qmax}
        else:
            overrides = dict(PARTICLE_NUMBER_TARGET=total, EVEN_SUBLATTICE_TARGET=even,
                             ODD_SUBLATTICE_TARGET=odd, LOG_UPDATE_STATS=1, qmax=args.qmax)
        overrides.update(dict(flag.split("=") for flag in args.define))
        for key, value in overrides.items():
            parameters, count = re.subn(rf"(?m)^#define {key}\s+[^\n]+", f"#define {key} {value}", parameters)
            if count != 1:
                raise ValueError(f"Unknown parameter {key}")
        (case / "parameters.hpp").write_text(parameters)
        (case / "model.txt").write_text(source)
        subprocess.run([prepare, "model.txt"], cwd=case, env=env, check=True)
        exe = case / "sample.exe"
        flags = ["-DENABLE_CENTRAL_STATE_FILTER=1"] if args.sign_fork else []
        if args.sign_fork:
            audit = case / "audit.exe"
            subprocess.run([compiler, "-O2", "-std=c++17", *flags, "-I", case,
                            ROOT / "validation/audit_ring_filter.cpp", "-o", audit], cwd=case, env=env, check=True)
            result = subprocess.run([audit, "8"], cwd=case, env=env, capture_output=True, text=True)
            (case / "filter_audit.txt").write_text(result.stdout + result.stderr)
            print(result.stdout.strip(), flush=True)
            if result.returncode not in (0, 1):
                result.check_returncode()
        subprocess.run([compiler, "-O2", "-std=c++17", *flags, "-I", case,
                        ROOT / "validation/sample.cpp", "-o", exe], cwd=case, env=env, check=True)
        sample_cmd = [exe, str(beta), str(args.samples), str(args.warmup),
                      str(args.spacing), str(args.seed)]
        if args.configuration_check:
            sample_cmd.append("words")
        raw = subprocess.check_output(sample_cmd, cwd=case, env=env)
        (case / "samples.csv").write_bytes(raw)
        result = {"beta": beta, "sector": [total, even, odd], "seed": args.seed,
                  "samples": args.samples, "warmup": args.warmup, "spacing": args.spacing,
                  "qmax": args.qmax, "defines": args.define, "exact": exact, "MC": estimates(raw)}
        if args.configuration_check:
            result["configuration_check"] = configuration_check(raw, args.qmax, beta)
        (case / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
        print(name, json.dumps(result), flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run_case, args.cases))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--cases", nargs="+", help="Case names, or L:occupancy with --sign-fork")
    parser.add_argument("--sign-fork", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--samples", type=int, default=100_000)
    parser.add_argument("--warmup", type=int, default=50_000)
    parser.add_argument("--spacing", type=int, default=8)
    parser.add_argument("--seed", type=int, default=1404)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--qmax", type=int, default=1000)
    parser.add_argument("--configuration-check", action="store_true")
    parser.add_argument("--define", action="append", default=[])
    args = parser.parse_args()
    if args.samples < 50:
        parser.error("--samples must be at least 50")
    if args.cases is None:
        args.cases = ["4:2", "6:2", "6:4", "8:2", "8:6"] if args.sign_fork else [n for n in CASES if not n.startswith("n2")]
    if not args.sign_fork and any(name not in CASES for name in args.cases):
        parser.error(f"unknown case. Available cases: {', '.join(CASES)}")
    if args.configuration_check and (args.cases != ["cycle"] or args.qmax != 5 or args.define):
        parser.error("configuration check requires --cases cycle --qmax 5 with default move switches")
    run(args)
