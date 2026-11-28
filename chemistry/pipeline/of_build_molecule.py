import argparse
import hashlib
import json
import os
import sys
from datetime import datetime


def _sha256_bytes(data: bytes) -> str:
    h = hashlib.sha256()
    h.update(data)
    return h.hexdigest()


def _sha256_file(path: str) -> str:
    with open(path, "rb") as f:
        return _sha256_bytes(f.read())


def _load_yaml(path: str) -> dict:
    # Avoid MKL threading crashes on Windows when importing numpy.
    os.environ.setdefault("MKL_THREADING_LAYER", "SEQUENTIAL")
    os.environ.setdefault("OMP_NUM_THREADS", "1")

    try:
        import yaml
    except Exception as exc:
        raise RuntimeError("PyYAML is required. Install with: pip install pyyaml") from exc
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def _normalize_geometry(geom):
    if not isinstance(geom, list) or len(geom) < 1:
        raise ValueError("geometry must be a list with at least 1 atom")
    out = []
    for item in geom:
        if not (isinstance(item, list) and len(item) == 2):
            raise ValueError("geometry entries must be [Element, [x,y,z]]")
        element, coords = item
        if not (isinstance(coords, list) and len(coords) == 3):
            raise ValueError("geometry coordinates must be [x,y,z]")
        out.append((str(element), tuple(float(x) for x in coords)))
    return out


def main():
    parser = argparse.ArgumentParser(description="Build and cache OpenFermion MolecularData and export integrals")
    parser.add_argument("--config", default="molecule.yaml", help="Path to molecule.yaml")
    parser.add_argument("--force", action="store_true", help="Recompute even if cache exists")
    parser.add_argument("--scf-only", action="store_true", help="Run only SCF (skip FCI) when generating integrals")
    parser.add_argument(
        "--backend",
        default=None,
        help="Quantum chemistry backend: pyscf or psi4 (overrides config if set)",
    )
    args = parser.parse_args()

    cfg = _load_yaml(args.config)
    name = cfg.get("name", "molecule")
    basis = cfg.get("basis")
    charge = int(cfg.get("charge", 0))
    multiplicity = int(cfg.get("multiplicity", 1))
    units = cfg.get("units", "angstrom")
    mapping = cfg.get("mapping", "jordan_wigner")
    backend = args.backend or cfg.get("backend", "pyscf")
    geometry = _normalize_geometry(cfg.get("geometry"))

    if units.lower() not in ("angstrom", "ang", "angstroms"):
        raise ValueError("Only angstrom units are supported in this pipeline")

    try:
        import numpy as np
        from openfermion import MolecularData
    except Exception as exc:
        raise RuntimeError("Required packages: numpy, openfermion") from exc

    backend = backend.lower()
    if backend not in ("pyscf", "psi4"):
        raise ValueError("backend must be 'pyscf' or 'psi4'")

    run_backend = None
    if backend == "pyscf":
        try:
            from openfermionpyscf import run_pyscf
        except Exception as exc:
            raise RuntimeError(
                "openfermionpyscf is required for backend=pyscf"
            ) from exc
        run_backend = run_pyscf
    else:
        try:
            from openfermionpsi4 import run_psi4
            import openfermionpsi4._run_psi4 as _rp
        except Exception as exc:
            raise RuntimeError(
                "openfermionpsi4 is required for backend=psi4"
            ) from exc
        # Ensure psi4.exe is on PATH for openfermionpsi4 subprocess call.
        conda_prefix = os.environ.get("CONDA_PREFIX")
        if conda_prefix:
            psi4_bin = os.path.join(conda_prefix, "Scripts")
            if os.path.isdir(psi4_bin) and psi4_bin not in os.environ.get("PATH", ""):
                os.environ["PATH"] = psi4_bin + os.pathsep + os.environ.get("PATH", "")
        # Work around Windows backslash escaping in openfermionpsi4 template substitution.
        def _generate_psi4_input_fixed(molecule, run_scf, run_mp2, run_cisd,
                                       run_ccsd, run_fci, verbose, tolerate_error,
                                       memory, template_file):
            import os
            geo_string = _rp.create_geometry_string(molecule.geometry)
            psi4_directory = os.path.dirname(os.path.realpath(_rp.__file__)).replace("\\", "/")
            if template_file is None:
                template_file = psi4_directory + "/_psi4_template"
            input_template = []
            with open(template_file, "r") as stream:
                for line in stream:
                    input_template += [line]
            input_content = [line.replace("&THIS_DIRECTORY", psi4_directory) for line in input_template]
            input_content = [line.replace("&geometry", str(molecule.geometry)) for line in input_content]
            input_content = [line.replace("&basis", molecule.basis) for line in input_content]
            input_content = [line.replace("&charge", str(molecule.charge)) for line in input_content]
            input_content = [line.replace("&multiplicity", str(molecule.multiplicity)) for line in input_content]
            input_content = [line.replace("&description", str(molecule.description)) for line in input_content]
            input_content = [line.replace("&mol_filename", str(molecule.filename).replace("\\", "/"))
                             for line in input_content]
            input_content = [line.replace("&geo_string", geo_string) for line in input_content]
            input_content = [line.replace("&run_scf", str(run_scf)) for line in input_content]
            input_content = [line.replace("&run_mp2", str(run_mp2)) for line in input_content]
            input_content = [line.replace("&run_cisd", str(run_cisd)) for line in input_content]
            input_content = [line.replace("&run_ccsd", str(run_ccsd)) for line in input_content]
            input_content = [line.replace("&run_fci", str(run_fci)) for line in input_content]
            input_content = [line.replace("&tolerate_error", str(tolerate_error)) for line in input_content]
            input_content = [line.replace("&not_tolerate_error", str(not tolerate_error)) for line in input_content]
            input_content = [line.replace("&verbose", str(verbose)) for line in input_content]
            input_content = [line.replace("&memory", str(memory)) for line in input_content]
            input_file = molecule.filename + ".inp"
            with open(input_file, "w") as stream:
                stream.write("".join(input_content))
            return input_file
        _rp.generate_psi4_input = _generate_psi4_input_fixed
        # Use explicit psi4.exe if available.
        psi4_exe = None
        prefix_candidates = [conda_prefix, sys.prefix]
        for pref in prefix_candidates:
            if not pref:
                continue
            candidate = os.path.join(pref, "Scripts", "psi4.exe")
            if os.path.exists(candidate):
                psi4_exe = candidate
                break

        script_dir = os.path.dirname(os.path.abspath(__file__))
        local_template = os.path.join(script_dir, "_psi4_template_safe")

        def _run_psi4_fixed(molecule, run_scf=True, run_fci=True):
            import subprocess
            input_file = _rp.generate_psi4_input(
                molecule,
                run_scf,
                False,
                False,
                False,
                run_fci,
                False,
                False,
                32000,
                local_template if os.path.exists(local_template) else None,
            )
            output_file = molecule.filename + ".out"
            cmd = psi4_exe or "psi4"
            try:
                process = subprocess.Popen([cmd, input_file, output_file])
                process.wait()
            except Exception:
                print(f"Psi4 calculation for {molecule.name} has failed.")
                try:
                    process.kill()
                except Exception:
                    pass
                _rp.clean_up(molecule, True, False)
                raise
            else:
                _rp.clean_up(molecule, True, False)
            try:
                molecule.load()
            except Exception:
                pass
            return molecule

        run_backend = _run_psi4_fixed

    geom_bytes = json.dumps(geometry, sort_keys=True).encode("utf-8")
    geom_hash = _sha256_bytes(geom_bytes)[:12]
    internal_name = f"{name}_{geom_hash}"

    cache_dir = os.path.join("integrals_cache")
    os.makedirs(cache_dir, exist_ok=True)

    molecule = MolecularData(
        geometry=geometry,
        basis=basis,
        multiplicity=multiplicity,
        charge=charge,
        description=internal_name,
        data_directory=cache_dir,
    )

    cache_file = molecule.filename
    cache_exists = os.path.exists(cache_file) or os.path.exists(cache_file + ".hdf5")

    if cache_exists and not args.force:
        molecule.load()
    else:
        # Allow FCI for any system unless explicitly disabled via --scf-only.
        # The previous geometry-length gate incorrectly skipped atomic systems like He.
        run_fci = False if args.scf_only else True
        molecule = run_backend(molecule, run_scf=True, run_fci=run_fci)
        molecule.save()

    # Ensure cache_file points to actual saved file with extension (OpenFermion uses .hdf5)
    if os.path.exists(cache_file + ".hdf5"):
        cache_file = cache_file + ".hdf5"

    hpq = molecule.one_body_integrals
    gpqrs = molecule.two_body_integrals

    if hpq is None or gpqrs is None:
        raise RuntimeError("Missing integrals on MolecularData; PySCF run may have failed")

    np.save("hpq.npy", hpq)
    np.save("gpqrs.npy", gpqrs)

    hpq_hash = _sha256_file("hpq.npy")
    gpqrs_hash = _sha256_file("gpqrs.npy")

    metadata = {
        "timestamp_utc": datetime.utcnow().isoformat() + "Z",
        "name": name,
        "internal_name": internal_name,
        "basis": basis,
        "charge": charge,
        "multiplicity": multiplicity,
        "units": units,
        "mapping": mapping,
        "geometry": geometry,
        "R": cfg.get("R"),
        "hpq": "hpq.npy",
        "gpqrs": "gpqrs.npy",
        "hpq_sha256": hpq_hash,
        "gpqrs_sha256": gpqrs_hash,
        "cache_file": cache_file,
        "hpq_source": "MolecularData.one_body_integrals",
        "gpqrs_source": "MolecularData.two_body_integrals",
        "spin_orbital_order": "index = 2*spatial + 0(alpha), 1(beta)",
        "constant_includes_nuclear_repulsion": True,
        "backend": backend,
    }

    with open("metadata.json", "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2)

    print("Wrote hpq.npy, gpqrs.npy, metadata.json")
    print(f"Cache file: {cache_file}")


if __name__ == "__main__":
    main()
