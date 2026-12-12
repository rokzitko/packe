"""Compare spin-resolved Green functions with pinned TRIQS benchmark archives."""

from hashlib import sha256
from io import BytesIO
from urllib.request import urlopen

import h5py
import yaml

from .reference import SOLVER_ATOL, max_error


def _read(block, model):
    mesh = block["mesh"]
    count = 2 * model.n_iw
    if (
        mesh.attrs["Format"] != "MeshImFreq"
        or mesh["domain/statistic"][()] != b"F"
        or mesh["domain/beta"][()] != float(model.beta)
        or mesh["positive_freq_only"][()] != 0
        or mesh["size"][()] != count
    ):
        raise ValueError(f"{mesh.name}: incompatible fermionic frequency grid")
    data = block["data"]
    if data.shape != (count, 1, 1, 2) or data.attrs["__complex__"] != "1":
        raise ValueError(f"{data.name}: expected a scalar complex Green function")
    return data[:, 0, 0, 0] + 1j * data[:, 0, 0, 1]


def _cutoff_diagnostic(reference, spin, archived):
    """Test a coefficient threshold on individual transitions, before merging equal poles."""
    cutoff = 1e-8
    weight = reference[f"spectral/{spin}/weight"]
    energy = reference[f"spectral/{spin}/omega"]
    keep = weight > cutoff
    z = 1j * reference["green/omega"][:, None]
    reduced = (weight[keep] / (z - energy[keep])).sum(axis=1)
    return {
        "coefficient_cutoff": cutoff,
        "retained": int(keep.sum()),
        "omitted_weight": float(weight[~keep].sum()),
        "max_abs_error": max_error(f"pomerol/cutoff/{spin}", archived, reduced, SOLVER_ATOL),
    }


def compare(problem, reference, cache):
    source = yaml.safe_load(problem.specification)["source"]
    if source["repository"] != "TRIQS/benchmarks":
        raise ValueError("This entry has no TRIQS benchmark")
    commit = source["commit"]
    base = f"https://raw.githubusercontent.com/TRIQS/benchmarks/{commit}/{source['directory']}"
    cache = cache / commit
    cache.mkdir(parents=True, exist_ok=True)
    results = {}
    for solver in ("atomdiag", "pyed", "pomerol"):
        path = cache / f"{solver}.h5"
        if path.exists():
            contents = path.read_bytes()
        else:
            with urlopen(f"{base}/results/{solver}.h5", timeout=30) as response:
                contents = response.read()
        if sha256(contents).hexdigest() != source["sha256"][solver]:
            raise ValueError(f"{path}: TRIQS archive checksum mismatch")
        if not path.exists():
            path.write_bytes(contents)
        with h5py.File(BytesIO(contents), "r") as archive:
            errors = {}
            diagnostic = {}
            for block, spin in (("up", "up"), ("dn", "down")):
                actual = _read(archive[f"G/{block}"], problem.model)
                key = f"green/{spin}"
                errors[key] = max_error(f"{solver}/{key}", actual, reference[key])
                if solver == "pomerol":
                    diagnostic[spin] = _cutoff_diagnostic(reference, spin, actual)
        within = max(errors.values()) <= SOLVER_ATOL
        if not within and solver != "pomerol":
            raise ValueError(f"{solver} exceeds {SOLVER_ATOL:g}: {errors}")
        results[solver] = {"max_abs_error": errors, "within_tolerance": within}
        if diagnostic:
            results[solver]["cutoff_diagnostic"] = diagnostic
    return {"commit": commit, "frequencies_per_spin": 2 * problem.model.n_iw, "solvers": results}
