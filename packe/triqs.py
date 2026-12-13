"""Compare scalar and matrix Green functions with pinned TRIQS benchmark archives."""

from hashlib import sha256
from io import BytesIO
from urllib.request import urlopen

import h5py
import numpy as np
import yaml

from .hund import Dimer
from .reference import SOLVER_ATOL, max_error
from .soc import SpinOrbit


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
    dim = 2 if isinstance(model, Dimer) else 1
    if isinstance(model, SpinOrbit):
        dim = 4
    labels = [str(i).encode() for i in range(dim)]
    for axis in ("left", "right"):
        if not np.array_equal(block[f"indices/{axis}"][:], labels):
            raise ValueError(f"{data.name}: incompatible orbital indices")
    if data.shape != (count, dim, dim, 2) or data.attrs["__complex__"] != "1":
        raise ValueError(f"{data.name}: expected a {dim} x {dim} complex Green function")
    values = data[..., 0] + 1j * data[..., 1]
    return values[:, 0, 0] if dim == 1 else values


def _cutoff_diagnostic(reference, spin, archived):
    """Test a coefficient threshold on individual transitions, before merging equal poles."""
    cutoff = 1e-8
    weight = reference[f"spectral/{spin}/weight"]
    energy = reference[f"spectral/{spin}/omega"]
    # Historical Pomerol applies the absolute cutoff to each component separately.
    keep = np.abs(weight) > cutoff
    z = 1j * reference["green/omega"][:, None]
    reduced = np.empty_like(archived)
    omitted = np.empty(weight.shape[1:])
    for component in np.ndindex(weight.shape[1:]):
        index = (slice(None), *component)
        w, mask = weight[index], keep[index]
        reduced[index] = (w[mask] / (z - energy[mask])).sum(axis=1)
        omitted[component] = w[~mask].sum()
    return {
        "coefficient_cutoff": cutoff,
        "retained": keep.sum(axis=0).tolist(),
        "omitted_weight": omitted.tolist(),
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
    if isinstance(problem.model, SpinOrbit):
        solvers = ("atomdiag", "pyed")
        blocks = (("bl", "matrix"),)
        grid = "frequencies"
    else:
        solvers = ("atomdiag", "pyed", "pomerol")
        blocks = (("up", "up"), ("dn", "down"))
        grid = "frequencies_per_spin"
    results = {}
    for solver in solvers:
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
            for block, spin in blocks:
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
    return {"commit": commit, grid: 2 * problem.model.n_iw, "solvers": results}
