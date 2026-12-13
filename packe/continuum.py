"""Matched Wilson-chain thermodynamics of the symmetric, finite-band SIAM."""

import json
import math
import platform
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
from itertools import product
from pathlib import Path

import h5py
import numpy as np

from . import nrg, thermo
from .reference import FORMAT, max_error

TWISTS = tuple(i / 8 for i in range(1, 9))
SYSTEMS = ("SIAM", "CLEAN")
OBSERVABLES = ("S_imp", "Tchi_imp")
REPLAY_ATOL = 1e-8
GRID_RTOL = 1e-13
HOST_ATOL = (2e-5, 1e-6)  # S, T chi; applies also to the lower-retention series.


@dataclass(frozen=True)
class Series:
    """k shells per half decade: Lambda = 10^(1/k)."""

    name: str
    k: int
    keep: int = 1500
    shift: int = 0

    @property
    def Lambda(self):
        return 10 ** (1 / self.k)

    def schedule(self, model, z):
        # T_N = c * Lambda^((1-N)/2 + 1-z) / betabar. Choose the integer
        # offset nearest to betabar=1.4 in log space, then hit every T_j exactly.
        c = (1 - 1 / self.Lambda) / math.log(self.Lambda)
        offset = round(3 - 2 * z + 2 * math.log(c / 1.4, self.Lambda)) + self.shift
        beta = c * self.Lambda ** ((3 - offset) / 2 - z)
        return self.k * np.array(model.temperature_indices) + offset, beta

    def nmax(self, model):
        return self.k * model.temperature_indices[-1] + 1


PRIMARY = Series("primary", 4)
STUDY = (
    PRIMARY,
    Series("medium", 3),
    Series("coarse", 2),
    Series("fewer", 4, 1000),
    Series("earlier", 4, shift=-1),
)


def parameters(model, series, z, system):
    _, beta = series.schedule(model, z)
    extra = f"[extra]\ndelta=0\nU={model.U}\nGamma={model.Gamma}\n\n" if system == "SIAM" else ""
    return f"""{extra}[param]
model={system}
symtype=ISO
band=flat
bandrescale=1
discretization=Z
tri=old
Lambda={series.Lambda:.17g}
z={z}
Ninit=0
Nmax={series.nmax(model)}
keep={series.keep}
keepenergy=-1
safeguard=1e-7
calc0=true
betabar={beta:.17g}
prec_td=17
width_td=25
diag=dsyevd
diagratio=1
diag_mode=serial
data_has_rescaled_energies=false
done=true
dumpflow=1
"""


def sweep(problem, jobs, series=STUDY):
    """Run each calculation in its own directory, retaining all original outputs."""
    root = Path("runs") / problem.id
    root.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(prefix="nrg-", dir=root))
    print(f"NRG Ljubljana inputs, logs and outputs: {work}", flush=True)

    def run(task):
        case, z, system = task
        directory = work / case.name / str(z) / system
        directory.mkdir(parents=True)
        param = parameters(problem.model, case, z, system)
        info = nrg.execute({"param": param}, directory)
        (directory / "provenance.json").write_text(json.dumps(info, indent=2) + "\n")

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for case in series:
            list(pool.map(run, product([case], TWISTS, SYSTEMS)))
            print(f"{case.name}: completed {len(TWISTS)} SIAM/host pairs", flush=True)
    return work


def _read_run(model, case, z, system, directory):
    """Keep the original shell grid, entropy and total spin variance."""
    param = parameters(model, case, z, system)
    info = json.loads((directory / "provenance.json").read_text())
    if not (directory / "DONE").is_file() or (directory / "param").read_text() != param:
        raise ValueError(f"{directory}: incomplete run or wrong parameters")
    if info["input_sha256"]["param"] != sha256(param.encode()).hexdigest():
        raise ValueError(f"{directory}: wrong input digest")
    flow = json.loads((directory / "flow.json").read_text())
    if flow["param_file"] != param or flow["symtype"] != "ISO" or flow["Nmax"] != case.nmax(model):
        raise ValueError(f"{directory}: inconsistent Wilson chain metadata")
    chain = flow["chain"]
    max_error("bath onsite terms", chain["zeta"], np.zeros((1, case.nmax(model) + 1)), 0)
    path = directory / "td"
    with path.open() as stream:
        if stream.readline().split() != ["#", "T", "<Sz^2>", "<Q^2>", "<E>", "<E^2>", "C", "F", "S"]:
            raise ValueError(f"{path}: unexpected ISO thermodynamics header")
        rows = np.loadtxt(stream, ndmin=2)
    if rows.shape != (case.nmax(model) + 1, 8) or not np.isfinite(rows).all():
        raise ValueError(f"{path}: invalid thermodynamic table")
    max_error("S = beta(E-F)", rows[:, 7], rows[:, 3] - rows[:, 6], 1e-12)
    return info, rows[:, [0, 7, 1]], chain["xi"][0]


def collect(problem, work, series=STUDY):
    """Check that the two systems in each subtraction used the same bath."""
    evidence = {}
    inputs = sha256()
    versions = None
    for case in series:
        tables = {name: [] for name in (*SYSTEMS, "xi")}
        for z in TWISTS:
            pair = work / case.name / str(z)
            for system in SYSTEMS:
                info, table, xi = _read_run(problem.model, case, z, system, pair / system)
                inputs.update(info.pop("input_sha256")["param"].encode())
                if versions is not None and info != versions:
                    raise ValueError(f"{pair}: mixed solver versions or platforms")
                versions = info
                tables[system].append(table)
                if system == "SIAM":
                    tables["xi"].append(xi)
                else:
                    max_error("matched chain", xi, tables["xi"][-1], 0)
        for name, table in tables.items():
            evidence[f"shells/{case.name}/{name}"] = np.asarray(table, dtype=np.float64)
    return evidence, {**versions, "inputs_sha256": inputs.hexdigest()}


def check_temperatures(actual, expected):
    """Use a relative grid tolerance even at the lowest temperature."""
    if actual.shape != expected.shape:
        raise ValueError(f"T: expected {expected.shape}, got {actual.shape}")
    return max_error("T/T_expected", actual / expected, np.ones_like(expected), GRID_RTOL)


def _subtract(model, case, evidence):
    """Validate all grids and both seeds before taking matched differences."""
    root = f"shells/{case.name}"
    nmax = case.nmax(model)
    shape = (len(TWISTS), nmax + 1)
    full, clean, xi = (evidence[f"{root}/{key}"] for key in (*SYSTEMS, "xi"))
    if full.shape != (*shape, 3) or clean.shape != full.shape or xi.shape != shape:
        raise ValueError(f"{root}: incomplete shell data")
    if not np.isfinite(full).all() or not np.isfinite(clean).all():
        raise ValueError(f"{root}: nonfinite thermodynamics")
    max_error("matched temperatures", full[:, :, 0], clean[:, :, 0], 0)
    differences = []
    checks = []
    for i, z in enumerate(TWISTS):
        indices, _ = case.schedule(model, z)
        grid = full[i, :, 0]
        offset = indices[0] - case.k
        expected = 10.0 ** ((offset - np.arange(nmax + 1)) / (2 * case.k))
        grid_error = check_temperatures(grid, expected)
        seed = thermo.dimer(float(model.U), float(model.Gamma), grid[0])
        seed_error = max_error("SIAM dimer", full[i, 0, 1:], seed, 1e-12)
        max_error("free orbital", clean[i, 0, 1:], [math.log(4), 1 / 8], 1e-12)
        hopping = thermo.hoppings(case.Lambda, z, nmax)
        chain_error = max_error("xi/xi_expected", xi[i] / hopping, np.ones(nmax + 1), 1e-12)
        # A shell with index N has N+1 host orbitals and uses exactly N hoppings.
        exact = np.array([thermo.host(hopping[:n], grid[n]) for n in indices])
        host_error = np.max(np.abs(clean[i, indices, 1:] - exact), axis=0)
        if not np.all(host_error <= HOST_ATOL):
            raise ValueError(f"{root}, z={z}: free-chain check failed: {host_error}")
        checks.append((grid_error, seed_error, chain_error, *host_error))
        differences.append(full[i, indices, 1:] - clean[i, indices, 1:])
    names = ("relative_T", "dimer", "relative_xi", "host_S", "host_Tchi")
    return np.array(differences), dict(zip(names, np.max(checks, axis=0)))


def evaluate(model, evidence):
    """Reduce all runs on a common temperature grid, without interpolation."""
    curves, checks = {}, {}
    for case in STUDY:
        pairs, residuals = _subtract(model, case, evidence)
        curves[case.name] = pairs.mean(axis=0)
        if case == PRIMARY:
            curves["four_twists"] = pairs[1::2].mean(axis=0)
            # Opposite parities at matched T and betabar. Retain the residual
            # spread even when the four- and eight-twist means nearly coincide.
            paired = (pairs[:4] + pairs[4:]) / 2
            spread = np.max(np.abs(paired - curves[case.name]), axis=0)
        checks[case.name] = {
            "Lambda": case.Lambda,
            "keep": case.keep,
            "Nmax": case.nmax(model),
            "max_error": residuals,
        }

    values = {"thermo/T": 10.0 ** (-0.5 * np.asarray(model.temperature_indices))}
    central = curves.pop(PRIMARY.name)
    shifts = {name: np.abs(curve - central) for name, curve in curves.items()}
    # Empirical sensitivity, not a statistical interval or a Lambda -> 1 fit.
    discretization = np.maximum(shifts["medium"], shifts["coarse"])
    error = discretization + shifts["fewer"] + shifts["earlier"] + spread
    for j, key in enumerate(OBSERVABLES):
        values[f"thermo/{key}"] = central[:, j]
        values[f"uncertainty/{key}"] = error[:, j]
        values[f"convergence/pair_spread/{key}"] = spread[:, j]
        for name, curve in curves.items():
            values[f"convergence/{name}/{key}"] = curve[:, j]
    return values, {
        "twists": TWISTS,
        "runs": len(STUDY) * len(TWISTS) * len(SYSTEMS),
        "host_atol": dict(zip(("S", "Tchi"), HOST_ATOL)),
        "grid_rtol": GRID_RTOL,
        "series": checks,
        "max_abs_shift": {
            name: dict(zip(OBSERVABLES, shift.max(axis=0))) for name, shift in shifts.items()
        },
        "max_pair_spread": dict(zip(OBSERVABLES, spread.max(axis=0))),
        "max_estimated_abs_error": dict(zip(OBSERVABLES, error.max(axis=0))),
    }


def _identity(problem):
    return {
        "format": FORMAT,
        "id": problem.id,
        "revision": problem.revision,
        "problem_yaml": problem.specification,
        "problem_sha256": problem.digest,
        "method": "NRG Ljubljana (ISO, Z, matched shell subtraction)",
        "shell_columns": "T/D S Sz_tot_squared",
        "twists": TWISTS,
    }


def _unit(key):
    if key.endswith("/xi") or key == "thermo/T":
        return "D"
    if key.endswith(("/SIAM", "/CLEAN")):
        return "D 1 1"
    return "1"


def _digest(evidence):
    """Include even the intermediate shells not sampled by the publication grid."""
    digest = sha256()
    for key in sorted(evidence):
        digest.update(key.encode())
        digest.update(evidence[key].astype("<f8", copy=False).tobytes())
    return digest.hexdigest()


def generate(problem, destination, work):
    """Package a completed native sweep together with the reduced data."""
    evidence, info = collect(problem, work)
    values, _ = evaluate(problem.model, evidence)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(destination, "x") as archive:
        archive.attrs.update(_identity(problem))
        archive.attrs["nrg_provenance"] = json.dumps(info, sort_keys=True)
        archive.attrs["shells_sha256"] = _digest(evidence)
        archive.attrs["python"] = platform.python_version()
        archive.attrs["numpy"] = np.__version__
        archive.attrs["h5py"] = h5py.__version__
        for key, value in (evidence | values).items():
            ds = archive.create_dataset(key, data=value, track_times=False)
            ds.attrs["unit"] = _unit(key)
        for key in OBSERVABLES:
            ds = archive[f"thermo/{key}"]
            ds.attrs["estimated_abs_error"] = values[f"uncertainty/{key}"].max()
            ds.attrs["uncertainty_path"] = f"/uncertainty/{key}"
        for case in STUDY:
            group = archive[f"shells/{case.name}"]
            group.attrs["Lambda"] = case.Lambda
            group.attrs["keep"] = case.keep
            group.attrs["betabar"] = [case.schedule(problem.model, z)[1] for z in TWISTS]
            group.attrs["indices"] = [case.schedule(problem.model, z)[0] for z in TWISTS]


def verify(problem, path):
    """Reconstruct the thermodynamics and sensitivity estimates from archived NRG shells."""
    with h5py.File(path, "r") as archive:
        for key, expected in _identity(problem).items():
            if not np.array_equal(archive.attrs[key], expected):
                raise ValueError(f"{path}: inconsistent {key}")
        info = json.loads(archive.attrs["nrg_provenance"])
        if (
            not info["platform"]
            or not all(info["versions"][tool] for tool in ("nrginit++", "nrg"))
            or len(info["inputs_sha256"]) != 64
            or not all(archive.attrs[field] for field in ("python", "numpy", "h5py"))
        ):
            raise ValueError(f"{path}: missing NRG provenance")
        evidence = {}
        for case in STUDY:
            root = f"shells/{case.name}"
            attrs = archive[root].attrs
            indices, betas = zip(*(case.schedule(problem.model, z) for z in TWISTS))
            max_error("betabar", attrs["betabar"], betas, 1e-14)
            max_error("Lambda", attrs["Lambda"], case.Lambda, 1e-14)
            if attrs["keep"] != case.keep or not np.array_equal(attrs["indices"], indices):
                raise ValueError(f"{root}: wrong truncation or shell selection")
            for name in (*SYSTEMS, "xi"):
                key = f"{root}/{name}"
                evidence[key] = archive[key][()]
        if _digest(evidence) != archive.attrs["shells_sha256"]:
            raise ValueError(f"{path}: shell data digest mismatch")
        values, checks = evaluate(problem.model, evidence)
        keys = set()
        archive.visititems(lambda k, obj: keys.add(k) if isinstance(obj, h5py.Dataset) else None)
        if keys != set(evidence) | set(values):
            raise ValueError(f"{path}: missing or extra datasets")
        for key in keys:
            ds = archive[key]
            if ds.dtype != np.float64 or ds.attrs["unit"] != _unit(key):
                raise ValueError(f"{key}: inconsistent type or unit")
            if key == "thermo/T":
                check_temperatures(ds[()], values[key])
            elif key in values:
                max_error(key, ds[()], values[key], 1e-14)
        for key in OBSERVABLES:
            attrs = archive[f"thermo/{key}"].attrs
            if attrs["uncertainty_path"] != f"/uncertainty/{key}":
                raise ValueError(f"{key}: wrong uncertainty dataset")
            max_error(key, attrs["estimated_abs_error"], values[f"uncertainty/{key}"].max(), 1e-14)
    return values, checks, info


def reproduce(problem, path, jobs):
    """Repeat the eight primary pairs and check each twist before averaging."""
    primary = (PRIMARY,)
    evidence, info = collect(problem, sweep(problem, jobs, primary), primary)
    _subtract(problem.model, PRIMARY, evidence)
    errors = {}
    with h5py.File(path, "r") as archive:
        for key, values in evidence.items():
            errors[key] = max_error(key, values, archive[key][()], REPLAY_ATOL)
    return {**info, "max_abs_error": errors, "atol": REPLAY_ATOL}
