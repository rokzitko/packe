"""Matched Wilson-chain thermodynamics for continuum impurity models."""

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
from .reference import FORMAT, Pseudogap, TwoChannelKondo, max_error

TWISTS = tuple(i / 8 for i in range(1, 9))
SYSTEMS = ("SIAM", "CLEAN")
OBSERVABLES = ("S_imp", "Tchi_imp")
REPLAY_ATOL = 1e-8
GRID_RTOL = 1e-13
HOST_ATOL = (2e-5, 1e-6)  # S, T chi; applies also to the lower-retention series.
PLATEAU = (16, 18)  # T/D = 1e-8 and 1e-9, entropy diagnostics only.


@dataclass(frozen=True)
class Series:
    """k shells per half decade: Lambda = 10^(1/k)."""

    name: str
    k: int
    keep: int = 1500
    shift: int = 0
    keepenergy: float = -1
    target_beta: float = 1.4

    @property
    def Lambda(self):
        return 10 ** (1 / self.k)

    def _offset(self, z):
        # T_N = c * Lambda^((1-N)/2 + 1-z) / betabar. Choose the integer
        # offset nearest to target_beta in log space, then hit every T_j exactly.
        c = (1 - 1 / self.Lambda) / math.log(self.Lambda)
        offset = round(3 - 2 * z + 2 * math.log(c / self.target_beta, self.Lambda)) + self.shift
        beta = c * self.Lambda ** ((3 - offset) / 2 - z)
        return offset, beta

    def schedule(self, model, z, *, plateau=False):
        offset, beta = self._offset(z)
        indices = PLATEAU if plateau else model.temperature_indices
        return self.k * np.array(indices) + offset, beta

    def nmax(self, model):
        if isinstance(model, Pseudogap):
            return self.k * model.temperature_indices[-1] + self._offset(TWISTS[0])[0]
        if isinstance(model, TwoChannelKondo):
            # The smallest twist has the largest shell offset.
            last = max(PLATEAU[-1], model.temperature_indices[-1])
            offset, _ = self._offset(TWISTS[0])
            return self.k * last + offset
        # Keep the same SIAM chain length when sampling an earlier shell.
        return self.k * model.temperature_indices[-1] + 1


PRIMARY = Series("primary", 4)
STUDY = (
    PRIMARY,
    Series("medium", 3),
    Series("coarse", 2),
    Series("fewer", 4, 1000),
    Series("earlier", 4, shift=-1),
)


@dataclass(frozen=True)
class Study:
    series: tuple[Series, ...]
    systems: tuple[str, str]
    symmetry: str
    channels: int
    host_atol: tuple[float, float]


SIAM = Study(STUDY, SYSTEMS, "ISO", 1, HOST_ATOL)
PSEUDOGAP = Study(
    (Series("coarse", 2, 600, target_beta=1.2), Series("fine", 3, 1200, target_beta=1.2)),
    SYSTEMS,
    "QS",
    1,
    (1e-3, 5e-5),  # Both free-fermion systems, before host subtraction.
)
KONDO = Study(
    (
        Series("primary", 2, 8000, keepenergy=14, target_beta=1.0),
        Series("finer", 3, 8000, keepenergy=10),
        Series("fewer", 2, 8000, keepenergy=13, target_beta=1.0),
        Series("earlier", 2, 8000, keepenergy=14),
    ),
    ("KONDO", "CLEAN"),
    "SP2KSU2",
    2,
    (0.003, 0.00015),
)


def study(model):
    if isinstance(model, Pseudogap):
        return PSEUDOGAP
    return KONDO if isinstance(model, TwoChannelKondo) else SIAM


def initializer(model, system):
    if isinstance(model, TwoChannelKondo):
        flags = ("--bath-only",) if system == "CLEAN" else ()
        return ("instantiate", "--sp2k-kondo", *flags)
    return ("nrginit++",)


def parameters(model, series, z, system):
    _, beta = series.schedule(model, z)
    if isinstance(model, TwoChannelKondo):
        # Use QR for the highly degenerate free bath. Some dsyevd builds
        # return unsorted eigenvalues for these blocks.
        diag = "dsyev" if system == "CLEAN" else "dsyevd"
        return f"""[param]
symtype=SP2KSU2
band=flat
bandrescale=1
Lambda={series.Lambda:.17g}
z={z}
discretization=Z
Nmax={series.nmax(model)}
calc0=true
betabar={beta:.17g}
keep={series.keep}
keepenergy={series.keepenergy}
fixeps=1e-10
safeguard=1e-8
width_td=26
prec_td=17
diag={diag}
diag_mode=serial
dumpflow=5
done=true
[extra]
channels=2
spin=1/2
jz={model.J}
jperp={model.J}
"""
    extra = ""
    if isinstance(model, Pseudogap):
        # Gamma=-1 uses the integrated hybridization in theta.dat. Use QR
        # for both highly degenerate noninteracting spectra.
        if system == "SIAM":
            extra = "[extra]\ndelta=0\nU=0\nGamma=-1\n\n"
        symmetry, band, tri, diag = "QS", "manual", "manual", "dsyev"
    else:
        if system == "SIAM":
            extra = f"[extra]\ndelta=0\nU={model.U}\nGamma={model.Gamma}\n\n"
        symmetry, band, tri, diag = "ISO", "flat", "old", "dsyevd"
    return f"""{extra}[param]
model={system}
symtype={symmetry}
band={band}
bandrescale=1
discretization=Z
tri={tri}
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
diag={diag}
diagratio=1
diag_mode=serial
data_has_rescaled_energies=false
done=true
dumpflow=1
"""


def _chain_inputs(model, case, z):
    if not isinstance(model, Pseudogap):
        return {}
    xi = thermo.hoppings(case.Lambda, z, case.nmax(model), exponent=0.5)
    return {
        "theta.dat": f"{4 * float(model.Gamma_0) / 3:.17g}\n",
        "xi.dat": "".join(f"{t:.17g}\n" for t in xi),
        "zeta.dat": "0\n" * len(xi),
    }


def _run(directory, model, case, z, system, chain):
    directory.mkdir(parents=True)
    param = parameters(model, case, z, system)
    command = initializer(model, system)
    # QR on the largest two-channel bath blocks can take several minutes.
    timeout = 3600 if isinstance(model, TwoChannelKondo) else 600
    info = nrg.execute({"param": param, **chain}, directory, command, timeout=timeout)
    if isinstance(model, TwoChannelKondo):
        info["initializer"] = command
    (directory / "provenance.json").write_text(json.dumps(info, indent=2) + "\n")


def sweep(problem, jobs, series=None):
    """Run each calculation in its own directory, retaining all original outputs."""
    plan = study(problem.model)
    if series is None:
        series = plan.series
    root = Path("runs") / problem.id
    root.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(prefix="nrg-", dir=root))
    print(f"NRG Ljubljana inputs, logs and outputs: {work}", flush=True)

    def run(task):
        case, z, system = task
        directory = work / case.name / str(z) / system
        _run(directory, problem.model, case, z, system, chains[z])

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for case in series:
            # Prepare high-precision manual chains outside the worker threads.
            chains = {z: _chain_inputs(problem.model, case, z) for z in TWISTS}
            list(pool.map(run, product([case], TWISTS, plan.systems)))
            print(f"{case.name}: completed {len(TWISTS)} {plan.systems[0]}/host pairs", flush=True)
    return work


def _check_kondo_flow(directory, model, case, system):
    """Check spin, exchange convention and energy truncation in the native run."""
    for tool in ("instantiate", "nrg"):
        if "WARNING:" in (directory / f"{tool}.log").read_text():
            raise ValueError(f"{directory}: check warnings in {tool}.log")
    with (directory / "flow.jsonl").open() as stream:
        records = [json.loads(line) for line in stream]
    if [r["N"] for r in records] != list(range(case.nmax(model) + 1)):
        raise ValueError(f"{directory}: incomplete Kondo flow")
    if any(not 0 < r["nkept"] < case.keep for r in records):
        raise ValueError(f"{directory}: empty shell or multiplet cap reached")
    seed = records[0]
    if system == "KONDO":
        energy, spin, degeneracy = thermo.kondo_levels(float(model.J))
    else:
        energy, spin, degeneracy = np.zeros(3), [1, 2, 3], [5, 8, 3]
    if seed["nkept_states"] != sum(degeneracy) or not seed["nlevels"] == seed["nkept"] == len(energy):
        raise ValueError(f"{directory}: wrong seed dimension")
    levels = seed["levels"]
    # flow.jsonl reports excitation energies in shell units to 12 significant digits.
    actual = [seed["E0"] + seed["omega"] * e for e, _, _, _ in levels]
    max_error("seed energy", actual, energy, 5e-12)
    max_error("seed spin multiplicity", [qn[0] for _, qn, _, _ in levels], spin, 0)
    max_error("seed degeneracy", [d for _, _, d, _ in levels], degeneracy, 0)
    return max(r["nkept"] for r in records)


def _read_run(model, case, z, system, directory):
    """Keep the original shell grid, entropy and total spin variance."""
    plan = study(model)
    param = parameters(model, case, z, system)
    info = json.loads((directory / "provenance.json").read_text())
    files = {"param": param, **_chain_inputs(model, case, z)}
    if not (directory / "DONE").is_file() or any(
        (directory / k).read_text() != v for k, v in files.items()
    ):
        raise ValueError(f"{directory}: incomplete run or wrong parameters")
    if info["input_sha256"] != {k: sha256(v.encode()).hexdigest() for k, v in files.items()}:
        raise ValueError(f"{directory}: wrong input digest")
    flow = json.loads((directory / "flow.json").read_text())
    if (
        flow["param_file"] != param
        or flow["symtype"] != plan.symmetry
        or flow["channels"] != plan.channels
        or flow["Nmax"] != case.nmax(model)
    ):
        raise ValueError(f"{directory}: inconsistent Wilson chain metadata")
    chain = flow["chain"]
    max_error("bath onsite terms", chain["zeta"], np.zeros((plan.channels, case.nmax(model) + 1)), 0)
    extra = ["<Q^2>"]
    if plan is KONDO:
        extra = ["Tchi_z"]
        if info.pop("initializer") != list(initializer(model, system)):
            raise ValueError(f"{directory}: wrong initializer")
        max_error("identical channels", chain["xi"], [chain["xi"][0]] * plan.channels, 0)
        info["peak_kept"] = _check_kondo_flow(directory, model, case, system)
    if plan is PSEUDOGAP:
        extra = ["<Q>", "<Q^2>"]
        for tool in ("nrginit++", "nrg"):
            if "WARNING:" in (directory / f"{tool}.log").read_text():
                raise ValueError(f"{directory}: check warnings in {tool}.log")
    path = directory / "td"
    with path.open() as stream:
        if stream.readline().split() != ["#", "T", "<Sz^2>", *extra, "<E>", "<E^2>", "C", "F", "S"]:
            raise ValueError(f"{path}: unexpected {plan.symmetry} thermodynamics header")
        rows = np.loadtxt(stream, ndmin=2)
    if rows.shape != (case.nmax(model) + 1, 7 + len(extra)) or not np.isfinite(rows).all():
        raise ValueError(f"{path}: invalid thermodynamic table")
    max_error("S = beta(E-F)", rows[:, -1], rows[:, -5] - rows[:, -2], 1e-12)
    if plan is KONDO:
        max_error("Tchi_z = <Sz^2>", rows[:, 2], rows[:, 1], 1e-12)
    return info, rows[:, [0, -1, 1]], chain["xi"][0]


def collect(problem, work, series=None):
    """Check that the two systems in each subtraction used the same bath."""
    plan = study(problem.model)
    if series is None:
        series = plan.series
    evidence = {}
    inputs = sha256()
    versions = None
    peak_kept = {}
    for case in series:
        tables = {name: [] for name in (*plan.systems, "xi")}
        for z in TWISTS:
            pair = work / case.name / str(z)
            for system in plan.systems:
                info, table, xi = _read_run(problem.model, case, z, system, pair / system)
                if plan is KONDO:
                    peak_kept[case.name] = max(peak_kept.get(case.name, 0), info.pop("peak_kept"))
                    inputs.update(" ".join(initializer(problem.model, system)).encode())
                for _, digest in sorted(info.pop("input_sha256").items()):
                    inputs.update(digest.encode())
                if versions is not None and info != versions:
                    raise ValueError(f"{pair}: mixed solver versions or platforms")
                versions = info
                tables[system].append(table)
                if system == plan.systems[0]:
                    tables["xi"].append(xi)
                else:
                    max_error("matched chain", xi, tables["xi"][-1], 0)
        for name, table in tables.items():
            evidence[f"shells/{case.name}/{name}"] = np.asarray(table, dtype=np.float64)
    if peak_kept:
        versions["peak_kept"] = peak_kept
        versions["initializers"] = {s: initializer(problem.model, s) for s in plan.systems}
    return evidence, {**versions, "inputs_sha256": inputs.hexdigest()}


def check_temperatures(actual, expected, *, label="T"):
    """Use a relative grid tolerance even at the lowest temperature."""
    if actual.shape != expected.shape:
        raise ValueError(f"{label}: expected {expected.shape}, got {actual.shape}")
    return max_error(f"{label}/{label}_expected", actual / expected, np.ones_like(expected), GRID_RTOL)


def compare_pseudogap(model, data, evidence):
    """Resolve the finite-chain and many-body truncation errors against an exact continuum."""
    plan = PSEUDOGAP
    coupling = math.sqrt(4 * float(model.Gamma_0) / (3 * math.pi))
    target = np.column_stack([data[f"thermo/{key}"] for key in OBSERVABLES])
    report = {
        "runs": len(plan.series) * len(TWISTS) * len(plan.systems),
        "twists": TWISTS,
        "grid_rtol": GRID_RTOL,
        "shell_atol": dict(zip(("S", "Tchi"), plan.host_atol)),
        "T": data["thermo/T"].tolist(),
        "series": {},
    }
    for case in plan.series:
        root = f"shells/{case.name}"
        nmax = case.nmax(model)
        full, clean, xi = (evidence[f"{root}/{key}"] for key in (*plan.systems, "xi"))
        max_error("matched temperatures", full[:, :, 0], clean[:, :, 0], 0)
        pairs, exact = [], []
        residuals = {s: np.zeros(2) for s in plan.systems}
        for i, z in enumerate(TWISTS):
            indices, _ = case.schedule(model, z)
            grid = full[i, :, 0]
            offset = indices[0] - case.k
            check_temperatures(grid, 10.0 ** ((offset - np.arange(nmax + 1)) / (2 * case.k)))
            check_temperatures(grid[indices], data["thermo/T"])
            hopping = thermo.hoppings(case.Lambda, z, nmax, exponent=0.5)
            max_error("manual chain", xi[i], hopping, 0)
            traces = {}
            for name, rows, prefix in (("SIAM", full, (coupling,)), ("CLEAN", clean, ())):
                # Both Hamiltonians are quadratic. Check every shell before
                # subtracting, including the exact zero mode of odd chains.
                modes = np.array(
                    [thermo.host(prefix + hopping[:n], t, paired=True) for n, t in enumerate(grid)]
                )
                max_error(f"{name} seed", rows[i, 0, 1:], modes[0], 1e-12)
                error = np.max(np.abs(rows[i, :, 1:] - modes), axis=0)
                if not np.all(error <= plan.host_atol):
                    raise ValueError(f"{root}, z={z}: {name} free-chain check failed: {error}")
                residuals[name] = np.maximum(residuals[name], error)
                traces[name] = modes[indices]
            pairs.append(full[i, indices, 1:] - clean[i, indices, 1:])
            exact.append(traces["SIAM"] - traces["CLEAN"])
        native, chain = np.mean(pairs, axis=0), np.mean(exact, axis=0)
        atol = (2e-3, 3e-4) if case.name == "coarse" else (3e-4, 5e-5)
        errors = {
            key: max_error(f"{case.name} {key}", native[:, j], target[:, j], atol[j])
            for j, key in enumerate(OBSERVABLES)
        }
        report["series"][case.name] = {
            "Lambda": case.Lambda,
            "keep": case.keep,
            "Nmax": nmax,
            "target_beta": case.target_beta,
            "max_shell_error": {s: dict(zip(("S", "Tchi"), v)) for s, v in residuals.items()},
            "nrg": dict(zip(OBSERVABLES, native.T.tolist())),
            "untruncated": dict(zip(OBSERVABLES, chain.T.tolist())),
            "max_truncation_shift": dict(zip(OBSERVABLES, np.max(np.abs(native - chain), axis=0))),
            "max_abs_error": errors,
            "continuum_atol": dict(zip(OBSERVABLES, atol)),
        }
    return report


def _subtract(model, case, evidence):
    """Validate all grids and both seeds before taking matched differences."""
    plan = study(model)
    root = f"shells/{case.name}"
    nmax = case.nmax(model)
    shape = (len(TWISTS), nmax + 1)
    full, clean, xi = (evidence[f"{root}/{key}"] for key in (*plan.systems, "xi"))
    if full.shape != (*shape, 3) or clean.shape != full.shape or xi.shape != shape:
        raise ValueError(f"{root}: incomplete shell data")
    if not np.isfinite(full).all() or not np.isfinite(clean).all():
        raise ValueError(f"{root}: nonfinite thermodynamics")
    max_error("matched temperatures", full[:, :, 0], clean[:, :, 0], 0)
    differences = []
    exact_host_control = []
    checks = []
    for i, z in enumerate(TWISTS):
        indices, _ = case.schedule(model, z)
        grid = full[i, :, 0]
        offset = indices[0] - case.k
        expected = 10.0 ** ((offset - np.arange(nmax + 1)) / (2 * case.k))
        grid_error = check_temperatures(grid, expected)
        hopping = thermo.hoppings(case.Lambda, z, nmax)
        chain_error = max_error("xi/xi_expected", xi[i] / hopping, np.ones(nmax + 1), 1e-12)
        if plan is KONDO:
            indices = np.concatenate((indices, case.schedule(model, z, plateau=True)[0]))
            seed = thermo.kondo_seed(float(model.J), grid[0])
            extension = thermo.kondo_extension(float(model.J), hopping[0], grid[1])
            local = {
                "seed": max_error("Kondo seed", full[i, 0, 1:], seed, 1e-12),
                "extension": max_error("first Kondo extension", full[i, 1, 1:], extension, 1e-12),
            }
        else:
            seed = thermo.dimer(float(model.U), float(model.Gamma), grid[0])
            local = {"dimer": max_error("SIAM dimer", full[i, 0, 1:], seed, 1e-12)}
        free = plan.channels * np.array([math.log(4), 1 / 8])
        max_error("free seed", clean[i, 0, 1:], free, 1e-12)
        # Shell N uses N hoppings per channel. Resolve +/- pairs for the cold Kondo probes.
        exact = plan.channels * np.array(
            [thermo.host(hopping[:n], grid[n], paired=plan is KONDO) for n in indices]
        )
        host_error = np.max(np.abs(clean[i, indices, 1:] - exact), axis=0)
        if not np.all(host_error <= plan.host_atol):
            raise ValueError(f"{root}, z={z}: free-chain check failed: {host_error}")
        if plan is KONDO and case == plan.series[0]:
            # Changing just the subtracted trace removes any cancellation of
            # truncation errors between the two runs. Keep this as a diagnostic.
            cold = slice(len(model.temperature_indices), None)
            exact_host_control.append(full[i, indices[cold], 1] - exact[cold, 0])
        checks.append(
            {
                "relative_T": grid_error,
                **local,
                "relative_xi": chain_error,
                "host_S": host_error[0],
                "host_Tchi": host_error[1],
            }
        )
        differences.append(full[i, indices, 1:] - clean[i, indices, 1:])
    residuals = {key: max(row[key] for row in checks) for key in checks[0]}
    return np.array(differences), residuals, exact_host_control


def _boundary_entropy(plateaus):
    """Compare colder shells with the independent T=0 result, without fitting it."""
    expected = math.log(2) / 2
    atol, drift_atol = 1e-4, 2e-5
    drift = {}
    for name, curve in plateaus.items():
        max_error(f"{name} boundary entropy", curve, np.full(len(PLATEAU), expected), atol)
        drift[name] = max_error(f"{name} entropy plateau drift", curve[0], curve[-1], drift_atol)
    primary = plateaus["primary"]
    return {
        "T": (10.0 ** (-0.5 * np.asarray(PLATEAU))).tolist(),
        "S_imp_zero": expected,
        "S_imp": {name: curve.tolist() for name, curve in plateaus.items()},
        "primary_minus_limit": (primary - expected).tolist(),
        "exact_host_minus_primary": (plateaus["exact_host"] - primary).tolist(),
        "atol": atol,
        "abs_drift": drift,
        "drift_atol": drift_atol,
    }


def evaluate(model, evidence):
    """Reduce all runs on a common temperature grid, without interpolation."""
    plan = study(model)
    curves, checks, plateaus = {}, {}, {}
    for case in plan.series:
        pairs, residuals, control = _subtract(model, case, evidence)
        if plan is KONDO:
            count = len(model.temperature_indices)
            plateaus[case.name] = pairs[:, count:, 0].mean(axis=0)
            if control:
                plateaus["exact_host"] = np.mean(control, axis=0)
            pairs = pairs[:, :count]
        curves[case.name] = pairs.mean(axis=0)
        if case == plan.series[0]:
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
        if plan is KONDO:
            checks[case.name].update(keepenergy=case.keepenergy, target_beta=case.target_beta)

    values = {"thermo/T": 10.0 ** (-0.5 * np.asarray(model.temperature_indices))}
    central = curves.pop("primary")
    shifts = {name: np.abs(curve - central) for name, curve in curves.items()}
    # Empirical sensitivity, not a statistical interval or a Lambda -> 1 fit.
    if plan is KONDO:
        # Compare meshes at the same target betabar. The finer chain also
        # requires a lower dimensionless energy cutoff.
        discretization = np.abs(curves["finer"] - curves["earlier"])
    else:
        discretization = np.maximum(shifts["medium"], shifts["coarse"])
    error = discretization + shifts["fewer"] + shifts["earlier"] + spread
    for j, key in enumerate(OBSERVABLES):
        values[f"thermo/{key}"] = central[:, j]
        values[f"uncertainty/{key}"] = error[:, j]
        values[f"convergence/pair_spread/{key}"] = spread[:, j]
        for name, curve in curves.items():
            values[f"convergence/{name}/{key}"] = curve[:, j]
    report = {
        "twists": TWISTS,
        "runs": len(plan.series) * len(TWISTS) * len(plan.systems),
        "host_atol": dict(zip(("S", "Tchi"), plan.host_atol)),
        "grid_rtol": GRID_RTOL,
        "series": checks,
        "max_abs_shift": {
            name: dict(zip(OBSERVABLES, shift.max(axis=0))) for name, shift in shifts.items()
        },
        "max_pair_spread": dict(zip(OBSERVABLES, spread.max(axis=0))),
        "max_estimated_abs_error": dict(zip(OBSERVABLES, error.max(axis=0))),
    }
    if plan is KONDO:
        report["boundary_entropy"] = _boundary_entropy(plateaus)
        report["max_mesh_shift"] = dict(zip(OBSERVABLES, discretization.max(axis=0)))
        values["diagnostics/T"] = np.array(report["boundary_entropy"]["T"])
        for name, entropy in plateaus.items():
            values[f"diagnostics/{name}/S_imp"] = entropy
    return values, report


def _identity(problem):
    return {
        "format": FORMAT,
        "id": problem.id,
        "revision": problem.revision,
        "problem_yaml": problem.specification,
        "problem_sha256": problem.digest,
        "method": f"NRG Ljubljana ({study(problem.model).symmetry}, Z, matched shell subtraction)",
        "shell_columns": "T/D S Sz_tot_squared",
        "twists": TWISTS,
    }


def _unit(key):
    if key.endswith(("/xi", "/T")):
        return "D"
    if key.endswith(("/SIAM", "/KONDO", "/CLEAN")):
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
        for case in study(problem.model).series:
            group = archive[f"shells/{case.name}"]
            group.attrs["Lambda"] = case.Lambda
            group.attrs["keep"] = case.keep
            group.attrs["betabar"] = [case.schedule(problem.model, z)[1] for z in TWISTS]
            group.attrs["indices"] = [case.schedule(problem.model, z)[0] for z in TWISTS]
            if isinstance(problem.model, TwoChannelKondo):
                group.attrs["keepenergy"] = case.keepenergy
                group.attrs["target_beta"] = case.target_beta
                group.attrs["plateau_indices"] = [
                    case.schedule(problem.model, z, plateau=True)[0] for z in TWISTS
                ]


def verify(problem, path):
    """Reconstruct the thermodynamics and sensitivity estimates from archived NRG shells."""
    plan = study(problem.model)
    with h5py.File(path, "r") as archive:
        for key, expected in _identity(problem).items():
            if not np.array_equal(archive.attrs[key], expected):
                raise ValueError(f"{path}: inconsistent {key}")
        info = json.loads(archive.attrs["nrg_provenance"])
        tool = initializer(problem.model, plan.systems[0])[0]
        if (
            not info["platform"]
            or not info["versions"][tool]
            or not info["versions"]["nrg"]
            or len(info["inputs_sha256"]) != 64
            or not all(archive.attrs[field] for field in ("python", "numpy", "h5py"))
        ):
            raise ValueError(f"{path}: missing NRG provenance")
        if plan is KONDO:
            commands = {s: list(initializer(problem.model, s)) for s in plan.systems}
            if info["initializers"] != commands:
                raise ValueError(f"{path}: wrong Kondo initializers")
        evidence = {}
        for case in plan.series:
            root = f"shells/{case.name}"
            attrs = archive[root].attrs
            indices, betas = zip(*(case.schedule(problem.model, z) for z in TWISTS))
            max_error("betabar", attrs["betabar"], betas, 1e-14)
            max_error("Lambda", attrs["Lambda"], case.Lambda, 1e-14)
            if attrs["keep"] != case.keep or not np.array_equal(attrs["indices"], indices):
                raise ValueError(f"{root}: wrong truncation or shell selection")
            if plan is KONDO:
                probes = [case.schedule(problem.model, z, plateau=True)[0] for z in TWISTS]
                if (
                    attrs["keepenergy"] != case.keepenergy
                    or not 0 < info["peak_kept"][case.name] < case.keep
                    or attrs["target_beta"] != case.target_beta
                    or not np.array_equal(attrs["plateau_indices"], probes)
                ):
                    raise ValueError(f"{root}: wrong Kondo cutoff or shell selection")
            for name in (*plan.systems, "xi"):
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
            if key.endswith("/T"):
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
    primary = study(problem.model).series[:1]
    evidence, info = collect(problem, sweep(problem, jobs, primary), primary)
    _subtract(problem.model, primary[0], evidence)
    errors = {}
    with h5py.File(path, "r") as archive:
        for key, values in evidence.items():
            errors[key] = max_error(key, values, archive[key][()], REPLAY_ATOL)
    return {**info, "max_abs_error": errors, "atol": REPLAY_ATOL}
