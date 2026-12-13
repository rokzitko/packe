"""Continuum dynamics from unbroadened NRG Ljubljana spectral weights."""

import json
import math
import platform
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np

from . import continuum, nrg, thermo
from .continuum import TWISTS, Series
from .reference import FORMAT, max_error

BINS = 500
# The solver omits trimmed bins. Keep both signs on one common log mesh.
LOG_MIN, LOG_MAX = -13 * BINS, 3 * BINS
ENERGY = 10.0 ** (np.arange(LOG_MIN, LOG_MAX + 1) / BINS)
ANDERSON = (Series("primary", 4, 800), Series("coarser", 3, 800), Series("fewer", 4, 500))
KONDO = (
    Series("primary", 2, 8000, keepenergy=14, target_beta=1.8),
    Series("finer", 3, 8000, keepenergy=10, target_beta=1.8),
    Series("fewer", 2, 8000, keepenergy=13, target_beta=1.8),
    Series("window", 2, 8000, keepenergy=14, target_beta=2.3),
)


def study(model):
    return KONDO if model.scattering else ANDERSON


def _patch_window(case):
    return 2.0 if case.name == "window" else 1.6


def parameters(model, case, z):
    common = f"""T={model.T}
prec_xy=17
savebins=true
broaden=false
bins={BINS}
"""
    if model.scattering:
        # Match the transport temperature to the td grid, not the fixed spectral T.
        _, beta = case.schedule(model.band, z)
        param = continuum.parameters(model.band, case, z, "KONDO")
        settings = f"""{common}ops=f0 T_imp
specgt=f0-f0 T_imp-T_imp
gtp={1 / beta:.17g}
specd=f0-f0 T_imp-T_imp
finite=true
NN1=true
goodE={_patch_window(case)}
"""
        return param.replace("[extra]", settings + "[extra]")
    ops = "A_d sigma_d q_d^2"
    pairs = "A_d-A_d"
    if not model.free:
        ops += " B_d"
        pairs += " B_d-A_d B_d-B_d"
    return f"""[extra]
delta=0
U={model.band.U}
Gamma={model.band.Gamma}

[param]
model=SIAM
symtype=QS
band=flat
bandrescale=1
discretization=Z
tri=old
Lambda={case.Lambda:.17g}
z={z}
Ninit=0
Nmax={18 * case.k}
keep={case.keep}
keepenergy=-1
safeguard=1e-7
calc0=true
prec_td=17
width_td=25
diag={"dsyev" if model.free else "dsyevd"}
diagratio=1
diag_mode=serial
data_has_rescaled_energies=false
done=true
dumpflow=1
{common}ops={ops}
specd={pairs}
spect=sigma_d-sigma_d
fdm=true
fdmexpv=true
prec_custom=17
fdmmats=true
mats=2
"""


def initializer(model):
    return continuum.initializer(model.band, "KONDO" if model.scattering else "SIAM")


def sweep(problem, jobs, series=None):
    model = problem.model
    root = Path("runs") / problem.id
    root.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(prefix="nrg-", dir=root))
    print(f"NRG Ljubljana inputs, logs and outputs: {work}", flush=True)

    def run(z):
        directory = work / case.name / str(z)
        directory.mkdir(parents=True)
        inputs = {"param": parameters(model, case, z)}
        info = nrg.execute(inputs, directory, initializer(model), timeout=3600)
        (directory / "provenance.json").write_text(json.dumps(info, indent=2) + "\n")

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for case in series or study(model):
            list(pool.map(run, TWISTS))
            print(f"{case.name}: completed {len(TWISTS)} twists", flush=True)
    return work


def _operators(model):
    if model.scattering:
        return {"electron": "spec_FT_dens_f0-f0", "vertex": "spec_FT_dens_T_imp-T_imp"}
    ops = {"dd": "spec_FDM_dens_A_d-A_d", "spin": "spin_FDM_dens_sigma_d-sigma_d"}
    if not model.free:
        ops.update(Bd="spec_FDM_dens_B_d-A_d", BB="spec_FDM_dens_B_d-B_d")
    return ops


def _bins(path):
    if not path.stat().st_size or path.stat().st_size % 16:
        raise ValueError(f"{path}: incomplete native spectrum")
    x, w = np.fromfile(path, dtype=np.float64).reshape(-1, 2).T
    if not np.all(np.isfinite(x) & np.isfinite(w) & (x != 0)):
        raise ValueError(f"{path}: invalid native spectrum")
    result = np.zeros((2, len(ENERGY)))
    for row, sign in enumerate((1, -1)):
        mask = sign * x > 0
        energy = sign * x[mask]
        indices = np.rint(BINS * np.log10(energy)).astype(int) - LOG_MIN
        if (
            not len(indices)
            or np.any(np.diff(indices) <= 0)
            or indices[0] < 0
            or indices[-1] >= len(ENERGY)
        ):
            raise ValueError(f"{path}: invalid signed bin grid")
        max_error("relative bin energy", energy / ENERGY[indices], np.ones_like(energy), 1e-13)
        result[row, indices] = w[mask]
    return result


def _read(model, case, z, directory):
    param = parameters(model, case, z)
    info = json.loads((directory / "provenance.json").read_text())
    flow = json.loads((directory / "flow.json").read_text())
    nmax = case.nmax(model.band) if model.scattering else 18 * case.k
    channels = 2 if model.scattering else 1
    if (
        not (directory / "DONE").is_file()
        or (directory / "param").read_text() != param
        or info.pop("input_sha256") != {"param": sha256(param.encode()).hexdigest()}
        or flow["param_file"] != param
        or flow["Nmax"] != nmax
        or flow["channels"] != channels
        or flow["symtype"] != ("SP2KSU2" if model.scattering else "QS")
    ):
        raise ValueError(f"{directory}: wrong spectral inputs or incomplete run")
    for tool in (initializer(model)[0], "nrg"):
        if "WARNING:" in (directory / f"{tool}.log").read_text():
            raise ValueError(f"{directory}: check warnings in {tool}.log")
    chain = flow["chain"]
    max_error("onsite energies", chain["zeta"], np.zeros((channels, nmax + 1)), 0)
    max_error("equivalent channels", chain["xi"], [chain["xi"][0]] * channels, 0)
    evidence = {"xi": chain["xi"][0]}
    ops = _operators(model)
    for name, stem in ops.items():
        evidence[name] = _bins(directory / f"{stem}.bin")
    if model.scattering:
        continuum._check_kondo_flow(directory, model.band, case, "KONDO")
        for name, op in (("bath", "f0"), ("exchange", "T_imp")):
            path = directory / f"gt_GT_dens_{op}-{op}.dat"
            evidence[name] = np.loadtxt(path, ndmin=2)[::-1]
    else:
        with (directory / "td").open() as stream:
            seed = np.loadtxt(stream, max_rows=1, skiprows=1)
        expected = thermo.dimer(float(model.band.U), float(model.band.Gamma), seed[0])
        max_error("SIAM dimer", seed[[-1, 1]], expected, 1e-12)
        custom = directory / "customfdm"
        if custom.read_text().splitlines()[1].split() != ["#", "T", "q_d^2"]:
            raise ValueError(f"{directory}: wrong local operator")
        T, charge = np.loadtxt(custom)
        max_error("FDM temperature", T, float(model.T), 0)
        evidence["moment"] = (1 - charge) / 4
        for key in ("dd", "spin"):
            stem = ops[key].replace("_FDM_", "_FDMmats_")
            omega, re, im = np.loadtxt(directory / f"{stem}.dat", ndmin=2).T
            mesh = (2 * np.arange(2) + int(key == "dd")) * np.pi * T
            max_error("Matsubara grid", omega, mesh, 1e-20)
            max_error("particle-hole symmetry", re if key == "dd" else im, np.zeros(2), 1e-4)
            evidence[f"mats_{key}"] = im if key == "dd" else -re
    return evidence, info


def _inputs_digest(model, series):
    digest = sha256(" ".join(initializer(model)).encode())
    for case in series:
        for z in TWISTS:
            digest.update(parameters(model, case, z).encode())
    return digest.hexdigest()


def collect(problem, work, series=None):
    model = problem.model
    series = series or study(model)
    evidence, versions = {}, None
    for case in series:
        runs = []
        for z in TWISTS:
            directory = work / case.name / str(z)
            row, info = _read(model, case, z, directory)
            if versions is not None and info != versions:
                raise ValueError(f"{directory}: mixed solver versions or platforms")
            versions = info
            runs.append(row)
        for key in runs[0]:
            evidence[f"native/{case.name}/{key}"] = np.asarray([row[key] for row in runs], float)
    return evidence, {**versions, "inputs_sha256": _inputs_digest(model, series)}


def kondo_seed(J, T):
    """Thermally averaged electron and vertex spectra in the 32-state Fock basis."""
    # Site-zero annihilators in channel-major order, then a separate spin-1/2.
    c = np.zeros((4, 16, 16))
    for i, op in enumerate(c):
        bit = 1 << i
        for ket in range(16):
            if ket & bit:
                op[ket ^ bit, ket] = (-1) ** (ket & (bit - 1)).bit_count()
    sz = np.diag([0.5, -0.5])
    plus = np.array([[0, 1], [0, 0]])
    H = np.zeros((32, 32))
    for up, down in (c[:2], c[2:]):
        transverse = np.kron(plus, down.T @ up)
        H += J / 2 * (np.kron(sz, up.T @ up - down.T @ down) + transverse + transverse.T)
    energy, states = np.linalg.eigh(H)
    x = (energy - energy.min()) / T
    factor = 1 / (T * np.exp(-x).sum() * (np.exp(x[:, None]) + np.exp(x)))
    electron = np.kron(np.eye(2), c[0].T)
    vertex = H @ electron - electron @ H
    return np.array([np.sum(factor * (states.T @ op @ states) ** 2) for op in (electron, vertex)])


def _validate(model, case, rows):
    nmax = case.nmax(model.band) if model.scattering else 18 * case.k
    shapes = {op: (2, len(ENERGY)) for op in _operators(model)}
    shapes["xi"] = (nmax + 1,)
    if model.scattering:
        shapes.update(bath=(nmax + 1, 2), exchange=(nmax + 1, 2))
    else:
        shapes.update(moment=(), mats_dd=(2,), mats_spin=(2,))
    if rows.keys() != shapes.keys():
        raise ValueError(f"{case.name}: inconsistent native observables")
    for name, shape in shapes.items():
        if rows[name].shape != (len(TWISTS), *shape) or not np.isfinite(rows[name]).all():
            raise ValueError(f"{case.name}: incomplete or nonfinite {name}")
    expected = np.array([thermo.hoppings(case.Lambda, z, nmax) for z in TWISTS])
    checks = {
        "relative_xi": max_error("relative xi", rows["xi"] / expected, np.ones_like(expected), 1e-12)
    }
    if model.scattering:
        for key in ("electron", "vertex"):
            positive, negative = rows[key].transpose(1, 0, 2)
            max_error(f"{key} particle-hole symmetry", positive, negative, 1e-10)
            if np.any(rows[key] < 0) or not np.all(positive.sum(axis=1) > 0):
                raise ValueError(f"{case.name}: invalid patched spectrum")
        # Patching uses different shells for different frequencies. Retain the
        # electron sum-rule defect as a diagnostic; do not normalize it away.
        checks["electron_sum"] = max_error(
            "patched electron weight", rows["electron"].sum(axis=(1, 2)), np.ones(len(TWISTS))
        )
        seed, direct = [], []
        for i, z in enumerate(TWISTS):
            indices, _ = case.schedule(model.band, z)
            shift = indices[0] - case.k
            grid = 10.0 ** ((shift - np.arange(nmax + 1)) / (2 * case.k))
            for key in ("bath", "exchange"):
                continuum.check_temperatures(rows[key][i, :, 0], grid)
                if not np.all(rows[key][i, :, 1] > 0):
                    raise ValueError(f"Nonpositive transport weight: {key}")
            seed.append(kondo_seed(float(model.band.J), grid[0]))
            direct.append([rows[k][i, 0, 1] for k in ("bath", "exchange")])
        checks["seed_transport"] = max_error("Kondo seed transport", direct, seed, 1e-12)
    else:
        for key, total in (("dd", 1), ("spin", 0), ("BB", 0.25), ("Bd", 0)):
            if key in rows:
                checks[f"{key}_sum"] = max_error(
                    key, rows[key].sum(axis=(1, 2)), np.full(len(TWISTS), total), 1e-10
                )
        # Check signed commutator weights against a separate equal-time operator.
        # At this T the positive half omits a small thermal and elastic contribution.
        checks["spin_moment"] = max_error(
            "spin moment", rows["spin"][:, 0].sum(axis=1), rows["moment"], 1e-5
        )
        frequency = np.pi * float(model.T)
        x = ENERGY
        for key, shifts in (("dd", [1, 3]), ("spin", [2])):
            z = 1j * frequency * np.array(shifts)[:, None]
            value = rows[key][:, 0] @ (1 / (z - x)).T + rows[key][:, 1] @ (1 / (z + x)).T
            actual = value.imag if key == "dd" else -value.real
            target = rows[f"mats_{key}"][:, -len(shifts) :]
            checks[f"relative_mats_{key}"] = max_error(
                f"{key} binned/direct Matsubara", actual / target, np.ones_like(target), 1e-4
            )
    return checks


def _widths(model):
    return (0.30, 0.22, 0.40) if model.scattering else (0.20, 0.14, 0.28)


def kernel(omega, energy, alpha):
    """Area-preserving log-Gaussian on a single half-axis, well above T."""
    x = omega[:, None]
    return np.exp(-((np.log(x / energy) / alpha - alpha / 4) ** 2)) / (math.sqrt(math.pi) * alpha * x)


def _fold(rows, name):
    """Project onto the known particle-hole parity without discarding either branch."""
    positive, negative = rows[name].transpose(1, 0, 2)
    parity = -1 if name in ("spin", "Bd") else 1
    return (positive + parity * negative) / 2


@lru_cache(maxsize=3)
def _rim_kernel(grid, alpha):
    """Retarded Cauchy transform of the two log-Gaussian branches."""
    # x=e exp(alpha*t+alpha^2/4) makes K(x,e)dx a Gaussian. Deform the
    # contour below the positive-frequency pole, avoiding PV cancellation.
    t, weights = np.polynomial.hermite.hermgauss(96)
    shift = 1.5
    weights = weights * np.exp(2j * shift * t + shift**2) / np.sqrt(np.pi)
    x = ENERGY[:, None] * np.exp(alpha * (t - 1j * shift) + alpha**2 / 4)
    plus = np.array([(1 / (w - x)) @ weights for w in grid])
    minus = np.array([(1 / (w + x)) @ weights for w in grid])
    w = np.asarray(grid)
    max_error(
        "rim density", -w[:, None] * plus.imag / np.pi, w[:, None] * kernel(w, ENERGY, alpha), 1e-12
    )
    max_error("opposite branch", w[:, None] * minus.imag, np.zeros_like(minus.real), 1e-12)
    return plus + minus, plus - minus


def _rim(model, rows, omega, alpha):
    even, odd = _rim_kernel(tuple(omega), alpha)
    G = _fold(rows, "dd") @ even.T
    F = _fold(rows, "Bd") @ odd.T
    I = _fold(rows, "BB") @ even.T
    U, gamma = float(model.band.U), float(model.band.Gamma)
    sigma = U / 2 + U**2 * (I - F**2 / G)
    if np.any(sigma.imag > 0):
        raise ValueError("Noncausal real-axis self-energy")
    delta = gamma * (np.log((1 + omega) / (1 - omega)) / np.pi - 1j)
    g = 1 / (omega + U / 2 - delta - sigma)
    return {"spectral/A_dyson": -g.imag / np.pi, "spectral/Sigma": sigma}


def _spectral(model, rows, omega, alpha):
    matrix = kernel(omega, ENERGY, alpha)
    if model.scattering:
        # rho=1/2 per spin and channel. T_imp already includes the factor J/2.
        return {
            "spectral/X": 2 * (_fold(rows, "electron") @ matrix.T),
            "spectral/Y": (np.pi**2 / 2) * (_fold(rows, "vertex") @ matrix.T),
        }
    result = {
        "spectral/A": _fold(rows, "dd") @ matrix.T,
        "spin/B": _fold(rows, "spin") @ matrix.T,
    }
    if not model.free:
        result.update(_rim(model, rows, omega, alpha))
    return result


def _transport(model, case, rows):
    # One physical temperature per shell, with opposite parities for z and z+1/2.
    def selected(name):
        return np.array(
            [rows[name][i, case.schedule(model.band, z)[0], 1] for i, z in enumerate(TWISTS)]
        )

    return {"transport/X": 2 * selected("bath"), "transport/Y": np.pi**2 / 2 * selected("exchange")}


def _resolved(model, rows, omega):
    """Cauchy transforms at specified physical resolution; no log broadening."""
    z = omega * (1 + 1j * float(model.eta_over_omega))
    plus, minus = 1 / (z[:, None] - ENERGY), 1 / (z[:, None] + ENERGY)
    G = _fold(rows, "dd") @ (plus + minus).T
    curves = {"resolved/G": G}
    if not model.free:
        F = _fold(rows, "Bd") @ (plus - minus).T
        I = _fold(rows, "BB") @ (plus + minus).T
        U = float(model.band.U)
        # B = (n_other - 1/2) d. The irreducible correlator subtracts F^2/G,
        # not |F|^2/G. Restore the Hartree term in the unshifted convention.
        curves["resolved/Sigma"] = U / 2 + U**2 * (I - F**2 / G)
        curves["spin/chi_static"] = rows["mats_spin"][:, 0]
    return curves


def _free_chain(model, xi, omega, alpha):
    """Independent, untruncated Wilson-chain single-particle and spin spectra."""
    v = math.sqrt(2 * float(model.band.Gamma) / np.pi)
    upper = np.diag(np.r_[v, xi[:-1]], 1)
    e, modes = np.linalg.eigh(upper + upper.T)
    if len(e) % 2:
        e[len(e) // 2] = 0
    p = modes[0] ** 2
    f = np.exp(-np.logaddexp(0, e / float(model.T)))
    i, j = np.triu_indices(len(e), 1)
    weight = 0.5 * (f[i] - f[j]) * p[i] * p[j]
    z = omega * (1 + 1j * float(model.eta_over_omega))
    return {
        "spectral/A": kernel(omega, e[e > 0], alpha) @ p[e > 0],
        "spin/B": kernel(omega, e[j] - e[i], alpha) @ weight,
        "resolved/G": (1 / (z[:, None] - e)) @ p,
    }


def _reduce(model, evidence, case, omega):
    prefix = f"native/{case.name}/"
    rows = {k.removeprefix(prefix): v for k, v in evidence.items() if k.startswith(prefix)}
    checks = _validate(model, case, rows)
    alpha, narrow, wide = _widths(model)
    curves = _spectral(model, rows, omega, alpha)
    for key, curve in curves.items():
        if key != "spectral/Sigma" and np.any(curve.mean(axis=0) <= 0):
            raise ValueError(f"{case.name}: nonpositive {key} after twist averaging")
    if model.scattering:
        curves.update(_transport(model, case, rows))
    else:
        curves.update(_resolved(model, rows, omega))
        if np.any(curves["resolved/G"].mean(axis=0).imag >= 0):
            raise ValueError(f"{case.name}: noncausal Green function")
        if not model.free and np.any(curves["resolved/Sigma"].mean(axis=0).imag > 0):
            raise ValueError(f"{case.name}: noncausal self-energy")
    settings = {"Lambda": case.Lambda, "Nmax": rows["xi"].shape[1] - 1, "keep": case.keep}
    if model.scattering:
        settings.update(
            keepenergy=case.keepenergy, target_beta=case.target_beta, goodE=_patch_window(case)
        )
    variants = {}
    if case == study(model)[0]:
        variants = {
            "narrow": _spectral(model, rows, omega, narrow),
            "wide": _spectral(model, rows, omega, wide),
        }
    return curves, variants, {**settings, "max_error": checks}


def _sensitivity(curves, primary):
    """Combined empirical absolute shifts. Each comparison is made on the physical grid."""
    central = {key: values.mean(axis=0) for key, values in primary.items()}
    values = central.copy()
    errors = {}
    for key, result in central.items():
        shifts = {}
        for name, curve in curves.items():
            if key in curve:
                mean = curve[key].mean(axis=0)
                values[f"convergence/{name}/{key}"] = mean
                shifts[name] = np.abs(mean - result)
        odd, even = primary[key][::2].mean(axis=0), primary[key][1::2].mean(axis=0)
        twist = np.abs(odd - even) / 2
        if key.startswith(("transport/", "thermo/", "local/")):
            # A four-twist subgrid can hide large variations with the shell scale.
            pairs = (primary[key][:4] + primary[key][4:]) / 2
            twist = np.max(np.abs(pairs - result), axis=0)
        values[f"convergence/twist/{key}"] = twist
        width = np.maximum(shifts.pop("narrow", 0), shifts.pop("wide", 0))
        error = twist + width + sum(shifts.values())
        if key in ("spectral/A", "spin/B", "spectral/A_dyson", "spectral/Sigma"):
            # In the U=0 control the unscaled shifts miss the error near
            # the resonance by up to a factor 1.40. Keep the raw estimate too.
            values[f"convergence/sensitivity/{key}"] = error
            error = 2 * error
        values[f"uncertainty/{key}"] = error
        errors[key] = float(error.max())
    return values, errors


def evaluate(model, evidence):
    """Reconstruct primary data, individual convergence curves and uncertainties."""
    omega = np.asarray(model.spectral_grid, float)
    cases = study(model)
    primary, curves, checks = _reduce(model, evidence, cases[0], omega)
    details = {"primary": checks}
    for case in cases[1:]:
        curves[case.name], _, details[case.name] = _reduce(model, evidence, case, omega)
    values, errors = _sensitivity(curves, primary)
    values["spectral/omega"] = omega
    report = {
        "runs": len(cases) * len(TWISTS),
        "twists": TWISTS,
        "bins_per_decade": BINS,
        "alpha": dict(zip(("primary", "narrow", "wide"), _widths(model))),
        "series": details,
        "max_estimated_abs_error": errors,
    }
    if model.scattering:
        values["transport/T"] = 10.0 ** (-0.5 * np.asarray(model.band.temperature_indices))
        values["limits/S_one"] = np.float64(0)
        values["limits/Y"] = np.float64(0.5)
        report["boundary"] = _boundary(values, cases)
    else:
        values["resolved/eta"] = omega * float(model.eta_over_omega)
        if not model.free:
            # Averaging and Dyson inversion need not commute on a finite mesh.
            U, gamma = float(model.band.U), float(model.band.Gamma)
            delta_r = gamma * (np.log((1 + omega) / (1 - omega)) / np.pi - 1j)
            other = -np.imag(1 / (omega + U / 2 - delta_r - values["spectral/Sigma"])) / np.pi
            values["diagnostics/A_from_mean_Sigma"] = other
            shift = np.abs(other - values["spectral/A_dyson"])
            values["uncertainty/spectral/A_dyson"] += shift
            errors["spectral/A_dyson"] = float(values["uncertainty/spectral/A_dyson"].max())
            report["rim"] = {"hermite_nodes": 96, "contour_shift": 1.5, "max_order_shift": shift.max()}
            G, sigma = values["resolved/G"], values["resolved/Sigma"]
            z = omega + 1j * values["resolved/eta"]
            delta = float(model.band.Gamma) / np.pi * np.log((z + 1) / (z - 1))
            bare = z + float(model.band.U) / 2 - delta
            # Compare the separate twist averages with the continuum Dyson equation.
            # The discrepancy cannot be assigned uniquely to G or to Sigma.
            for name, result, other in (("G", G, 1 / (bare - sigma)), ("Sigma", sigma, bare - 1 / G)):
                key = f"resolved/{name}"
                values[f"diagnostics/{name}_dyson"] = other
                values[f"uncertainty/{key}"] += np.abs(result - other)
                errors[key] = float(values[f"uncertainty/{key}"].max())
            report["max_dyson_residual"] = max_error("G Dyson", G, values["diagnostics/G_dyson"], 2.5)
            report["max_sigma_residual"] = max_error(
                "Sigma Dyson", sigma, values["diagnostics/Sigma_dyson"]
            )
    return values, report


def _boundary(values, cases):
    """Only the double low-energy limit gives a single-particle S-matrix amplitude."""
    checks = {}
    for case in cases:
        root = "" if case == cases[0] else f"convergence/{case.name}/"
        X, Y = (values[f"{root}transport/{k}"] for k in ("X", "Y"))
        deviation = max_error("2CK half-unitary limit", Y[-1], 0.5, 0.01)
        residual = max_error("2CK electron + vertex", X[-1] + Y[-1], 1.0, 0.01)
        checks[case.name] = {
            "X": X[-1],
            "Y": Y[-1],
            "abs_Y_minus_half": deviation,
            "abs_X_plus_Y_minus_one": residual,
            "one_minus_2Y": 1 - 2 * Y[-1],
            "Y_drift": Y[-1] - Y[-3],
        }
    return {"T": values["transport/T"][-1], "S_one_exact": 0, "Y_exact": 0.5, "series": checks}


def calibrate(model, exact, evidence):
    """Assess NRG errors against the unbroadened continuum and matched free chains."""
    data, report = evaluate(model, evidence)
    omega = exact["spectral/omega"]
    report["omega"] = omega.tolist()
    report["calibration"] = {}
    chains = [_free_chain(model, xi, omega, _widths(model)[0]) for xi in evidence["native/primary/xi"]]
    for key, atol in (("spectral/A", 2.0), ("spin/B", 0.1), ("resolved/G", 4.0)):
        target = exact[key]
        native = data[key]
        chain = np.mean([row[key] for row in chains], axis=0)
        uncertainty = data[f"uncertainty/{key}"]
        shifts = data.get(f"convergence/sensitivity/{key}", uncertainty)
        error = np.abs(native - target)
        report["calibration"][key] = {
            "max_abs_error": max_error(key, native, target, atol),
            "atol": atol,
            "abs_error": error.tolist(),
            "estimated_abs_error": uncertainty.tolist(),
            "outside_unscaled_estimate": omega[error > shifts].tolist(),
            "max_error_over_unscaled_estimate": float(np.max(error / shifts)),
            "outside_estimate": omega[error > uncertainty].tolist(),
            "relative_error": (error / np.abs(target)).tolist(),
            "abs_native_minus_chain": np.abs(native - chain).tolist(),
            "abs_chain_minus_continuum": np.abs(chain - target).tolist(),
            "max_abs_shift": {
                name: max_error(key, data[f"convergence/{name}/{key}"], native)
                for name in ("coarser", "fewer", "narrow", "wide")
                if f"convergence/{name}/{key}" in data
            },
        }
    return report


def _identity(problem):
    model = problem.model
    method = "SP2KSU2, patched FT and shell transport" if model.scattering else "QS, FDM"
    return {
        "format": FORMAT,
        "id": problem.id,
        "revision": problem.revision,
        "problem_yaml": problem.specification,
        "problem_sha256": problem.digest,
        "method": f"NRG Ljubljana (Z, {method})",
        "twists": TWISTS,
        "bins_per_decade": BINS,
        "bin_axes": "twist, sign (+ then -), energy magnitude",
        "alpha_primary_narrow_wide": _widths(model),
        "initializer": " ".join(initializer(model)),
    }


def _unit(key):
    name = key.split("/")[-1]
    if name in ("T", "omega", "energy", "xi", "eta", "Sigma", "Sigma_dyson"):
        return "D"
    if name in ("G", "G_dyson", "A", "B", "mats_dd", "mats_spin", "chi_static"):
        return "1/D"
    if name in ("A_dyson", "A_from_mean_Sigma"):
        return "1/D"
    if name == "vertex":
        return "D^2"
    if name == "exchange":
        return "D D"
    if name == "bath":
        return "D 1/D"
    return "1"


def _metadata(key, values):
    attrs = {"unit": _unit(key)}
    error = f"uncertainty/{key}"
    if error in values:
        attrs.update(uncertainty_path=f"/{error}", estimated_abs_error=values[error].max())
    if key.startswith("limits/"):
        attrs["estimated_abs_error"] = 0.0
    return attrs


def generate(problem, destination, work):
    evidence, info = collect(problem, work)
    values, _ = evaluate(problem.model, evidence)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(destination, "x") as archive:
        archive.attrs.update(_identity(problem))
        archive.attrs["nrg_provenance"] = json.dumps(info, sort_keys=True)
        archive.attrs["native_sha256"] = continuum._digest(evidence)
        archive.attrs["python"] = platform.python_version()
        archive.attrs["numpy"] = np.__version__
        archive.attrs["h5py"] = h5py.__version__
        for key, value in (evidence | values | {"native/energy": ENERGY}).items():
            opts = {"compression": "gzip", "shuffle": True} if value.ndim == 3 else {}
            ds = archive.create_dataset(key, data=value, track_times=False, **opts)
            ds.attrs.update(_metadata(key, values))


def verify(problem, path):
    """Validate the native evidence, then repeat the reduction without running NRG."""
    model = problem.model
    with h5py.File(path) as archive:
        for key, expected in _identity(problem).items():
            if not np.array_equal(archive.attrs[key], expected):
                raise ValueError(f"{path}: inconsistent {key}")
        info = json.loads(archive.attrs["nrg_provenance"])
        if (
            not info["platform"]
            or not all(info["versions"][tool] for tool in (initializer(model)[0], "nrg"))
            or info["inputs_sha256"] != _inputs_digest(model, study(model))
            or not all(archive.attrs[k] for k in ("python", "numpy", "h5py"))
        ):
            raise ValueError(f"{path}: inconsistent NRG provenance")
        keys = set()
        archive.visititems(lambda k, obj: keys.add(k) if isinstance(obj, h5py.Dataset) else None)
        evidence = {k: archive[k][()] for k in keys if k.startswith("native/") and k != "native/energy"}
        if continuum._digest(evidence) != archive.attrs["native_sha256"]:
            raise ValueError(f"{path}: native data digest mismatch")
        values, report = evaluate(model, evidence)
        if keys != set(evidence) | set(values) | {"native/energy"}:
            raise ValueError(f"{path}: missing or extra datasets")
        bin_energy = archive["native/energy"][()]
        if bin_energy.shape != ENERGY.shape:
            raise ValueError(f"{path}: incomplete bin grid")
        max_error("relative bin energies", bin_energy / ENERGY, np.ones_like(ENERGY), 1e-14)
        for key in keys:
            ds = archive[key]
            expected = np.complex128 if key in values and np.iscomplexobj(values[key]) else np.float64
            if ds.dtype != expected:
                raise ValueError(f"{key}: inconsistent type")
            for name, value in _metadata(key, values).items():
                if name == "estimated_abs_error":
                    max_error(key, ds.attrs[name], value, 1e-12)
                elif ds.attrs[name] != value:
                    raise ValueError(f"{key}: inconsistent {name}")
            if key in values:
                if key in ("spectral/omega", "resolved/eta", "transport/T"):
                    continuum.check_temperatures(ds[()], values[key], label=key)
                else:
                    max_error(key, ds[()], values[key], 0 if key.startswith("limits/") else 1e-12)
    return values, report, info


def reproduce(problem, path, jobs, work=None):
    """Repeat the primary run at each twist, comparing before averaging."""
    primary = study(problem.model)[:1]
    work = work or sweep(problem, jobs, primary)
    evidence, info = collect(problem, work, primary)
    case = primary[0]
    grid = np.asarray(problem.model.spectral_grid, float)
    actual, _, _ = _reduce(problem.model, evidence, case, grid)
    with h5py.File(path) as archive:
        saved = {k: archive[k][()] for k in evidence}
    expected, _, _ = _reduce(problem.model, saved, case, grid)
    errors = {k: max_error(k, v, expected[k], continuum.REPLAY_ATOL) for k, v in actual.items()}
    return {**info, "max_abs_error": errors, "atol": continuum.REPLAY_ATOL}
