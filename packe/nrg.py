"""Run native NRG Ljubljana and check untruncated finite systems."""

import math
import os
import platform
import re
import subprocess
from collections import Counter, defaultdict
from hashlib import sha256

import numpy as np

from .hund import Dimer
from .reference import GRID_ATOL, SOLVER_ATOL, max_error


def chain(model):
    """Choose f0 parallel to V; the sign of f1 makes the chain hopping nonnegative."""
    e0, e1 = map(float, model.E)
    v0, v1 = map(float, model.V)
    norm2 = v0**2 + v1**2
    if not norm2:
        raise ValueError("The coupled chain orbital is undefined for V=0")
    onsite = [(e0 * v0**2 + e1 * v1**2) / norm2, (e0 * v1**2 + e1 * v0**2) / norm2]
    hopping = abs((e1 - e0) * v0 * v1) / norm2
    return math.pi * norm2, onsite, hopping


def _star_observables(model):
    if isinstance(model, Dimer):
        return ("A_d", "A_a"), {
            "n_0": "n_d",
            "n_1": "n_a",
            "double_0": "n_d_ud",
            "double_1": "d_a",
            "density": "n_an_d",
            "spin_dot": "SaSd",
            "pair_hop": "pairhop",
            "hop": "inter",
            "spin2": "s^2",
        }
    return ("A_d",), {"n_d": "n_d", "n_up": "n_d_up", "n_down": "n_d_down", "double": "n_d_ud"}


def _inputs(model):
    theta, onsite, hopping = chain(model)
    operators, local = _star_observables(model)
    files = {}
    if isinstance(model, Dimer):
        extra = f"""eps0={model.epsilon[0]}
eps1={model.epsilon[1]}
t={model.t}
J={model.J}
U={model.U}"""
        definition = "model=hund.m"
        # Both rows of the hybridization matrix couple to the same f0.
        files["hund.m"] = """def1ch[2];
hpair = nc[isospinplus[d[]], isospinminus[a[]]];
Hloc = eps0 number[d[]] + eps1 number[a[]] - t hop[d[], a[]]
   + U (hubbard[d[]] + hubbard[a[]]) + (U - 5 J/2) chargecharge[d[], a[]]
   - 2 J spinspin[d[], a[]] + J (hpair + conj[hpair]);
H = H0 + Hloc + Sqrt[thetaCh[1]/Pi] (hop[f[0], d[]] + hop[f[0], a[]]);
"""
        files["modeloperators.m"] = """mtSingletOp["d_a", hubbard[a[]]];
mtSingletOp["inter", hop[d[], a[]]];
pair = nc[isospinplus[d[]], isospinminus[a[]]];
mtSingletOp["pairhop", pair + conj[pair]];
"""
    else:
        # MAGFIELDEPS uses +B S_z. Gamma=-1 selects sqrt(theta/pi) directly.
        extra = f"eps={model.epsilon_d}\nU={model.U}\nB={-2 * float(model.h):.17g}\nGamma=-1"
        definition = "model=SIAM\nvariant=MAGFIELDEPS"
    spectra = [f"{a}-{b}-{s}" for s in ("u", "d") for a in operators for b in operators]
    param = f"""[extra]
{extra}

[param]
{definition}
symtype=QSZ
band=manual
tri=manual
bandrescale=1
Lambda=2
Ninit=0
Nmax=1
data_has_rescaled_energies=false
absolute=true
ops=I {" ".join(operators)} {" ".join(local.values())}
specd={" ".join(spectra)}
"""
    states = 4 ** (len(operators) + 2)
    return {
        "param": param + _fdm_parameters(model, "dsyevd", states),
        **files,
        "theta.dat": f"{theta:.17g}\n",
        "xi.dat": f"{hopping:.17g}\n0\n",
        "zeta.dat": "".join(f"{e:.17g}\n" for e in onsite),
    }


def _fdm_parameters(model, diag, states=64):
    return f"""keep={states}
keepenergy=-1
keepmin=0
safeguard=0
fixeps=0
diag={diag}
diagratio=1
diag_mode=serial
strategy=all
lastall=true
calc0=false
T={1 / float(model.beta):.17g}
fdmmats=true
fdmexpv=true
fdmexpvn=0
fdm_cutoff=0
checkrho=true
mats={model.n_iw}
broaden=false
savebins=false
done=true
dumpsubspaces=true
reportdiagonal={states}
reportdiagonallast=true
dumpscaled=false
dumpabs=true
prec_xy=17
prec_custom=17
prec_td=17
width_custom=25
width_td=25
"""


def _levels(directory, reference):
    # Q is measured from half filling and SSZ = 2 S_z + 1 in QSZ.
    orbitals = max(reference["levels/N_up"])
    sectors = [
        (int(u + d - orbitals), int(u - d + 1))
        for u, d in zip(reference["levels/N_up"], reference["levels/N_down"])
    ]
    lines = (directory / "subspaces.dat").read_text().strip().splitlines()
    counts = Counter(sectors)
    if lines[:2] != ["Iteration 0", f"len_dm={len(counts)}"]:
        raise ValueError("Expected one NRG iteration with all QSZ sectors")
    retained = {}
    for line in lines[2:]:
        match = re.fullmatch(r"I=(-?\d+)\s+(-?\d+)\s+kept=(\d+)\s+total=(\d+)", line.strip())
        if not match:
            raise ValueError(f"Bad subspace record: {line}")
        q, s, kept, total = map(int, match.groups())
        if kept != total or (q, s) in retained:
            raise ValueError(f"Truncated or duplicate QSZ sector: {line}")
        retained[q, s] = kept
    if retained != counts:
        raise ValueError("Incorrect QSZ sector dimensions")

    levels = defaultdict(list)
    for line in (directory / "report.nrg").read_text().splitlines():
        if line.startswith("I="):
            match = re.match(r"I=(-?\d+)\s+(-?\d+)\s+n=(\d+)\s+E=(\S+)", line)
            if not match:
                raise ValueError(f"Bad energy record: {line}")
            q, s, i = map(int, match.groups()[:3])
            if i != len(levels[q, s]):
                raise ValueError(f"Missing or duplicate QSZ level: {line}")
            levels[q, s].append(float(match[4]))
    if {k: len(v) for k, v in levels.items()} != counts:
        raise ValueError("Incomplete QSZ spectrum")
    return np.array([e for sector in counts for e in levels[sector]])


def _row(path, fields):
    lines = path.read_text().strip().splitlines()
    if len(lines) < 2:
        raise ValueError(f"{path}: missing header or data")
    names = lines[-2].removeprefix("#").split()
    if not all(line.startswith("#") for line in lines[:-1]) or sorted(names) != sorted(fields):
        raise ValueError(f"{path}: unexpected table layout")
    return dict(zip(names, map(float, lines[-1].split()), strict=True))


def compare(model, reference, directory):
    if not (directory / "DONE").is_file():
        raise ValueError("NRG did not finish")
    # Both bath onsite terms in NRG are zeta_j (n_j - 1). The star uses E_j n_j.
    shift = sum(map(float, model.E))
    values = {"levels/energy": _levels(directory, reference) + shift}
    thermo = _row(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"])
    operators, fields = _star_observables(model)
    local = _row(directory / "customfdm", ["T", "I", *fields.values()])
    for row in (thermo, local):
        max_error("T", row["T"], 1 / float(model.beta), GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    for name in ("E", "F", "S", "C"):
        values[f"thermo/{name}"] = thermo[f"{name}_fdm"] + (shift if name in ("E", "F") else 0)
    for key, name in fields.items():
        values[f"local/{key}"] = local[name]
    errors = {k: max_error(k, v, reference[k], SOLVER_ATOL) for k, v in values.items()}
    for spin, suffix in (("up", "u"), ("down", "d")):
        green = np.empty((model.n_iw, len(operators), len(operators)), complex)
        for i, a in enumerate(operators):
            for j, b in enumerate(operators):
                path = directory / f"spec_FDMmats_dens_{a}-{b}-{suffix}.dat"
                omega, real, imag = np.loadtxt(path, ndmin=2).T
                max_error(f"omega/{spin}", omega, reference["green/omega"][model.n_iw :], GRID_ATOL)
                green[:, i, j] = real + 1j * imag
        key = f"green/{spin}"
        actual = green[:, 0, 0] if len(operators) == 1 else green
        errors[key] = max_error(key, actual, reference[key][model.n_iw :], SOLVER_ATOL)
    return {
        "states": len(values["levels/energy"]),
        "energy_offset_added": shift,
        "frequencies_per_spin": model.n_iw,
        "max_abs_error": errors,
    }


def execute(inputs, directory, initializer=("nrginit++",), *, timeout=600):
    """Run in a new directory; preserve the generated inputs, raw output and logs."""
    if any(directory.iterdir()):
        raise ValueError("NRG Ljubljana requires an empty run directory")
    for name, text in inputs.items():
        (directory / name).write_text(text)
    env = dict(
        os.environ,
        LC_ALL="C",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    versions = {}
    for command in (initializer, ["nrg", "-w", "."]):
        tool = command[0]
        versions[tool] = subprocess.check_output(
            [tool, "--version"], text=True, cwd=directory, env=env, timeout=30
        ).strip()
        with (directory / f"{tool}.log").open("w") as log:
            subprocess.run(
                command,
                cwd=directory,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
                timeout=timeout,
            )
    if not (directory / "DONE").is_file():
        raise ValueError(f"{directory}: NRG did not finish")
    return {
        "versions": versions,
        "platform": f"{platform.system()} {platform.machine()}",
        "input_sha256": {name: sha256(text.encode()).hexdigest() for name, text in inputs.items()},
    }


def run(model, reference, directory):
    provenance = execute(_inputs(model), directory)
    for tool in provenance["versions"]:
        if "WARNING:" in (directory / f"{tool}.log").read_text():
            raise ValueError(f"{directory}: check warnings in {tool}.log")
    return {**provenance, **compare(model, reference, directory)}


def _junction_inputs(model, j):
    # The solver needs one iteration. Both auxiliary orbitals have H=0 and
    # are decoupled from the dot; their partition function is exactly 16.
    param = f"""[extra]
eps={model.epsilon_d}
U={model.U}
left={model.Gamma_L}
right={model.Gamma_R}
phi=!{j}*Pi/{model.phase_steps}

[param]
model=atom.m
symtype=SPSU2
band=manual
tri=manual_nambu_new
bandrescale=1
Lambda=2
Ninit=0
Nmax=1
data_has_rescaled_energies=false
absolute=true
options=COMPLEX
ops=I A_d Ac_d n_d n_d_ud Ix_d Iy_d
specd=A_d-A_d A_d-Ac_d Ac_d-A_d Ac_d-Ac_d
reim=true
"""
    return {
        "param": param + _fdm_parameters(model, "zheev"),
        "atom.m": """def1ch[1];
hpair = (left + right Exp[I phi]) isospinplus[d[]];
H = eps number[d[]] + U hubbard[d[]] - hpair - conj[hpair];
""",
        "theta.dat": "0\n",
        "xi.dat": "0\n0\n",
        "zeta.dat": "0\n0\n",
        "scdelta.dat": "0\n0\n",
        "sckappa.dat": "0\n0\n",
    }


def _junction_levels(directory, energies):
    # The two spectator sites carry 5 singlets, 4 doublets and 1 triplet.
    # Coupling them to the dot doublet gives multiplicities 4, 6, 4, 1.
    lower, odd, _, upper = energies
    sectors = {}
    for spin, (ns, nd) in enumerate(((5, 4), (4, 6), (1, 4), (0, 1)), 1):
        levels = sorted([lower, upper] * ns + [odd] * nd)
        sectors[spin] = levels
    expected = ["Iteration 0", "len_dm=4"]
    expected.extend(f"I={s} kept={len(v)} total={len(v)}" for s, v in sectors.items())
    if (directory / "subspaces.dat").read_text().strip().splitlines() != expected:
        raise ValueError(f"{directory}: incomplete or truncated SPSU2 sectors")
    levels = {}
    for line in (directory / "report.nrg").read_text().splitlines():
        if line.startswith("I="):
            match = re.match(r"I=(\d+)\s+n=(\d+)\s+E=(\S+)", line)
            if not match or (int(match[1]), int(match[2])) in levels:
                raise ValueError(f"Bad or duplicate SPSU2 energy record: {line}")
            levels[int(match[1]), int(match[2])] = float(match[3])
    target = {(s, i): e for s, values in sectors.items() for i, e in enumerate(values)}
    if levels.keys() != target.keys():
        raise ValueError(f"{directory}: incomplete SPSU2 spectrum")
    return max_error("levels/energy", [levels[k] for k in target], list(target.values()), SOLVER_ATOL)


def _junction_values(model, j, directory, omega):
    thermo = _row(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"])
    local = _row(directory / "customfdm", ["T", "I", "n_d", "n_d_ud", "Ix_d", "Iy_d"])
    T = 1 / float(model.beta)
    for row in (thermo, local):
        max_error("T", row["T"], T, GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    pair = local["Ix_d"] - 1j * local["Iy_d"]
    right = float(model.Gamma_R) * np.exp(1j * np.pi * j / model.phase_steps)
    values = {
        "thermo/E": thermo["E_fdm"],
        "thermo/F": thermo["F_fdm"] + T * math.log(16),
        "thermo/S": thermo["S_fdm"] - math.log(16),
        "thermo/C": thermo["C_fdm"],
        "local/n_d": local["n_d"],
        "local/double": local["n_d_ud"],
        "local/pair": pair,
        "local/current": 4 * (right * pair.conjugate()).imag,
    }
    # Ac_d is -d_down in the spin-up creation branch. The first operator
    # is conjugated, so A_d-Ac_d is -G_12, not -G_21.
    ops = ("A_d", "Ac_d")
    green = np.empty((len(omega), 2, 2), complex)
    for a, first in enumerate(ops):
        for b, second in enumerate(ops):
            path = directory / f"spec_FDMmats_dens_{first}-{second}.dat"
            w, real, imag = np.loadtxt(path, ndmin=2).T
            max_error("omega", w, omega, GRID_ATOL)
            green[:, a, b] = (1 if a == b else -1) * (real + 1j * imag)
    values["green/nambu"] = green
    return values


def run_junction(model, reference, directory):
    """Compare every phase, including the zero-energy transition, without binning."""
    errors = defaultdict(float)
    hashes = {}
    for j in range(model.phase_steps + 1):
        work = directory / str(j)
        work.mkdir()
        info = execute(_junction_inputs(model, j), work)
        for tool in info["versions"]:
            if "WARNING:" in (work / f"{tool}.log").read_text():
                raise ValueError(f"{work}: check warnings in {tool}.log")
        inputs = info.pop("input_sha256")
        hashes[f"{j}/param"] = inputs.pop("param")
        if j == 0:
            provenance = info
            common = inputs
        elif info != provenance or inputs != common:
            raise ValueError(f"{work}: inconsistent solver or shared inputs")
        error = _junction_levels(work, reference["levels/energy"][j])
        errors["levels/energy"] = max(errors["levels/energy"], error)
        values = _junction_values(model, j, work, reference["green/omega"][model.n_iw :])
        for key, actual in values.items():
            target = reference[key][j]
            if key == "green/nambu":
                target = target[model.n_iw :]
            error = max_error(f"phase {j}: {key}", actual, target, SOLVER_ATOL)
            errors[key] = max(errors[key], error)
    return {
        **provenance,
        "input_sha256": {**common, **hashes},
        "runs": model.phase_steps + 1,
        "states_per_run": 64,
        "spectator_degeneracy": 16,
        "frequencies_per_phase": model.n_iw,
        "max_abs_error": dict(errors),
    }
