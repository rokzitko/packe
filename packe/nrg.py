"""Run native NRG Ljubljana and check the untruncated two-site bath."""

import math
import os
import platform
import re
import subprocess
from collections import Counter, defaultdict
from hashlib import sha256

import numpy as np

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


def _inputs(model):
    theta, onsite, hopping = chain(model)
    # MAGFIELDEPS uses +B S_z. Gamma=-1 selects sqrt(theta/pi) directly.
    param = f"""[extra]
eps={model.epsilon_d}
U={model.U}
B={-2 * float(model.h):.17g}
Gamma=-1

[param]
model=SIAM
variant=MAGFIELDEPS
symtype=QSZ
band=manual
tri=manual
bandrescale=1
Lambda=2
Ninit=0
Nmax=1
data_has_rescaled_energies=false
absolute=true
ops=I A_d n_d n_d_up n_d_down n_d_ud
specd=A_d-A_d-u A_d-A_d-d
keep=64
keepenergy=-1
keepmin=0
safeguard=0
fixeps=0
diag=dsyevd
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
reportdiagonal=64
reportdiagonallast=true
dumpscaled=false
dumpabs=true
prec_xy=17
prec_custom=17
prec_td=17
width_custom=25
width_td=25
"""
    return {
        "param": param,
        "theta.dat": f"{theta:.17g}\n",
        "xi.dat": f"{hopping:.17g}\n0\n",
        "zeta.dat": "".join(f"{e:.17g}\n" for e in onsite),
    }


def _levels(directory, reference):
    # Q = N - 3 and SSZ = 2 S_z + 1 in QSZ. Check retention in every sector.
    sectors = [
        (int(u + d - 3), int(u - d + 1))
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
    local = _row(directory / "customfdm", ["T", "I", "n_d", "n_d_up", "n_d_down", "n_d_ud"])
    for row in (thermo, local):
        max_error("T", row["T"], 1 / float(model.beta), GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    for name in ("E", "F", "S", "C"):
        values[f"thermo/{name}"] = thermo[f"{name}_fdm"] + (shift if name in ("E", "F") else 0)
    values["local/n_up"] = local["n_d_up"]
    values["local/n_down"] = local["n_d_down"]
    values["local/n_d"] = local["n_d"]
    values["local/double"] = local["n_d_ud"]
    errors = {k: max_error(k, v, reference[k], SOLVER_ATOL) for k, v in values.items()}
    for spin, suffix in (("up", "u"), ("down", "d")):
        path = directory / f"spec_FDMmats_dens_A_d-A_d-{suffix}.dat"
        omega, real, imag = np.loadtxt(path, ndmin=2).T
        max_error(f"omega/{spin}", omega, reference["green/omega"][model.n_iw :], GRID_ATOL)
        key = f"green/{spin}"
        errors[key] = max_error(key, real + 1j * imag, reference[key][model.n_iw :], SOLVER_ATOL)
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
    return {**provenance, **compare(model, reference, directory)}
