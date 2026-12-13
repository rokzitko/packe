"""Run native NRG Ljubljana and check untruncated finite systems."""

import json
import math
import os
import platform
import re
import subprocess
from collections import Counter, defaultdict
from hashlib import sha256

import numpy as np

from . import atom, holstein, quench, soc, ssh, thermo, wilson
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


def _inputs(model, *, gate=None):
    if isinstance(model, soc.SpinOrbit):
        return _soc_inputs(model)
    if isinstance(model, atom.Hubbard):
        theta, onsite, hopping = 0, (0, 0), 0
    elif isinstance(model, wilson.Wilson):
        # First Lanczos norm of the positive and negative midpoint representatives.
        q = 1 / float(model.Lambda)
        x = q ** np.arange(128)
        moment = (1 - q) * np.dot(x, ((1 + q) * x / 2) ** 2)
        hopping = math.sqrt(moment / -math.expm1(3 * len(x) * math.log(q)))
        theta, onsite = 2 * float(model.Gamma), (0, 0)
    else:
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
        eps = model.epsilon_d if gate is None else model.epsilon_d[gate]
        extra = f"eps={eps}\nU={model.U}\nB={-2 * float(model.h):.17g}\nGamma=-1"
        definition = "model=SIAM\nvariant=MAGFIELDEPS"
    ops = (*operators, *local.values()) if gate is None else local.values()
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
ops=I {" ".join(ops)}
"""
    if gate is None:
        spectra = [f"{a}-{b}-{s}" for s in ("u", "d") for a in operators for b in operators]
        param += f"specd={' '.join(spectra)}\n"
    states = 4 ** (len(operators) + 2)
    return {
        "param": param + _fdm_parameters(model, "dsyevd", states),
        **files,
        "theta.dat": f"{theta:.17g}\n",
        "xi.dat": f"{hopping:.17g}\n0\n",
        "zeta.dat": "".join(f"{e:.17g}\n" for e in onsite),
    }


def _fdm_parameters(model, diag, states=64):
    mats = not isinstance(model, quench.Gate)
    mesh = f"mats={model.n_iw}\n" if mats else ""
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
fdmmats={"true" if mats else "false"}
fdmexpv=true
fdmexpvn=0
fdm_cutoff=0
checkrho=true
{mesh}broaden=false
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
    counts = Counter(sectors)
    levels = _sector_levels(directory, counts)
    return np.array([e for sector in counts for e in levels[sector]])


def _sector_levels(directory, counts):
    """Verify charge sectors, optionally resolved by 2 Sz + 1 (QSZ) or 2 S + 1 (QS)."""
    lines = (directory / "subspaces.dat").read_text().strip().splitlines()
    if lines[:2] != ["Iteration 0", f"len_dm={len(counts)}"]:
        raise ValueError("Expected one NRG iteration with all sectors")
    retained = {}
    for line in lines[2:]:
        match = re.fullmatch(r"I=(-?\d+(?:\s+-?\d+)?)\s+kept=(\d+)\s+total=(\d+)", line.strip())
        if not match:
            raise ValueError(f"Bad subspace record: {line}")
        sector = tuple(map(int, match[1].split()))
        kept, total = int(match[2]), int(match[3])
        if kept != total or sector in retained:
            raise ValueError(f"Truncated or duplicate sector: {line}")
        retained[sector] = kept
    if retained != counts:
        raise ValueError("Incorrect sector dimensions")

    levels = defaultdict(list)
    for line in (directory / "report.nrg").read_text().splitlines():
        if line.startswith("I="):
            match = re.match(r"I=(-?\d+(?:\s+-?\d+)?)\s+n=(\d+)\s+E=(\S+)", line)
            if not match:
                raise ValueError(f"Bad energy record: {line}")
            sector = tuple(map(int, match[1].split()))
            if int(match[2]) != len(levels[sector]):
                raise ValueError(f"Missing or duplicate level: {line}")
            levels[sector].append(float(match[3]))
    if {k: len(v) for k, v in levels.items()} != counts:
        raise ValueError("Incomplete sector spectrum")
    return levels


def _row(path, fields):
    lines = path.read_text().strip().splitlines()
    if len(lines) < 2:
        raise ValueError(f"{path}: missing header or data")
    names = lines[-2].removeprefix("#").split()
    if not all(line.startswith("#") for line in lines[:-1]) or sorted(names) != sorted(fields):
        raise ValueError(f"{path}: unexpected table layout")
    return dict(zip(names, map(float, lines[-1].split()), strict=True))


def _matsubara(path, frequencies):
    omega, real, imag = np.loadtxt(path, ndmin=2).T
    max_error(f"{path.name}: frequency", omega, frequencies, GRID_ATOL)
    return real + 1j * imag


def _star_equilibrium(model, reference, directory):
    if not (directory / "DONE").is_file():
        raise ValueError("NRG did not finish")
    # Both bath onsite terms in NRG are zeta_j (n_j - 1). The star uses E_j n_j.
    atomic = isinstance(model, atom.Hubbard)
    shift = sum(map(float, getattr(model, "E", ())))
    if atomic:
        # Two inert auxiliary orbitals, including every spin and charge sector.
        expected = defaultdict(list)
        for state in range(64):
            u, d = (state & 21).bit_count(), (state & 42).bit_count()
            expected[u + d - 3, u - d + 1].append((reference["levels/energy"][state & 3], state & 3))
        levels = _sector_levels(directory, {k: len(v) for k, v in expected.items()})
        energies = np.empty(4)
        for k, states in expected.items():
            for actual, (energy, i) in zip(levels[k], sorted(states), strict=True):
                max_error(f"atom sector {k}", actual, energy, SOLVER_ATOL)
                energies[i] = actual
        values = {"levels/energy": energies}
    else:
        values = {"levels/energy": _levels(directory, reference) + shift}
    thermo = _row(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"])
    _, fields = _star_observables(model)
    local = _row(directory / "customfdm", ["T", "I", *fields.values()])
    for row in (thermo, local):
        max_error("T", row["T"], 1 / float(model.beta), GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    for name in ("E", "F", "S", "C"):
        values[f"thermo/{name}"] = thermo[f"{name}_fdm"] + (shift if name in ("E", "F") else 0)
    if atomic:
        values["thermo/F"] += math.log(16) / float(model.beta)
        values["thermo/S"] -= math.log(16)
    for key, name in fields.items():
        values[f"local/{key}"] = local[name]
    return values


def compare(model, reference, directory):
    if isinstance(model, soc.SpinOrbit):
        return _soc_compare(model, reference, directory)
    values = _star_equilibrium(model, reference, directory)
    errors = {k: max_error(k, v, reference[k], SOLVER_ATOL) for k, v in values.items()}
    operators, _ = _star_observables(model)
    for spin, suffix in (("up", "u"), ("down", "d")):
        green = np.empty((model.n_iw, len(operators), len(operators)), complex)
        for i, a in enumerate(operators):
            for j, b in enumerate(operators):
                path = directory / f"spec_FDMmats_dens_{a}-{b}-{suffix}.dat"
                green[:, i, j] = _matsubara(path, reference["green/omega"][model.n_iw :])
        key = f"green/{spin}"
        actual = green[:, 0, 0] if len(operators) == 1 else green
        errors[key] = max_error(key, actual, reference[key][model.n_iw :], SOLVER_ATOL)
    return {
        "states": len(values["levels/energy"]),
        **(
            {"spectator_degeneracy": 16}
            if isinstance(model, atom.Hubbard)
            else {"energy_offset_added": sum(map(float, getattr(model, "E", ())))}
        ),
        "frequencies_per_spin": model.n_iw,
        "max_abs_error": errors,
    }


def execute(inputs, directory, initializer=("nrginit++",), *, timeout=600, checkpoint=False):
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
    solver = ["nrg", "--checkpoint-dir", "ckpt"] if checkpoint else ["nrg", "-w", "."]
    for command in (initializer, solver):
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


def _soc_density_ops():
    # customfdm prints real expectation values. Measure both Hermitian parts
    # of d_j^dagger d_i separately, without assuming spin-interchange symmetry.
    ops = {}
    for i in range(4):
        for j in range(i, 4):
            a = f"nc[creators[[{j + 1}]],conj[creators[[{i + 1}]]]]"
            ops[f"R{i}{j}"] = a if i == j else f"({a} + conj[{a}])/2"
            if i != j:
                ops[f"I{i}{j}"] = f"-I ({a} - conj[{a}])/2"
    return ops


def _soc_inputs(model):
    # Choose the last Wilson orbital to be b1. Its only link is to
    # f0 = (V d1 - t_bath b0)/xi; the orthogonal combination is a[].
    xi = math.hypot(float(model.V), float(model.t_bath))
    if not xi:
        raise ValueError("The spin-orbit dimer requires a coupled final site")
    density = _soc_density_ops()
    spectra = [f"{op}{i}-D{j}" for op in ("D", "Q") for i in range(4) for j in range(4)]
    param = f"""[extra]
eps0={model.epsilon[0]}
eps1={model.epsilon[1]}
mu={model.mu}
t={model.t}
alpha={model.alpha}
eb={model.E[0]}
tb={model.t_bath}
V={model.V}
U={model.U}
Up={model.U_parallel}

[param]
model=soc.m
symtype=U1
options=COMPLEX
tri=none
chain_file=chain.dat
bandrescale=1
Lambda=2
z=1
Ninit=0
Nmax=1
data_has_rescaled_energies=false
absolute=true
ops=I {" ".join(density)} n_d n1 n_d_ud double1 SXd sx1 interaction J01 D0 D1 D2 D3 Q0 Q1 Q2 Q3
specd={" ".join(spectra)}
reim=true
"""
    return {
        "param": param + _fdm_parameters(model, "zheev", 256),
        "soc.m": """def1ch[2];
norm = Sqrt[extraV^2 + extratb^2];
dot = ((extraV f[#1,0,#2] + extratb a[#1,#2])/norm)&;
bath = ((extraV a[#1,#2] - extratb f[#1,0,#2])/norm)&;
link = - (extrat + I extraalpha) (hoppingElement[d[],dot,UP,UP] + hoppingElement[d[],dot,DO,DO])
       - I extraalpha (hoppingElement[d[],dot,UP,DO] + hoppingElement[d[],dot,DO,UP]);
Hint = extraU nc[number[d[],UP] + number[dot,UP], number[d[],DO] + number[dot,DO]]
     + extraUp (nc[number[d[],UP],number[dot,UP]] + nc[number[d[],DO],number[dot,DO]]);
H = (eps0 - mu) number[d[]] + (eps1 - mu) number[dot] + link + conj[link] + Hint
  + eb number[bath] + V hop[d[],bath];
""",
        "modeloperators.m": """mtSingletOp["n1", number[dot]];
mtSingletOp["double1", hubbard[dot]];
mtSingletOp["sx1", spinx[dot]];
mtSingletOp["interaction", Hint];
mtSingletOp["J01", I (link - conj[link])];
creators = {creation[d[],UP], dot[CR,UP], creation[d[],DO], dot[CR,DO]};
"""
        + "".join(
            f'mtDoubletOp["D{i}", creators[[{i + 1}]]];\n'
            f'mtDoubletOp["Q{i}", komutator[Hint, creators[[{i + 1}]]]];\n'
            for i in range(4)
        )
        + "".join(f'mtSingletOp["{name}", {expr}];\n' for name, expr in density.items()),
        "chain.dat": f"""# mixchain Wilson chain
# version=2 channels=1 Nmax=1 z=1 Lambda=2 bandrescale=1 complex=0
V 0 1 1 0
E 0 1 1 0
T 0 1 1 {xi:.17g}
E 1 1 1 {model.E[1]}
""",
    }


def _soc_compare(model, reference, directory):
    if not (directory / "DONE").is_file():
        raise ValueError("NRG did not finish")
    counts = {(n - 4,): math.comb(8, n) for n in range(9)}
    levels = _sector_levels(directory, counts)
    energy = np.empty(256)
    for (q,), values in levels.items():
        # Merge the two reference parities within each U1 charge sector.
        index = np.flatnonzero(reference["levels/N"] == q + 4)
        energy[index[np.argsort(reference["levels/energy"][index])]] = values
    thermo = _row(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"])
    fields = ["T", "I", "n_d", "n1", "n_d_ud", "double1", "SXd", "sx1", "interaction", "J01"]
    local = _row(directory / "customfdm", [*fields, *_soc_density_ops()])
    for row in (thermo, local):
        max_error("T", row["T"], 1 / float(model.beta), GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    rho = np.empty((4, 4), complex)
    for i in range(4):
        rho[i, i] = local[f"R{i}{i}"]
        for j in range(i + 1, 4):
            rho[i, j] = local[f"R{i}{j}"] + 1j * local[f"I{i}{j}"]
            rho[j, i] = rho[i, j].conjugate()
    values = {
        "levels/energy": energy,
        "local/rho": rho,
        "local/n": [local["n_d"], local["n1"]],
        "local/double": [local["n_d_ud"], local["double1"]],
        "local/Sx": [local["SXd"], local["sx1"]],
        "local/interaction": local["interaction"],
        "local/particle_current": local["J01"],
    }
    for key in ("E", "F", "S", "C"):
        values[f"thermo/{key}"] = thermo[f"{key}_fdm"]
    errors = {k: max_error(k, v, reference[k], SOLVER_ATOL) for k, v in values.items()}

    omega = reference["green/omega"][model.n_iw :]
    green, mixed = np.empty((2, len(omega), 4, 4), complex)
    for op, matrix in (("D", green), ("Q", mixed)):
        for i, j in np.ndindex(4, 4):
            path = directory / f"spec_FDMmats_dens_{op}{i}-D{j}.dat"
            matrix[:, i, j] = _matsubara(path, omega)
    # The first operator is conjugated. Q_i^dagger = [H_int, d_i^dagger]
    # gives F = Sigma G; the order of the matrix factors matters.
    for key, matrix in (
        ("green/matrix", green),
        ("self_energy/mixed", mixed),
        ("self_energy/matrix", mixed @ np.linalg.inv(green)),
    ):
        errors[key] = max_error(key, matrix, reference[key][model.n_iw :], SOLVER_ATOL)
    return {
        "states": len(energy),
        "charge_sectors": len(levels),
        "frequencies": len(omega),
        "max_abs_error": errors,
    }


def _series(directory, cases, *, checkpoints=()):
    """Run finite systems whose inputs differ only in the param file."""
    hashes = {}
    for i, (label, inputs) in enumerate(cases):
        work = directory / str(label)
        work.mkdir(parents=True)
        info = execute(inputs, work, checkpoint=label in checkpoints)
        for tool in info["versions"]:
            if "WARNING:" in (work / f"{tool}.log").read_text():
                raise ValueError(f"{work}: check warnings in {tool}.log")
        files = info.pop("input_sha256")
        hashes[f"{label}/param"] = files.pop("param")
        if i == 0:
            provenance = info
            common = files
        elif info != provenance or files != common:
            raise ValueError(f"{work}: inconsistent solver or shared inputs")
    return {**provenance, "input_sha256": {**common, **hashes}, "runs": len(hashes)}


def _quench_inputs(model, gate, initial):
    files = _inputs(model, gate=gate)
    if initial:
        files["param"] += "tdnrg=initial\nresume=true\n"
    else:
        start, stop = model.time_exponents
        files["param"] += f"""tdnrg=final
tdnrg_initial=../initial/ckpt
tdnrg_tmin=1e{start}
tdnrg_tmax=1e{stop}
tdnrg_ppd={model.points_per_decade}
tdnrg_bins=1000000
tdnrg_alpha=0
tdnrg_work=true
"""
    return files


def _quench_values(directory, reference, i):
    times = reference["dynamics/time"]
    t, real, imag, echo = np.loadtxt(directory / "tdnrg_echo.dat", ndmin=2).T
    max_error("echo time", t, times, GRID_ATOL)
    values = {"dynamics/amplitude": real + 1j * imag, "dynamics/echo": echo}
    # Singlet tables print the same time grid to just eleven significant digits.
    labels = [float(f"{x:.10e}") for x in t]
    for key, op in (("n_d", "n_d"), ("n_up", "n_d_up"), ("n_down", "n_d_down"), ("double", "n_d_ud")):
        path = directory / f"tdnrg_{op}.dat"
        grid, total, kd, dd = np.loadtxt(path, ndmin=2).T
        max_error("singlet time", grid, labels, 0)
        # With one untruncated iteration only discarded-discarded terms contribute.
        max_error("KD trace", kd, np.zeros_like(times), SOLVER_ATOL)
        max_error("DD trace", dd, total, SOLVER_ATOL)
        values[f"dynamics/{key}"] = total
        if key in quench.LOCAL:
            zero, static, _, _ = np.loadtxt(path.with_suffix(".bin"), ndmin=2)[0]
            max_error("static frequency", zero, 0, 0)
            max_error(f"static {key}", static, reference[f"cosine/{key}"][i, 0], SOLVER_ATOL)
    identity = np.loadtxt(directory / "tdnrg_I.dat", ndmin=2)[:, 1]
    max_error("trace", identity, np.ones_like(times), SOLVER_ATOL)
    w, p = np.loadtxt(directory / "tdnrg_work.bin", ndmin=2).T
    if np.any(p <= 0):
        raise ValueError("Nonpositive work probability")
    values["work/omega"], values["work/weight"] = w, p
    values["work/mean"] = w @ p
    values["work/variance"] = (w - values["work/mean"]) ** 2 @ p
    return values


def run_quench(model, reference, directory):
    """Run both orientations with fresh thermal checkpoints and resolve every work line."""
    cases = []
    checkpoints = []
    for i, name in enumerate(quench.DIRECTIONS):
        checkpoints.append(f"{name}/initial")
        cases.append((checkpoints[-1], _quench_inputs(model, i, True)))
        cases.append((f"{name}/final", _quench_inputs(model, 1 - i, False)))
    provenance = _series(directory, cases, checkpoints=checkpoints)
    beta = float(model.beta)
    log_atol = 1e-10  # Separate relative test on the very small transition probabilities.
    results = {}
    work = []
    for i, name in enumerate(quench.DIRECTIONS):
        errors = defaultdict(float)
        for role, gate in (("initial", i), ("final", 1 - i)):
            equilibrium = _star_equilibrium(model, reference, directory / name / role)
            for key, actual in equilibrium.items():
                if key.startswith("local/"):
                    target = reference[key.replace("local/", "dynamics/")][gate, 0]
                else:
                    target = reference[key][gate]
                errors[key] = max(errors[key], max_error(key, actual, target, SOLVER_ATOL))
        values = _quench_values(directory / name / "final", reference, i)
        for key, actual in values.items():
            errors[key] = max_error(key, actual, reference[key][i], SOLVER_ATOL)
        w, p = values["work/omega"], values["work/weight"]
        work.append((w, p))
        log_error = max_error("log p", np.log(p), np.log(reference["work/weight"][i]), log_atol)
        delta = reference["work/delta_F"][i]
        jarzynski = p @ np.exp(-beta * (w - delta))
        results[name] = {
            "lines": len(w),
            "normalization_error": max_error("total probability", p.sum(), 1, SOLVER_ATOL),
            "jarzynski_error": max_error("normalized Jarzynski average", jarzynski, 1, SOLVER_ATOL),
            "max_log_weight_error": log_error,
            "max_abs_error": dict(errors),
        }
    (w, pf), (wr, pr) = work
    max_error("reversed work", w, -wr[::-1], SOLVER_ATOL)
    balance = beta * (w - reference["work/delta_F"][0])
    return {
        **provenance,
        "states_per_run": 64,
        "times_per_direction": len(reference["dynamics/time"]),
        "energy_offset_added": sum(map(float, model.E)),
        "log_weight_atol": log_atol,
        "max_crooks_error": max_error("Crooks", np.log(pf / pr[::-1]), balance, SOLVER_ATOL),
        "directions": results,
    }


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
            green[:, a, b] = (1 if a == b else -1) * _matsubara(path, omega)
    values["green/nambu"] = green
    return values


def run_junction(model, reference, directory):
    """Compare every phase, including the zero-energy transition, without binning."""
    errors = defaultdict(float)
    phases = range(model.phase_steps + 1)
    provenance = _series(directory, ((j, _junction_inputs(model, j)) for j in phases))
    for j in phases:
        work = directory / str(j)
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
        "states_per_run": 64,
        "spectator_degeneracy": 16,
        "frequencies_per_phase": model.n_iw,
        "max_abs_error": dict(errors),
    }


def _holstein_inputs(model, cutoff):
    param = f"""[extra]
eps={model.epsilon_d}
U={model.U}
omega={model.omega_0}
g={model.g}

[param]
model=atom.m
options=Nph={cutoff}
symtype=QS
band=manual
tri=manual
bandrescale=1
Lambda=2
Ninit=0
Nmax=1
data_has_rescaled_energies=false
absolute=true
ops=I A_d n_d n_d_ud nph displ displ^2 displq
specs=displ-displ
specd=A_d-A_d
"""
    return {
        "param": param + _fdm_parameters(model, "dsyevd", 64 * (cutoff + 1)),
        "atom.m": """def1ch[1];
nph = ToExpression[optionvalue["Nph"]];
MAKEPHONON = 1;
H = eps number[d[]] + U hubbard[d[]] + omega phononnumber[nph]
   + g nc[number[d[]]-1, phononx[nph]];
""",
        "theta.dat": "0\n",
        "xi.dat": "0\n0\n",
        "zeta.dat": "0\n0\n",
    }


def _holstein_levels(directory, ladders):
    # Two spectator orbitals: (electron count, twice spin, number of multiplets).
    spectators = ((0, 0, 1), (1, 1, 2), (2, 0, 3), (2, 2, 1), (3, 1, 2), (4, 0, 1))
    target = defaultdict(list)
    for charge, ladder in enumerate(ladders[[0, 1, 3]]):
        dot_spin = int(charge == 1)
        for n, spin, count in spectators:
            for total in range(abs(spin - dot_spin), spin + dot_spin + 1, 2):
                target[n + charge - 3, total + 1].extend(ladder.tolist() * count)
    levels = _sector_levels(directory, {k: len(v) for k, v in target.items()})
    error = max(max_error(f"sector {k}", levels[k], sorted(v), SOLVER_ATOL) for k, v in target.items())
    # The spin-3/2 quartet necessarily has a singly occupied dot.
    bottoms = np.array([levels[k][0] for k in ((-3, 1), (0, 4), (0, 4), (3, 1))])
    return bottoms, error


def _holstein_values(model, reference, directory):
    thermo = _row(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"])
    fields = ["T", "I", "n_d", "n_d_ud", "nph", "displ", "displ^2", "displq"]
    local = _row(directory / "customfdm", fields)
    beta = float(model.beta)
    for row in (thermo, local):
        max_error("T", row["T"], 1 / beta, GRID_ATOL)
    max_error("identity", local["I"], 1, SOLVER_ATOL)
    # Native bosonic FDM gives -<T X(tau) X(0)> including the disconnected term.
    chi = -_matsubara(directory / "corr_FDMmats_dens_displ-displ.dat", reference["phonon/omega"])
    chi[0] -= beta * local["displ"] ** 2
    # QS produces one per-spin Green function for the two equivalent projections.
    path = directory / "spec_FDMmats_dens_A_d-A_d.dat"
    green = _matsubara(path, reference["green/omega"][model.n_iw :])
    return {
        "thermo/E": thermo["E_fdm"],
        "thermo/F": thermo["F_fdm"] + math.log(16) / beta,
        "thermo/S": thermo["S_fdm"] - math.log(16),
        "thermo/C": thermo["C_fdm"],
        "local/n_d": local["n_d"],
        "local/double": local["n_d_ud"],
        "local/n_ph": local["nph"],
        "local/X": local["displ"],
        "local/X2": local["displ^2"],
        "local/Xq": local["displq"],
        "green/up": green,
        "green/down": green,
        "phonon/chi": chi,
    }


def run_holstein(model, reference, directory):
    """Check all levels against matched bare-basis ED and convergence to the infinite oscillator."""
    cases = ((n, _holstein_inputs(model, n)) for n in holstein.CUTOFFS)
    provenance = _series(directory, cases)
    convergence = []
    for cutoff in holstein.CUTOFFS:
        work = directory / str(cutoff)
        ladders, finite = holstein.diagonalize(model, cutoff)
        values = _holstein_values(model, reference, work)
        values["levels/energy"], spectrum_error = _holstein_levels(work, ladders)
        errors = {}
        matched = {}
        tolerance = SOLVER_ATOL if cutoff == holstein.CUTOFFS[-1] else None
        for key, actual in values.items():
            mesh = slice(model.n_iw, None) if key.startswith("green/") else Ellipsis
            matched[key] = max_error(key, actual, np.asarray(finite[key])[mesh], SOLVER_ATOL)
            errors[key] = max_error(key, actual, reference[key][mesh], tolerance)
        convergence.append(
            {
                "max_phonon": cutoff,
                "states": 64 * (cutoff + 1),
                "matched_spectrum_max_abs_error": spectrum_error,
                "matched_observables_max_abs_error": max(matched.values()),
                "max_abs_error": errors,
            }
        )
    return {
        **provenance,
        "spectator_degeneracy": 16,
        "frequencies_per_spin": model.n_iw,
        "bosonic_frequencies": model.n_iw,
        "convergence": convergence,
    }


def _ssh_inputs(model, i, length, system):
    # These are physical bonds, not a discretized continuum. Lambda and
    # betabar only set the intermediate energy and temperature scales.
    beta = float(model.beta)
    betabar = beta * 2 ** (1 - length / 2) / (2 * math.log(2))
    extra = "[extra]\ndelta=0\nU=0\nGamma=-1\n\n" if system == "SIAM" else ""
    param = f"""{extra}[param]
model={system}
symtype=QS
band=manual
bandrescale=1
discretization=Z
tri=manual
Lambda=2
z=1
Ninit=0
Nmax={length - 1}
keep={4 ** (length + 1)}
keepenergy=-1
keepmin=0
safeguard=0
fixeps=1e-12
calc0=true
betabar={betabar:.17g}
prec_td=17
width_td=25
diag=dsyev
diagratio=1
diag_mode=serial
data_has_rescaled_energies=false
done=true
dumpflow=1
"""
    if system == "SIAM":
        param += f"""ops=I A_d sigma_d
specd=A_d-A_d
spect=sigma_d-sigma_d
specchit=sigma_d-sigma_d
chitp_ratio=1
T={1 / beta:.17g}
fdmmats=true
fdm_cutoff=0
mats={model.n_iw}
prec_xy=17
broaden=false
savebins=true
fdm=true
fdmgt=true
emin=1e-9
emax=10
bins=1000
discard_trim=0
discard_immediately=0
"""
    return {
        "param": param,
        "theta.dat": f"{math.pi * float(model.V) ** 2:.17g}\n",
        "xi.dat": "".join(f"{x:.17g}\n" for x in model.bonds(i, length)) + "0\n",
        "zeta.dat": "0\n" * length,
    }


def _ssh_shells(model, i, length, system, directory):
    bonds = model.bonds(i, length)
    prefix = [float(model.V)] if system == "SIAM" else []
    flow = json.loads((directory / "flow.json").read_text())
    max_error("physical hoppings", flow["chain"]["xi"], [[*bonds, 0]], 0)
    max_error("onsite energies", flow["chain"]["zeta"], np.zeros((1, length)), 0)
    records = [json.loads(line) for line in (directory / "flow.jsonl").read_text().splitlines()]
    if len(records) != length or any(
        r["N"] != j or r["nkept_states"] != 4 ** (j + 1 + len(prefix)) for j, r in enumerate(records)
    ):
        raise ValueError(f"{directory}: missing or truncated SSH shell")
    # An odd number of sites gives a zero orbital: empty, singly occupied
    # (doublet), or full. Check this independently of the lowest spectral bin.
    splitting = 0.0
    for r in records:
        odd = (r["N"] + 1 + len(prefix)) % 2
        sectors = [[-1, 1], [0, 2], [1, 1]] if odd else [[0, 1]]
        if sorted(row[1] for row in r["levels"]) != sectors:
            raise ValueError(f"{directory}: unexpected ground multiplets at shell {r['N']}")
        excitation = [r["omega"] * row[0] for row in r["levels"]]
        splitting = max(
            splitting, max_error("ground splitting", excitation, np.zeros(len(sectors)), SOLVER_ATOL)
        )
    td = np.loadtxt(directory / "td", ndmin=2)
    if td.shape != (length, 9):
        raise ValueError(f"{directory}: unexpected QS thermodynamics table")
    T = 2 ** (np.arange(length - 1, -1, -1) / 2) / float(model.beta)
    max_error("shell temperatures", td[:, 0], T, GRID_ATOL)
    traces = [thermo.host(prefix + bonds[:j], t, paired=True) for j, t in enumerate(T)]
    values = td[:, [-1, 1]]
    error = max_error(f"{system} shell traces", values, traces, SOLVER_ATOL)
    if prefix:
        grid, local = np.loadtxt(directory / "chit_CHIT_dens_sigma_d-sigma_d.dat")[::-1].T
        max_error("CHIT temperatures", grid, T, GRID_ATOL)
        expected = [t * ssh.response(*ssh.levels(prefix + bonds[:j]), t)[0] for j, t in enumerate(T)]
        error = max(error, max_error("shell Tchi_loc", local, expected, SOLVER_ATOL))
        values = np.column_stack((values, local))
    return values[-1], error, splitting


def _ssh_spectra(directory, energy, beta):
    """Resolve the nonoverlapping fermion lines and the elastic spin weight."""
    x, p = np.fromfile(directory / "spec_FDM_dens_A_d-A_d.bin").reshape(-1, 2).T
    max_error("fermion sum", p.sum(), 1, SOLVER_ATOL)
    positions, masses = [], []
    for level in energy:
        # Linear interpolation in log |omega| preserves the logarithmic
        # centroid. An exact zero is deposited in the two innermost bins.
        if abs(level) < SOLVER_ATOL:
            mask = abs(x) == 1e-9
            positions.append(0.0)
        else:
            mask = (x * level > 0) & (abs(np.log10(abs(x / level))) <= 0.001)
            if p[mask].sum() <= 0:
                raise ValueError(f"{directory}: missing fermion line near {level}")
            center = np.average(np.log(abs(x[mask])), weights=p[mask])
            positions.append(math.copysign(math.exp(center), level))
        masses.append(p[mask].sum())
    x, p = np.fromfile(directory / "spin_FDMgt_dens_sigma_d-sigma_d.bin").reshape(-1, 2).T
    max_error("equal-time local spin variance", p.sum(), 1 / 8, SOLVER_ATOL)
    return np.array(positions), np.array(masses), beta * p[abs(x) == 1e-9].sum()


def _ssh_compare(model, reference, i, length, directory, full, clean):
    beta = float(model.beta)
    e, w = ssh.levels([float(model.V), *model.bonds(i, length)])
    energy, weight, elastic = _ssh_spectra(directory, e, beta)
    green = _matsubara(
        directory / "spec_FDMmats_dens_A_d-A_d.dat", reference["green/omega"][model.n_iw :]
    )
    chi = -_matsubara(directory / "spin_FDMmats_dens_sigma_d-sigma_d.dat", reference["spin/omega"])
    finite = ssh.open_chain(model, i, length)
    # The finite chain also has elastic contributions from its band levels.
    diagonal = beta / 8 * np.sum((w / np.cosh(beta * e / 2)) ** 2)
    matched = {
        "lines/energy": max_error("lines", energy, e, SOLVER_ATOL),
        "lines/weight": max_error("masses", weight, w, SOLVER_ATOL),
        "green/up": max_error("G", green, finite["green/up"][model.n_iw :], SOLVER_ATOL),
        "spin/chi": max_error("chi", chi, finite["spin/chi"], SOLVER_ATOL),
        "spin/elastic": max_error("elastic", elastic, diagonal, SOLVER_ATOL),
    }
    inside = abs(e) < float(model.strong) - float(model.weak)
    selected = reference["poles/termination"] == i
    errors = {
        "poles/omega": max_error("poles", energy[inside], reference["poles/omega"][selected]),
        "poles/weight": max_error("residues", weight[inside], reference["poles/weight"][selected]),
        "green/up": max_error("G", green, reference["green/up"][i, model.n_iw :]),
        "spin/chi": max_error("chi", chi, reference["spin/chi"][i]),
        "spin/elastic": max_error("elastic", elastic, reference["spin/elastic"][i]),
    }
    observables = dict(zip(ssh.THERMAL, full - np.r_[clean, 0]))
    for name, value in observables.items():
        key = f"thermo/{name}"
        matched[key] = max_error(name, value, finite[key][model.thermal_index], SOLVER_ATOL)
        errors[key] = max_error(name, value, reference[key][i, model.thermal_index])
    return {
        "bath_sites": length,
        "thermo": observables,
        "matched_max_abs_error": matched,
        "continuum_max_abs_error": errors,
    }


def run_ssh(model, reference, directory):
    """Two lengths per termination, each with a host ending on the same strong bond."""
    inputs = sha256()
    versions = None
    splitting = 0.0
    convergence = {}
    for i, end in enumerate(ssh.ENDS):
        convergence[end] = []
        for length in (3 + i, 5 + i):
            pair = directory / end / str(length)
            rows, errors = {}, {}
            for system in ("SIAM", "CLEAN"):
                work = pair / system
                work.mkdir(parents=True)
                info = execute(_ssh_inputs(model, i, length, system), work)
                for tool in info["versions"]:
                    if "WARNING:" in (work / f"{tool}.log").read_text():
                        raise ValueError(f"{work}: check warnings in {tool}.log")
                for _, digest in sorted(info.pop("input_sha256").items()):
                    inputs.update(digest.encode())
                if versions is not None and info != versions:
                    raise ValueError(f"{work}: inconsistent solver or platform")
                versions = info
                rows[system], errors[system], gap = _ssh_shells(model, i, length, system, work)
                splitting = max(splitting, gap)
            result = _ssh_compare(
                model, reference, i, length, pair / "SIAM", rows["SIAM"], rows["CLEAN"]
            )
            convergence[end].append({**result, "max_shell_error": errors})
    return {
        **versions,
        "runs": 8,
        "inputs_sha256": inputs.hexdigest(),
        "T": 1 / float(model.beta),
        "max_ground_splitting": splitting,
        "convergence": convergence,
    }
