"""Generate and verify packe reference entries, or compare a solver's results."""

import argparse
import json
import math
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import (
    chains,
    continuum,
    cthyb,
    evaluation,
    flat,
    holstein,
    hund,
    junction,
    nrg,
    pseudogap,
    quench,
    release,
    review,
    siam,
    site,
    soc,
    spectra,
    ssh,
    sweep,
    triqs,
)
from .reference import (
    GRID_ATOL,
    PROBLEMS,
    SOLVER_ATOL,
    Continuum,
    Dynamics,
    Pseudogap,
    generate,
    load_problem,
    max_error,
    verify,
)


def compare_table(path, data, atol):
    if not math.isfinite(atol) or atol < 0:
        raise ValueError("atol must be finite and nonnegative")
    rows = np.loadtxt(path, ndmin=2)
    if "bath/Delta" in data:
        if rows.shape[1] != 2:
            raise ValueError("Expected Delta E_doublet_minus_E_singlet")
        continuum.check_temperatures(rows[:, 0], data["bath/Delta"], label="Delta")
        error = max_error("levels/gap", rows[:, 1], data["levels/gap"], atol)
        print(f"Signed splitting: max absolute error = {error:.6g} over {len(rows)} gaps")
        return
    if "bath/Gamma_0" in data or "thermo/T_over_Gamma" in data:
        if "bath/Gamma_0" in data:
            axis, temp = "bath/Gamma_0", "thermo/T"
            keys = continuum.OBSERVABLES
        else:
            axis, temp = "bath/Gamma", "thermo/T_over_Gamma"
            keys = ("Gamma_chi", "Gamma_S_over_T")
        if rows.shape[1] != 4:
            raise ValueError(f"Expected {axis} {temp} {' '.join(keys)}")
        grid, t = data[axis], data[temp]
        continuum.check_temperatures(rows[:, 0], np.repeat(grid, len(t)), label=axis)
        continuum.check_temperatures(rows[:, 1], np.tile(t, len(grid)), label=temp)
        for key, col in zip(keys, rows[:, 2:].T):
            error = max_error(key, col, data[f"thermo/{key}"].ravel(), atol)
            print(f"{key}: max absolute error = {error:.6g} over {len(rows)} points")
        return
    if "thermo/T" in data and "transport/Y" in data and rows.shape[1] == 5:
        continuum.check_temperatures(rows[:, 0], data["thermo/T"])
        for key, column in zip(
            ("thermo/S_imp", "thermo/Tchi_imp", "transport/X", "transport/Y"), rows[:, 1:].T
        ):
            error = max_error(key, column, data[key], atol)
            print(f"{key}: max absolute error = {error:.6g}")
        return
    if "resolved/G" in data or "spectral/Y" in data:
        compare_dynamics(rows, data, atol)
        return
    if "green/matrix" in data:
        compare_soc(rows, data, atol)
        return
    if "bath/first" in data:
        compare_ssh(rows, data, atol)
        return
    if "dynamics/time" in data:
        compare_quench(rows, data, atol)
        return
    if "thermo/T" in data and rows.shape[1] == 3:
        T, S, Tchi = rows.T
        continuum.check_temperatures(T, data["thermo/T"])
        for key, column in zip(continuum.OBSERVABLES, (S, Tchi)):
            error = max_error(key, column, data[f"thermo/{key}"], atol)
            print(f"{key}: max absolute error = {error:.6g} over {len(T)} temperatures")
        return
    if "spectral/A" in data and rows.shape[1] == 2:
        omega, density = rows.T
        max_error("omega", omega, data["spectral/omega"], GRID_ATOL)
        error = max_error("spectral/A", density, data["spectral/A"], atol)
        print(f"Per spin: max |delta A| = {error:.6g} over {len(omega)} energies")
        return
    if "thermo/T" in data and ("local/double" in data or "local/spin_dot" in data):
        keys = ["thermo/S_imp", "thermo/Tchi_imp"]
        if "local/spin_dot" in data:
            keys.append("local/spin_dot")
        elif "local/n_ph" in data:
            keys.extend(("local/double", "local/n_ph", "local/charge_displacement"))
        else:
            keys.extend(("local/n_d", "local/double"))
            if "local/Sz" in data:
                keys.append("local/Sz")
        continuum.check_temperatures(rows[:, 0], data["thermo/T"])
        for key, values in zip(keys, rows[:, 1:].T, strict=True):
            error = max_error(key, values, data[key], atol)
            print(f"{key}: max absolute error = {error:.6g}")
        return
    if "green/nambu" in data:
        compare_junction(rows, data, atol)
        return
    if "green/up" not in data:
        raise ValueError("Expected three columns: T S_imp Tchi_imp")
    if "phonon/chi" in data and rows.shape[1] == 3:
        nu, real, imag = rows.T
        max_error("nu", nu, data["phonon/omega"], GRID_ATOL)
        error = max_error("phonon/chi", real + 1j * imag, data["phonon/chi"], atol)
        print(f"Displacement: max |delta chi| = {error:.6g} over {len(nu)} frequencies")
        return
    shape = data["green/up"].shape[1:]
    columns = 1 + 4 * math.prod(shape)
    if rows.shape[1] != columns:
        raise ValueError(f"Expected {columns} columns for the spin-resolved Green functions")
    omega = rows[:, 0]
    # Accept the full mesh or its complete positive half, with no interpolation.
    start = len(data["green/omega"]) // 2 if np.all(omega > 0) else 0
    max_error("omega", omega, data["green/omega"][start:], GRID_ATOL)
    blocks = (rows[:, 1::2] + 1j * rows[:, 2::2]).reshape(len(omega), 2, *shape)
    for i, spin in enumerate(("up", "down")):
        values = blocks[:, i]
        error = max_error(spin, values, data[f"green/{spin}"][start:], atol)
        print(f"{spin}: max |delta G| = {error:.6g} over {len(omega)} frequencies")


def compare_dynamics(rows, data, atol):
    """Keep shell transport, real-axis spectra and finite-resolution values distinct."""
    columns = rows.shape[1]
    grid = "spectral/omega"
    if "resolved/T_matrix" in data:
        if columns == 3:
            values = {"spectral/X": rows[:, 1], "spectral/Y": rows[:, 2]}
        elif columns == 6:
            continuum.check_temperatures(rows[:, 1], data["resolved/eta"], label="eta")
            values = {
                "resolved/G_f": rows[:, 2] + 1j * rows[:, 3],
                "resolved/T_matrix": rows[:, 4] + 1j * rows[:, 5],
            }
        else:
            raise ValueError("Expected omega X Y or omega eta ReG_f ImG_f ReT ImT")
    elif "transport/Y" in data:
        if columns != 3:
            raise ValueError("Expected omega X Y or T X Y for Kondo scattering")
        if np.all(np.diff(rows[:, 0]) < 0):
            grid = "transport/T"
        root = grid.split("/")[0]
        values = {f"{root}/X": rows[:, 1], f"{root}/Y": rows[:, 2]}
    elif columns in (2, 3):
        values = {"spectral/A": rows[:, 1]}
        if columns == 3:
            values["spin/B"] = rows[:, 2]
    elif columns == 5 and "spectral/A_dyson" in data:
        values = {
            "spectral/A": rows[:, 1],
            "spectral/A_dyson": rows[:, 2],
            "spectral/Sigma": rows[:, 3] + 1j * rows[:, 4],
        }
    elif columns == 4 or (columns == 6 and "resolved/Sigma" in data):
        continuum.check_temperatures(rows[:, 1], data["resolved/eta"], label="eta")
        values = {"resolved/G": rows[:, 2] + 1j * rows[:, 3]}
        if columns == 6:
            values["resolved/Sigma"] = rows[:, 4] + 1j * rows[:, 5]
    else:
        raise ValueError("Expected omega A [B] or omega eta ReG ImG [ReSigma ImSigma]")
    continuum.check_temperatures(rows[:, 0], data[grid], label=grid)
    for key, actual in values.items():
        error = max_error(key, actual, data[key], atol)
        print(f"{key}: max absolute error = {error:.6g} over {len(rows)} points")


def compare_soc(rows, data, atol):
    if rows.shape[1] not in (33, 65, 97):
        raise ValueError("Expected omega followed by 4 x 4 complex matrices: G, optionally Sigma and F")
    omega = rows[:, 0]
    start = len(data["green/omega"]) // 2 if np.all(omega > 0) else 0
    max_error("omega", omega, data["green/omega"][start:], GRID_ATOL)
    matrices = (rows[:, 1::2] + 1j * rows[:, 2::2]).reshape(len(omega), -1, 4, 4)
    keys = ("green/matrix", "self_energy/matrix", "self_energy/mixed")
    for i, key in enumerate(keys[: matrices.shape[1]]):
        error = max_error(key, matrices[:, i], data[key][start:], atol)
        print(f"{key}: max absolute error = {error:.6g} over {len(omega)} frequencies")


def compare_ssh(rows, data, atol):
    if rows.shape[1] == 2:
        # Both signed poles of the weak-first bath, then the strong-first zero mode.
        for key, values in zip(("poles/omega", "poles/weight"), rows.T):
            error = max_error(key, values, data[key], atol)
            print(f"{key}: max absolute error = {error:.6g}")
        return
    start = 0
    if rows.shape[1] == 3:
        grid = "spin/omega"
        values = {"spin/chi": rows[:, 2]}
    elif rows.shape[1] == 4:
        grid = "spectral/omega"
        values = {"spectral/Gamma": rows[:, 2], "spectral/A": rows[:, 3]}
    elif rows.shape[1] == 5:
        grid = "thermo/T"
        values = {f"thermo/{k}": col for k, col in zip(ssh.THERMAL, rows[:, 2:].T)}
    elif rows.shape[1] == 6:
        grid = "green/omega"
        if np.all(rows[:, 1] > 0):
            start = len(data[grid]) // 2
        values = {"green/Delta": rows[:, 2] + 1j * rows[:, 3], "green/up": rows[:, 4] + 1j * rows[:, 5]}
    else:
        raise ValueError("Expected 2 to 6 columns for SSH end-level data")
    axis = data[grid][start:]
    max_error("termination", rows[:, 0], np.repeat([0, 1], len(axis)), 0)
    if grid == "thermo/T":
        continuum.check_temperatures(rows[:, 1], np.tile(axis, 2))
    else:
        max_error(grid, rows[:, 1], np.tile(axis, 2), GRID_ATOL)
    for key, actual in values.items():
        error = max_error(key, actual.reshape(2, len(axis)), data[key][:, start:], atol)
        print(f"{key}: max absolute error = {error:.6g} over both terminations")


def compare_quench(rows, data, atol):
    if rows.shape[1] == 3:
        direction, energy, mass = rows.T
        shape = data["work/omega"].shape
        max_error("direction", direction, np.repeat([0, 1], shape[1]), 0)
        if np.any(mass <= 0) or not np.all(np.diff(energy.reshape(shape), axis=1) > 0):
            raise ValueError("Expected increasing work values with positive probability masses")
        ew = max_error("W", energy.reshape(shape), data["work/omega"], atol)
        ep = max_error("log p", np.log(mass.reshape(shape)), np.log(data["work/weight"]), atol)
        print(f"Work: max |delta W| = {ew:.6g}, max |delta log p| = {ep:.6g} over {len(mass)} lines")
        return
    if rows.shape[1] != 8:
        raise ValueError("Expected 8 columns for quench dynamics or 3 for work probabilities")
    direction, time, up, down, double, real, imag, echo = rows.T
    grid = data["dynamics/time"]
    max_error("direction", direction, np.repeat([0, 1], len(grid)), 0)
    max_error("time", time, np.tile(grid, 2), GRID_ATOL)
    names = (*quench.LOCAL, "amplitude", "echo")
    for key, actual in zip(names, (up, down, double, real + 1j * imag, echo)):
        error = max_error(key, actual.reshape(2, len(grid)), data[f"dynamics/{key}"], atol)
        print(f"{key}: max absolute error = {error:.6g} over both directions")


def compare_junction(rows, data, atol):
    phases = data["phase/phi"]
    if rows.shape[1] == 5:
        phi, gap, real, imag, current = rows.T
        max_error("phi", phi, phases, GRID_ATOL)
        for key, values in (
            ("levels/gap", gap),
            ("local/pair", real + 1j * imag),
            ("local/current", current),
        ):
            error = max_error(key, values, data[key], atol)
            print(f"{key}: max absolute error = {error:.6g} over {len(phases)} phases")
        return
    if rows.shape[1] != 10:
        raise ValueError("Expected 5 columns for static junction data or 10 for the Nambu matrix")
    omega = data["green/omega"]
    start = len(omega) // 2 if np.all(rows[:, 1] > 0) else 0
    omega = omega[start:]
    max_error("phi", rows[:, 0], np.repeat(phases, len(omega)), GRID_ATOL)
    max_error("omega", rows[:, 1], np.tile(omega, len(phases)), GRID_ATOL)
    values = (rows[:, 2::2] + 1j * rows[:, 3::2]).reshape(len(phases), len(omega), 2, 2)
    error = max_error("green/nambu", values, data["green/nambu"][:, start:], atol)
    print(f"Nambu: max |delta G| = {error:.6g} over {len(phases)} phases and {len(omega)} frequencies")


def native_method(model):
    if isinstance(model, chains.Chain):
        return sweep
    if isinstance(model, Continuum):
        return continuum
    if isinstance(model, Dynamics) and not model.free:
        return spectra
    return None


def check(problem, args):
    path = args.reference or problem.directory / "reference.h5"
    dynamics = isinstance(problem.model, Dynamics)
    if args.command == "verify" and args.from_runs and not (dynamics and args.nrg):
        raise ValueError("Use verify --from-runs with rlm-001, siam-003 or kondo-002 and --nrg")
    if (
        args.command == "verify"
        and (args.triqs or args.cthyb_file)
        and not isinstance(problem.model, (siam.Star, hund.Dimer, soc.SpinOrbit, *cthyb.MODELS))
    ):
        raise ValueError(f"{problem.id} has no associated TRIQS archive")
    if args.command == "verify" and args.cthyb_file and not isinstance(problem.model, cthyb.MODELS):
        raise ValueError("--cthyb-file requires siam-004, siam-005, siam-006 or hund-002")
    method = native_method(problem.model)
    if method:
        data, study, info = method.verify(problem, path)
        report = {"nrg": info, "study": study}
    else:
        data = verify(problem, path)
        report = {"datasets_reproduced": len(data), "solver_atol": SOLVER_ATOL, "grid_atol": GRID_ATOL}
    if args.command == "compare":
        compare_table(args.table, data, args.atol)
        return

    report = {
        "id": problem.id,
        "revision": problem.revision,
        "problem_sha256": problem.digest,
        "reference_sha256": sha256(path.read_bytes()).hexdigest(),
        **report,
    }
    if dynamics:
        check_dynamics(problem, args, data, report, path)
    elif method is sweep:
        print(f"{problem.id} r{problem.revision}: verified {study['runs']} native calculations")
        if args.triqs or args.cthyb_file:
            result = cthyb.compare(problem, data, args.cthyb_file or problem.directory / "cthyb.json")
            report["cthyb"] = result
            largest = max(abs(row["delta"]) / row["se"] for row in result["checks"])
            print(f"TRIQS/CT-HYB: maximum difference {largest:.3g} Monte Carlo standard errors")
        if args.nrg:
            report["replay"] = sweep.reproduce(problem, path, args.jobs)
            error = max(report["replay"]["max_abs_error"].values())
            print(f"NRG Ljubljana: primary series reproduced, max absolute error {error:.6g}")
    elif isinstance(problem.model, Continuum):
        print(
            f"{problem.id} r{problem.revision}: verified {len(data['thermo/T'])} temperatures "
            "from archived impurity/host pairs"
        )
        if "boundary_entropy" in study:
            check = study["boundary_entropy"]
            print(
                f"S_imp at T/D={check['T'][-1]:g}: {check['S_imp']['primary'][-1]:.8f}, "
                f"difference from ln(2)/2: {check['primary_minus_limit'][-1]:+.3g}"
            )
        if args.nrg:
            report["replay"] = continuum.reproduce(problem, path, args.jobs)
            error = max(report["replay"]["max_abs_error"].values())
            print(f"NRG Ljubljana: primary series reproduced, max absolute error {error:.6g}")
    elif isinstance(problem.model, Pseudogap):
        check_pseudogap(problem, args, data, report)
    elif isinstance(problem.model, ssh.SSH):
        check_ssh(problem, args, data, report)
    else:
        check_discrete(problem, args, data, report)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with args.report.open("x", encoding="utf-8") as output:
            json.dump(report, output, indent=2, allow_nan=False)
            output.write("\n")


def check_dynamics(problem, args, data, report, path):
    print(f"{problem.id} r{problem.revision}: verified {len(data['spectral/omega'])} frequencies")
    if problem.model.free:
        other = flat.quadrature(problem.model)
        errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in other.items()}
        report["quadrature_max_abs_error"] = errors
        print(f"Bath and spin quadrature: max absolute error {max(errors.values()):.6g}")
        if args.nrg:
            work = args.from_runs or spectra.sweep(problem, args.jobs)
            evidence, info = spectra.collect(problem, work)
            checks = spectra.calibrate(problem.model, data, evidence)
            report["nrg"] = {**info, **checks}
            for key, result in checks["calibration"].items():
                print(f"{key}: NRG vs exact continuum, max absolute error {result['max_abs_error']:.6g}")
        return
    if problem.model.scattering:
        check = report["study"]["boundary"]
        row = check["series"]["primary"]
        print(f"T/D={check['T']:g}: Y={row['Y']:.8f}, 1-2Y={row['one_minus_2Y']:+.6g}")
    else:
        print(f"Dyson check: max |delta G| = {report['study']['max_dyson_residual']:.6g}")
    if args.nrg:
        report["replay"] = spectra.reproduce(problem, path, args.jobs, args.from_runs)
        report["replay"]["reused_runs"] = bool(args.from_runs)
        error = max(report["replay"]["max_abs_error"].values())
        print(f"NRG Ljubljana: primary series reproduced, max absolute error {error:.6g}")


def check_pseudogap(problem, args, data, report):
    print(f"{problem.id} r{problem.revision}: reproduced all {len(data)} datasets")
    star = pseudogap.star(problem.model)
    errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in star.items()}
    report["star_max_abs_error"] = errors
    print(
        f"Bath quadrature: max |delta S_imp| = {errors['thermo/S_imp']:.6g}, "
        f"max |delta Tchi_imp| = {errors['thermo/Tchi_imp']:.6g}, "
        f"max |delta G| = {errors['green/up']:.6g}"
    )
    if args.nrg:
        evidence, info = continuum.collect(problem, continuum.sweep(problem, args.jobs))
        checks = continuum.compare_pseudogap(problem.model, data, evidence)
        report["nrg"] = {**info, **checks}
        for name, result in checks["series"].items():
            errors = result["max_abs_error"]
            print(
                f"NRG Ljubljana ({name}): max |delta S_imp| = {errors['S_imp']:.6g}, "
                f"max |delta Tchi_imp| = {errors['Tchi_imp']:.6g}"
            )


def native_directory(work):
    work.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="nrg-", dir=work))
    print(f"NRG Ljubljana inputs, logs and outputs: {directory}", flush=True)
    return directory


def check_ssh(problem, args, data, report):
    print(f"{problem.id} r{problem.revision}: reproduced all {len(data)} datasets")
    chain = ssh.diagonalize(problem.model)
    errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in chain.items()}
    report["bath_sites"] = ssh.LONG_CHAINS
    report["chain_max_abs_error"] = errors
    print(
        f"Open chains: max |delta S_imp| = {errors['thermo/S_imp']:.6g}, "
        f"max |delta chi_loc| = {errors['spin/chi']:.6g}"
    )
    if args.nrg:
        result = nrg.run_ssh(problem.model, data, native_directory(Path("runs") / problem.id))
        report["nrg"] = result
        for end, checks in result["convergence"].items():
            matched = max(max(row["matched_max_abs_error"].values()) for row in checks)
            errors = checks[-1]["continuum_max_abs_error"]
            print(
                f"NRG Ljubljana ({end} first): matched-chain max error = {matched:.6g}, "
                f"longer chain vs continuum: |delta S_imp| = {errors['thermo/S_imp']:.6g}"
            )


def check_discrete(problem, args, data, report):
    print(f"{problem.id} r{problem.revision}: reproduced all {len(data)} datasets")
    run = nrg.run
    if isinstance(problem.model, soc.SpinOrbit):
        ed = soc.diagonalize(problem.model)
        errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in ed.items()}
        report["ed_max_abs_error"] = errors
        print(
            f"Spin-z basis ED: max |delta G| = {errors['green/matrix']:.6g}, "
            f"max |delta Sigma| = {errors['self_energy/matrix']:.6g}"
        )
    elif isinstance(problem.model, quench.Gate):
        run = nrg.run_quench
        evolved = quench.propagate(problem.model, data["dynamics/time"])
        errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in evolved.items()}
        report["propagation_max_abs_error"] = errors
        print(
            f"Full-space evolution: max |delta n_d| = {errors['dynamics/n_d']:.6g}, "
            f"max |delta amplitude| = {errors['dynamics/amplitude']:.6g}"
        )
    elif isinstance(problem.model, junction.Junction):
        run = nrg.run_junction
        ed = junction.diagonalize(problem.model)
        errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in ed.items()}
        report["ed_max_abs_error"] = errors
        count = len(data["phase/phi"])
        print(f"Fock-space ED: {count} phases, max |delta G| = {errors['green/nambu']:.6g}")
    elif isinstance(problem.model, holstein.Atom):
        run = nrg.run_holstein
        cutoff = holstein.CUTOFFS[-1]
        _, ed = holstein.diagonalize(problem.model, cutoff)
        errors = {k: max_error(k, v, data[k], SOLVER_ATOL) for k, v in ed.items()}
        report["ed_max_phonon"] = cutoff
        report["ed_max_abs_error"] = errors
        green_error = max(errors["green/up"], errors["green/down"])
        print(
            f"Bare oscillator ED: n_ph <= {cutoff}, max |delta G| = {green_error:.6g}, "
            f"max |delta chi_X| = {errors['phonon/chi']:.6g}"
        )
    work = Path("runs") / problem.id
    if args.nrg:
        result = run(problem.model, data, native_directory(work))
        report["nrg"] = result
        if isinstance(problem.model, quench.Gate):
            for name, checks in result["directions"].items():
                errors = checks["max_abs_error"]
                print(
                    f"NRG Ljubljana ({name}): {checks['lines']} work lines, "
                    f"max |delta n_d| = {errors['dynamics/n_d']:.6g}, "
                    f"max |delta amplitude| = {errors['dynamics/amplitude']:.6g}"
                )
            return
        final = result["convergence"][-1] if "convergence" in result else result
        errors = final["max_abs_error"]
        response = ""
        if "green/nambu" in errors:
            count = f"{result['runs']} phases"
            green_error = errors["green/nambu"]
        elif "green/matrix" in errors:
            count = f"{final['states']} states"
            green_error = errors["green/matrix"]
            response = f", max |delta Sigma| = {errors['self_energy/matrix']:.6g}"
        else:
            count = f"{final['states']} states"
            green_error = max(errors["green/up"], errors["green/down"])
        if "phonon/chi" in errors:
            count = f"{result['runs']} cutoffs, finest {count}"
            response = f", max |delta chi_X| = {errors['phonon/chi']:.6g}"
        print(
            f"NRG Ljubljana: {count}, max |delta E| = {errors['levels/energy']:.6g}, "
            f"max |delta G| = {green_error:.6g}{response}"
        )
    if args.triqs:
        report["triqs"] = triqs.compare(problem, data, work / "triqs")
        for solver, result in report["triqs"]["solvers"].items():
            error = max(result["max_abs_error"].values())
            status = (
                "within tolerance" if result["within_tolerance"] else "OUTSIDE tolerance (diagnostic)"
            )
            print(f"TRIQS/{solver}: max |delta G| = {error:.6g}, {status}")
            if "cutoff_diagnostic" in result:
                cutoff = result["cutoff_diagnostic"]
                residual = max(d["max_abs_error"] for d in cutoff.values())
                print(
                    f"  With coefficient cutoff {cutoff['up']['coefficient_cutoff']:g}: "
                    f"max |delta G| = {residual:.6g}"
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    entries = {p.parent.name: p.parent for p in sorted(PROBLEMS.glob("*/problem.yaml"))}
    commands.add_parser("list", help="list available problems")
    web = commands.add_parser("site", help="generate the offline searchable catalogue with Pandoc")
    web.add_argument("--output", type=Path, required=True, help="new directory")
    freeze = commands.add_parser("release", help="build a reproducible local ZIP from a clean checkout")
    freeze.add_argument("version", help="MAJOR.MINOR.PATCH[-rc.N]")
    freeze.add_argument("--output", type=Path, default=Path("runs/releases"), help="output directory")
    freeze.add_argument("--lock", action="store_true", help="write a new releases/VERSION.json record")
    freeze.add_argument("--metadata", type=Path, help="editorial metadata for a reviewed edition")
    inspect = commands.add_parser("check-release", help="verify a ZIP against a trusted version record")
    inspect.add_argument("archive", type=Path)
    inspect.add_argument("--record", required=True, type=Path)
    assess = commands.add_parser("evaluate", help="inspect numerical evidence and limits of use")
    assess.add_argument("problem", choices=entries)
    assess.add_argument("--observable", help="restrict to one HDF5 path, e.g. spectral/A")
    assess.add_argument("--json", action="store_true", help="include pointwise sensitivity data")
    audit = commands.add_parser("audit", help="check the whole catalogue and saved evidence")
    audit.add_argument("--recompute", action="store_true", help="also repeat every offline reduction")
    referee = commands.add_parser("review", help="prepare or validate a scientific review")
    referee.add_argument("problem", choices=entries)
    forms = referee.add_mutually_exclusive_group()
    forms.add_argument("--template", type=Path, help="write a blank, revision-specific review")
    forms.add_argument("--check", type=Path, help="validate a proposed review alongside recorded ones")
    build = commands.add_parser("generate", help="write a new HDF5 reference")
    build.add_argument("--output", type=Path, required=True, help="new file, never overwritten")
    build.add_argument(
        "--from-runs", type=Path, help="reuse a full NRG thermodynamics or dynamics sweep"
    )
    test = commands.add_parser("verify", help="verify the reference and check selected solvers")
    test.add_argument("--nrg", action="store_true", help="run the native initializer and nrg from PATH")
    test.add_argument("--from-runs", type=Path, help="reuse saved native spectral runs with --nrg")
    test.add_argument(
        "--triqs", action="store_true", help="check TRIQS archives or local CT-HYB replicas"
    )
    test.add_argument("--cthyb-file", type=Path, help="check independent CT-HYB replicas from this file")
    test.add_argument("--report", type=Path, help="write a new JSON comparison report")
    compare = commands.add_parser("compare", help="check solver output against a verified reference")
    for command in (build, test, compare):
        command.add_argument("problem", choices=entries)
    for command in (build, test):
        command.add_argument(
            "--jobs", type=int, default=1, help="parallel continuum NRG runs (default 1)"
        )
    compare.add_argument(
        "table",
        type=Path,
        help="columns: omega ReG_up ImG_up ReG_down ImG_down (siam-001, holstein-001, pseudogap-001), "
        "omega A_per_spin (pseudogap-001), "
        "omega A [B_spin] or omega eta ReG ImG [ReSigma ImSigma] (rlm-001, siam-003; Sigma only siam-003), "
        "omega A A_dyson ReSigma ImSigma on the real axis (siam-003), "
        "omega X Y (increasing) for Kondo scattering; T X Y (decreasing) for kondo-002/003/004; "
        "omega eta ReG_f ImG_f ReT ImT for kondo-005, "
        "T S_imp Tchi_imp X Y for kondo-003/004, "
        "T S_imp Tchi_imp n_d double [Sz] for siam-004/005/006 (Sz only for 006), "
        "T S_imp Tchi_imp double n_ph charge_displacement for holstein-002, "
        "T S_imp Tchi_imp spin_dot for hund-002, "
        "Gamma_0 T S_imp Tchi_imp for pseudogap-002, "
        "Gamma T_over_Gamma Gamma_chi Gamma_S_over_T for siam-008, "
        "Delta E_doublet_minus_E_singlet for sc-002, "
        "nu ReChi_X ImChi_X (holstein-001), "
        "omega then Re/Im pairs for 00, 01, 10, 11, up then down (hund-001), "
        "omega then Re/Im pairs for 4 x 4 matrices in row-major order: G [Sigma [F]] (soc-001), "
        "T S_imp Tchi_imp (siam-002, kondo-001, pseudogap-001), "
        "pole weight or end followed by T S_imp Tchi_imp Tchi_loc / omega Gamma A / "
        "omega_n ReDelta ImDelta ReG ImG / nu chi_loc (ssh-001; 0 weak first, 1 strong first), "
        "direction t n_up n_down double ReG ImG echo / direction W p (quench-001; 0 forward, 1 reverse; "
        "work tolerance applies to W and log p), "
        "or phi gap RePair ImPair current / phi omega ReG11 ImG11 ... ReG22 ImG22 (sc-001)",
    )
    compare.add_argument("--atol", type=float, default=SOLVER_ATOL, help="absolute tolerance for values")
    for command in (test, compare):
        command.add_argument("--reference", type=Path, help="check an alternate HDF5 reference")
    args = parser.parse_args()
    try:
        if args.command == "release":
            release.freeze(args.version, args.output, args.metadata, args.lock)
            return
        if args.command == "check-release":
            release.check(args.archive, json.loads(args.record.read_text()))
            print(f"Verified {args.archive}")
            return
        if args.command == "site":
            site.build(args.output)
            print(f"Wrote {args.output / 'index.html'}")
            return
        if args.command == "list":
            for directory in entries.values():
                problem = load_problem(directory)
                print(f"{problem.id} r{problem.revision}  {problem.title}")
            return
        if args.command == "audit":
            for directory in entries.values():
                problem = load_problem(directory)
                result = review.assess(problem)
                if args.recompute:
                    method = native_method(problem.model)
                    path = directory / "reference.h5"
                    saved = json.loads((directory / "validation.json").read_text())
                    if method:
                        data, study, _ = method.verify(problem, path)
                        evaluation.check_report(problem.id, saved["study"], study)
                    else:
                        data = verify(problem, path)
                        evaluation.check_report(problem.id, saved["datasets_reproduced"], len(data))
                    if (directory / "cthyb.json").exists():
                        replicas = cthyb.compare(problem, data, directory / "cthyb.json")
                        evaluation.check_report(problem.id, saved["cthyb"], replicas)
                status = "complete" if result["review_complete"] else "pending"
                count = len(result["observables"])
                print(f"{problem.id} r{problem.revision}: {count} observables, review {status}")
            return
        problem = load_problem(entries[args.problem])
        if args.command == "review":
            if args.template:
                review.prepare(problem, args.template)
                print(f"Wrote {args.template}")
            else:
                result = review.assess(problem, args.check)
                for section in review.sections(result):
                    print(f"{section['scope']}: {section['review']}")
            return
        if args.command == "evaluate":
            evaluation.display(review.assess(problem), args.observable, args.json)
            return
        if args.command == "generate":
            if args.output.exists():
                raise FileExistsError(f"{args.output} already exists")
            method = native_method(problem.model)
            if method:
                work = args.from_runs or method.sweep(problem, args.jobs)
                method.generate(problem, args.output, work)
            else:
                if args.from_runs:
                    raise ValueError("generate --from-runs requires an NRG-derived reference")
                generate(problem, args.output)
            print(f"Wrote {args.output}")
        else:
            check(problem, args)
    except (OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(1, f"packe: {error}\n")


if __name__ == "__main__":
    main()
