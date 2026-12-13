"""Generate and verify packe reference entries, or compare a solver's results."""

import argparse
import json
import math
import subprocess
import tempfile
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import continuum, nrg, triqs
from .reference import (
    GRID_ATOL,
    PROBLEMS,
    SOLVER_ATOL,
    Continuum,
    generate,
    load_problem,
    max_error,
    verify,
)


def compare_table(path, data, atol):
    if not math.isfinite(atol) or atol < 0:
        raise ValueError("atol must be finite and nonnegative")
    if "thermo/T" in data:
        T, S, Tchi = np.loadtxt(path, ndmin=2).T
        continuum.check_temperatures(T, data["thermo/T"])
        for key, column in zip(continuum.OBSERVABLES, (S, Tchi)):
            error = max_error(key, column, data[f"thermo/{key}"], atol)
            print(f"{key}: max absolute error = {error:.6g} over {len(T)} temperatures")
        return
    omega, ru, iu, rd, idn = np.loadtxt(path, ndmin=2).T
    # Accept the full mesh or its complete positive half, with no interpolation.
    start = len(data["green/omega"]) // 2 if np.all(omega > 0) else 0
    max_error("omega", omega, data["green/omega"][start:], GRID_ATOL)
    for spin, values in (("up", ru + 1j * iu), ("down", rd + 1j * idn)):
        error = max_error(spin, values, data[f"green/{spin}"][start:], atol)
        print(f"{spin}: max |delta G| = {error:.6g} over {len(omega)} frequencies")


def check(problem, args):
    path = args.reference or problem.directory / "reference.h5"
    if isinstance(problem.model, Continuum):
        if args.command == "verify" and args.triqs:
            raise ValueError(f"{problem.id} has no associated TRIQS archive")
        data, study, info = continuum.verify(problem, path)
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
    if isinstance(problem.model, Continuum):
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
    else:
        check_discrete(problem, args, data, report)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with args.report.open("x", encoding="utf-8") as output:
            json.dump(report, output, indent=2, allow_nan=False)
            output.write("\n")


def check_discrete(problem, args, data, report):
    print(f"{problem.id} r{problem.revision}: reproduced all {len(data)} datasets")
    work = Path("runs") / problem.id
    if args.nrg:
        work.mkdir(parents=True, exist_ok=True)
        directory = Path(tempfile.mkdtemp(prefix="nrg-", dir=work))
        print(f"NRG Ljubljana inputs, logs and outputs: {directory}", flush=True)
        result = nrg.run(problem.model, data, directory)
        report["nrg"] = result
        errors = result["max_abs_error"]
        print(
            f"NRG Ljubljana: {result['states']} states, max |delta E| = {errors['levels/energy']:.6g}, "
            f"max |delta G| = {max(errors['green/up'], errors['green/down']):.6g}"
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
    build = commands.add_parser("generate", help="write a new HDF5 reference using ED or NRG Ljubljana")
    build.add_argument("--output", type=Path, required=True, help="new file, never overwritten")
    build.add_argument("--from-runs", type=Path, help="reuse a complete continuum NRG sweep")
    test = commands.add_parser("verify", help="verify the reference and check selected solvers")
    test.add_argument("--nrg", action="store_true", help="run the native initializer and nrg from PATH")
    test.add_argument("--triqs", action="store_true", help="download and cache pinned TRIQS archives")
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
        help="columns: omega ReG_up ImG_up ReG_down ImG_down (siam-001) or T S_imp Tchi_imp (continuum)",
    )
    compare.add_argument("--atol", type=float, default=SOLVER_ATOL, help="absolute tolerance for values")
    for command in (test, compare):
        command.add_argument("--reference", type=Path, help="check an alternate HDF5 reference")
    args = parser.parse_args()
    try:
        if args.command == "list":
            for directory in entries.values():
                problem = load_problem(directory)
                print(f"{problem.id} r{problem.revision}  {problem.title}")
            return
        problem = load_problem(entries[args.problem])
        if args.command == "generate":
            if args.output.exists():
                raise FileExistsError(f"{args.output} already exists")
            if isinstance(problem.model, Continuum):
                work = args.from_runs or continuum.sweep(problem, args.jobs)
                continuum.generate(problem, args.output, work)
            else:
                if args.from_runs:
                    raise ValueError("--from-runs requires a continuum problem")
                generate(problem, args.output)
            print(f"Wrote {args.output}")
        else:
            check(problem, args)
    except (OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(1, f"packe: {error}\n")


if __name__ == "__main__":
    main()
