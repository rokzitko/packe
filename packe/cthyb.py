"""Independent TRIQS/CT-HYB density-matrix checks of finite-band Anderson impurities."""

import argparse
import json
import platform
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import chains, multiorbital
from .reference import PROBLEMS, load_problem

REPLICAS = 16
SETTINGS = {"n_cycles": 80000, "length_cycle": 30, "n_warmup_cycles": 6000}
MESH = {"n_iw": 2048, "n_tau": 20001}
INDICES = (4, 5)
KEYS = ("local/n_d", "local/double", "local/Sz")
HUND_KEYS = ("local/spin_dot", "diagnostics/spin_anisotropy")
MODELS = (chains.Anderson, multiorbital.Hund)


def columns(model):
    return HUND_KEYS if isinstance(model, multiorbital.Hund) else KEYS


def seeds(j):
    return [100000 * j + 7919 * i + 137 for i in range(REPLICAS)]


def operators(m):
    from triqs.operators import c, c_dag, n

    if isinstance(m, multiorbital.Hund):
        # U/2 (n-1)^2 = -U n/2 + U n_up n_down + U/2.
        bands = {
            f"{a}{spin}": (-float(m.U) / 2, float(g))
            for a, g in enumerate(m.gamma)
            for spin in ("up", "down")
        }
        z0, z1 = ((n(f"{a}up", 0) - n(f"{a}down", 0)) / 2 for a in range(2))
        plus = [c_dag(f"{a}up", 0) * c(f"{a}down", 0) for a in range(2)]
        minus = [c_dag(f"{a}down", 0) * c(f"{a}up", 0) for a in range(2)]
        dot = z0 * z1 + (plus[0] * minus[1] + minus[0] * plus[1]) / 2
        double = sum(n(f"{a}up", 0) * n(f"{a}down", 0) for a in range(2))
        return bands, float(m.U) * double - float(m.J) * dot, (dot, 3 * z0 * z1 - dot)
    bands = {
        spin: (float(m.epsilon_d) - sign * float(m.h), float(m.Gamma))
        for spin, sign in (("up", 1), ("down", -1))
    }
    up, down = n("up", 0), n("down", 0)
    return bands, float(m.U) * up * down, (up + down, up * down, (up - down) / 2)


def sample(problem, j, seed):
    from triqs.atom_diag import trace_rho_op
    from triqs.version import version
    from triqs_cthyb import Solver
    from triqs_cthyb.version import version as cthyb

    bands, interaction, measured = operators(problem.model)
    beta = 10 ** (j / 2)
    solver = Solver(beta=beta, gf_struct=[(label, 1) for label in bands], **MESH)
    z = np.array([complex(x) for x in solver.G0_iw.mesh])
    for label, g in solver.G0_iw:
        eps, gamma = bands[label]
        delta = gamma / np.pi * np.log((z + 1) / (z - 1))
        g.data[:, 0, 0] = 1 / (z - eps - delta)
    solver.solve(
        h_int=interaction,
        random_seed=seed,
        measure_density_matrix=True,
        use_norm_as_weight=True,
        measure_G_tau=False,
        perform_post_proc=False,
        verbosity=0,
        **SETTINGS,
    )
    result = [
        float(trace_rho_op(solver.density_matrix, op, solver.h_loc_diagonalization)) for op in measured
    ]
    return {
        "versions": {"triqs": version, "cthyb": cthyb, "python": platform.python_version()},
        "seed": seed,
        "sign": float(solver.average_sign),
        "values": result,
    }


def generate(problem, jobs):
    def run(pair):
        j, seed = pair
        command = [sys.executable, "-m", "packe.cthyb", problem.id, "--sample", str(j), str(seed)]
        result = subprocess.run(command, check=False, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stdout + result.stderr)
        return json.loads(result.stdout.strip().splitlines()[-1])

    record = {
        "problem_sha256": problem.digest,
        "settings": SETTINGS,
        "mesh": MESH,
        "columns": columns(problem.model),
        "batches": [],
    }
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for j in INDICES:
            samples = list(pool.map(run, [(j, seed) for seed in seeds(j)]))
            for row in samples:
                version = row.pop("versions")
                if record.setdefault("versions", version) != version:
                    raise ValueError("Mixed TRIQS versions")
            record["batches"].append({"index": j, "samples": samples})
            print(f"{problem.id}: {REPLICAS} replicas at T/D=10^(-{j}/2)", flush=True)
    return record


def compare(problem, data, path):
    record = json.loads(path.read_text())
    keys = columns(problem.model)
    if (
        record["problem_sha256"] != problem.digest
        or record["settings"] != SETTINGS
        or record["mesh"] != MESH
        or record["columns"] != list(keys)
        or [b["index"] for b in record["batches"]] != list(INDICES)
        or not all(record["versions"][k] for k in ("triqs", "cthyb", "python"))
    ):
        raise ValueError("CT-HYB model, grid or provenance mismatch")
    checks = []
    for batch in record["batches"]:
        j, rows = batch["index"], batch["samples"]
        values = np.asarray([s["values"] for s in rows], float)
        if (
            [s["seed"] for s in rows] != seeds(j)
            or not all(0.99 < s["sign"] <= 1.00000001 for s in rows)
            or values.shape != (REPLICAS, len(keys))
            or not np.isfinite(values).all()
        ):
            raise ValueError("Invalid CT-HYB replicas")
        if keys == HUND_KEYS:
            dot, anisotropy = values.T
            if np.any((dot < -0.75) | (dot > 0.25) | (anisotropy < -1) | (anisotropy > 0.5)):
                raise ValueError("Invalid CT-HYB spin correlation")
        else:
            n, d, sz = values.T
            if np.any((d < 0) | (1 - n + d < 0) | (n / 2 - d < abs(sz))):
                raise ValueError("Invalid CT-HYB probabilities")
        for key, block in zip(keys, values.T):
            mean, se = block.mean(), block.std(ddof=1) / np.sqrt(REPLICAS)
            if key == "diagnostics/spin_anisotropy" or (
                key == "local/Sz" and not float(problem.model.h)
            ):
                target = u = 0.0
            else:
                target = data[key][j - 1]
                u = data[f"uncertainty/{key}"][j - 1]
            if not 0 < se < 0.01 or abs(mean - target) > 5 * se + u:
                raise ValueError(f"{problem.id} j={j} {key}: CT-HYB {mean} ({se}) vs NRG {target} ({u})")
            checks.append(
                {
                    "T": data["thermo/T"][j - 1],
                    "key": key,
                    "mean": mean,
                    "se": se,
                    "delta": mean - target,
                    "u": u,
                }
            )
    return {
        "sha256": sha256(path.read_bytes()).hexdigest(),
        "versions": record["versions"],
        "replicas": REPLICAS,
        "checks": checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", choices=["siam-004", "siam-005", "siam-006", "hund-002"])
    parser.add_argument("--jobs", type=int, default=1)
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--output", type=Path)
    dest.add_argument("--sample", type=int, nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args()
    problem = load_problem(PROBLEMS / args.problem)
    if not isinstance(problem.model, MODELS):
        raise TypeError("Expected continuum Anderson impurity")
    if args.sample:
        print(json.dumps(sample(problem, *args.sample), allow_nan=False))
    else:
        if args.output.exists():
            raise FileExistsError(args.output)
        result = generate(problem, args.jobs)
        with args.output.open("x") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")


if __name__ == "__main__":
    main()
