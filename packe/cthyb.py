"""Independent TRIQS/CT-HYB density-matrix checks of the finite-band SIAM."""

import argparse
import json
import platform
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import chains
from .reference import PROBLEMS, load_problem

REPLICAS = 16
SETTINGS = {"n_cycles": 80000, "length_cycle": 30, "n_warmup_cycles": 6000}
MESH = {"n_iw": 2048, "n_tau": 20001}
INDICES = (4, 5)
KEYS = ("local/n_d", "local/double", "local/Sz")


def seeds(j):
    return [100000 * j + 7919 * i + 137 for i in range(REPLICAS)]


def sample(problem, j, seed):
    from triqs.atom_diag import trace_rho_op
    from triqs.operators import n
    from triqs.version import version
    from triqs_cthyb import Solver
    from triqs_cthyb.version import version as cthyb

    m = problem.model
    beta = 10 ** (j / 2)
    solver = Solver(beta=beta, gf_struct=[("up", 1), ("down", 1)], **MESH)
    z = np.array([complex(x) for x in solver.G0_iw.mesh])
    delta = float(m.Gamma) / np.pi * np.log((z + 1) / (z - 1))
    for spin, g in solver.G0_iw:
        eps = float(m.epsilon_d) - (1 if spin == "up" else -1) * float(m.h)
        g.data[:, 0, 0] = 1 / (z - eps - delta)
    up, down = n("up", 0), n("down", 0)
    solver.solve(
        h_int=float(m.U) * up * down,
        random_seed=seed,
        measure_density_matrix=True,
        use_norm_as_weight=True,
        measure_G_tau=False,
        perform_post_proc=False,
        verbosity=0,
        **SETTINGS,
    )
    result = [
        float(trace_rho_op(solver.density_matrix, op, solver.h_loc_diagonalization))
        for op in (up + down, up * down, (up - down) / 2)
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
        "columns": KEYS,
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
    if (
        record["problem_sha256"] != problem.digest
        or record["settings"] != SETTINGS
        or record["mesh"] != MESH
        or record["columns"] != list(KEYS)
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
            or values.shape != (REPLICAS, len(KEYS))
            or not np.isfinite(values).all()
        ):
            raise ValueError("Invalid CT-HYB replicas")
        n, d, sz = values.T
        if np.any((d < 0) | (1 - n + d < 0) | (n / 2 - d < abs(sz))):
            raise ValueError("Invalid CT-HYB probabilities")
        for key, block in zip(KEYS, values.T):
            mean, se = block.mean(), block.std(ddof=1) / np.sqrt(REPLICAS)
            target = data[key][j - 1] if key in data else 0.0
            u = data[f"uncertainty/{key}"][j - 1] if key in data else 0.0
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
    parser.add_argument("problem", choices=["siam-004", "siam-005", "siam-006"])
    parser.add_argument("--jobs", type=int, default=1)
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--output", type=Path)
    dest.add_argument("--sample", type=int, nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args()
    problem = load_problem(PROBLEMS / args.problem)
    if not isinstance(problem.model, chains.Anderson):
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
