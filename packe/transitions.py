"""Singlet and doublet energies of an Anderson impurity in a BCS bath."""

import json
from dataclasses import dataclass

import numpy as np

from . import thermo
from .chains import TWISTS, Chain, Series, fermions, manual
from .reference import max_error


@dataclass(frozen=True)
class Superconductor(Chain):
    gaps: tuple[str, ...]

    symmetry = "SPSU2"
    cases = (Series("primary", 3, 600), Series("coarser", 2, 600), Series("fewer", 3, 400))

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "U": "0.1", "epsilon_d": "-0.05", "Gamma": "0.01", "h": "0"}
        if set(p) != fixed.keys() | {"Delta"} or any(p[k] != v for k, v in fixed.items()):
            raise ValueError("Expected the symmetric SIAM coupled to one BCS band")
        gaps = np.asarray(p["Delta"], float)
        if (
            gaps.ndim != 1
            or len(gaps) < 2
            or not np.all(np.diff(gaps) > 0)
            or not 1e-4 <= gaps[0] < gaps[-1] <= 0.02
        ):
            raise ValueError("Expected increasing gaps in [0.0001, 0.02]")
        return cls((12,), tuple(p["Delta"]))

    def tasks(self, primary=False):
        return {
            f"{path}/{i}": (*args, i)
            for path, args in super().tasks(primary).items()
            for i in range(len(self.gaps))
        }

    def inputs(self, case, z, i):
        nmax = self.length(case)
        inputs = manual(case, z, nmax, 0.02)
        base = (
            self.base(case, z)
            .replace("band=flat", "band=manual")
            .replace("tri=old", "tri=manual_nambu_new")
        )
        base = base.replace("dumpflow=1", "dumpflow=12")
        return {
            **inputs,
            "scdelta.dat": f"{self.gaps[i]}\n" * (nmax + 1),
            "sckappa.dat": inputs["zeta.dat"],
            "param": f"""[extra]
eps=-0.05
U=0.1
Gamma=-1

[param]
model=SIAM
variant=EPS
{base}""",
        }

    def read(self, directory, flow, case, z, i):
        n = self.length(case) + 1
        if flow["symtype"] != self.symmetry or flow["channels"] != 1 or flow["Nmax"] != n - 1:
            raise ValueError(f"{directory}: wrong BCS chain")
        chain = flow["chain"]
        for key in ("delta", "kappa", "zeta"):
            expected = float(self.gaps[i]) if key == "delta" else 0
            max_error(key, chain[key], np.full((1, n), expected), 1e-15)
        records = [json.loads(line) for line in (directory / "flow.jsonl").read_text().splitlines()]
        if [r["N"] for r in records] != list(range(n)) or records[0]["nkept_states"] != 16:
            raise ValueError("Incomplete BCS flow")
        # Energies relative to the shell ground state, in physical units.
        levels = []
        for r in records:
            if r["levels"][0][1] not in ([1], [2]):
                raise ValueError("Unexpected ground multiplet")
            levels.append(
                [min(x[0] for x in r["levels"] if x[1] == [spin]) * r["omega"] for spin in (1, 2)]
            )
        return {"xi": chain["xi"][0], "sectors": levels}

    @staticmethod
    def seed(gap):
        u, d, a, b = fermions(4)
        n, m = u.T @ u, d.T @ d
        mix = np.sqrt(0.02 / np.pi) * (a.T @ u + b.T @ d) + gap * a.T @ b.T
        H = mix + mix.T - 0.05 * (n + m) + 0.1 * n @ m
        # Even and odd ground states of this dimer are a singlet and a doublet.
        e = []
        for parity in (0, 1):
            ids = [i for i in range(16) if i.bit_count() % 2 == parity]
            e.append(np.linalg.eigvalsh(H[np.ix_(ids, ids)])[0])
        return e[1] - e[0]

    def evaluate(self, native):
        grid = np.asarray(self.gaps, float)
        values = {"bath/Delta": grid}
        shifts = {}
        seed = [self.seed(g) for g in grid]
        expected = set()
        max_seed = 0
        endpoints = []
        for case in self.cases:
            n = self.length(case) + 1
            curves = []
            for z in TWISTS:
                twist = []
                xi = thermo.hoppings(case.Lambda, z, n - 1)
                for i in range(len(grid)):
                    root = f"native/{case.name}/{z}/{i}/"
                    expected.update((root + "xi", root + "sectors"))
                    max_error("relative hoppings", native[root + "xi"] / xi, np.ones(n), 1e-13)
                    levels = native[root + "sectors"]
                    if levels.shape != (n, 2) or np.any(levels.min(axis=1) != 0):
                        raise ValueError("Invalid singlet/doublet energies")
                    gap = levels[:, 1] - levels[:, 0]
                    max_seed = max(max_seed, max_error("BCS seed", gap[0], seed[i], 1e-12))
                    twist.append(gap)
                curves.append(twist)
            signed = np.asarray(curves)
            endpoints.extend(signed[:, :, -1])
            q = signed[:, :, -1].mean(axis=0)
            if np.any(np.abs(q) >= grid):
                raise ValueError("Excitation outside superconducting gap")
            if case.name == "primary":
                values["levels/gap"] = q
                shifts["twist"] = np.max(abs(signed[:, :, -1] - q), axis=0)
                shifts["length"] = np.max(np.abs(signed[:, :, -5:] - signed[:, :, -1:]), axis=(0, 2))
                for key in ("twist", "length"):
                    values[f"convergence/{key}/gap"] = shifts[key]
            else:
                values[f"convergence/{case.name}/gap"] = q
                shifts[case.name] = abs(q - values["levels/gap"])
        if native.keys() != expected:
            raise ValueError("Unexpected BCS evidence")
        q = values["levels/gap"]
        u = sum(shifts.values())
        values["uncertainty/levels/gap"] = u
        values["levels/excitation"] = abs(q)
        values["uncertainty/levels/excitation"] = u
        # A change in the sign of the mean can hide opposite ground-state
        # parities across individual twists. Require unanimity at both ends.
        positive = grid[(q > u) & (np.min(endpoints, axis=0) > 0)]
        negative = grid[(q < -u) & (np.max(endpoints, axis=0) < 0)]
        if not (positive.size and negative.size and positive[-1] < negative[0]):
            raise ValueError("No resolved singlet-to-doublet crossing")
        return values, {
            "seed_error": max_seed,
            "crossing_bracket": [positive[-1], negative[0]],
            "max_abs_error": u.max(),
        }

    def unit(self, key):
        return "D"
