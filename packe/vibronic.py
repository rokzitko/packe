"""Hybridized Anderson–Holstein impurity with explicit oscillator-cutoff variation."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .chains import CASES, Anderson, Chain, Series, custom
from .reference import max_error


@lru_cache(maxsize=2)
def seed_spectrum(cutoff):
    h, sz, number = Anderson((), "-0.05", "0.1", "0.01", "0").seed_matrix()
    b = np.diag(np.sqrt(np.arange(1, cutoff + 1)), 1)
    H = np.kron(h, np.eye(cutoff + 1)) + 0.25 * np.kron(np.eye(16), b.T @ b)
    qx = np.kron(number - np.eye(16), b + b.T)
    H += 0.09 * qx
    e, U = np.linalg.eigh(H)
    sz = np.repeat(sz, cutoff + 1)
    ph = np.tile(np.arange(cutoff + 1), 16)
    double = np.repeat(number.diagonal() == 2, cutoff + 1)
    diagonal = (U**2).T @ np.column_stack((sz**2, sz, ph, double))
    return e - e.min(), np.column_stack((diagonal, (U.T @ qx @ U).diagonal()))


@dataclass(frozen=True)
class Phonon(Chain):
    cases = (*CASES, Series("oscillator", 3, 1000, target_beta=1.6))
    columns = Chain.columns | {"local"}
    ops = ("displq", "n_d", "n_d_ud", "nph")

    @classmethod
    def from_parameters(cls, p):
        fixed = {
            "D": "1",
            "U": "0.1",
            "epsilon_d": "-0.05",
            "Gamma": "0.01",
            "h": "0",
            "omega_0": "0.25",
            "g": "0.09",
            "temperature_indices": list(map(str, range(1, 13))),
        }
        if p != fixed:
            raise ValueError("Expected the hybridized symmetric Anderson–Holstein study")
        return cls(tuple(range(1, 13)))

    @staticmethod
    def cutoff(case):
        return 16 if case.name == "oscillator" else 24

    def inputs(self, case, z):
        return {
            "param": f"""[extra]
eps=-0.05
U=0.1
omega=0.25
g=0.09

[param]
model=vib.m
options=Nph={self.cutoff(case)}
{self.base(case, z)}ops={" ".join(self.ops)}
prec_custom=17
width_custom=26
""",
            "vib.m": """def1ch[1];
nph = ToExpression[optionvalue["Nph"]];
MAKEPHONON = 1;
H = H0 + eps number[d[]] + U hubbard[d[]] + omega phononnumber[nph]
   + g nc[number[d[]]-1, phononx[nph]] + Sqrt[0.02/Pi] hop[f[0],d[]];
""",
        }

    def read(self, directory, flow, case, z):
        rows = super().read(directory, flow, case, z)
        rows["local"] = custom(directory, rows, self.ops)
        return rows

    def seed(self, T, case):
        e, diagonal = seed_spectrum(self.cutoff(case))
        w = np.exp(-e / T)
        p = w / w.sum()
        return [np.log(w.sum()) + (p @ e) / T, *(p @ diagonal)]

    def reduce(self, rows, case, z):
        values, errors = super().reduce(rows, case, z)
        if rows["local"].shape != (len(rows["td"]), 4):
            raise ValueError("Missing oscillator data")
        qx, n, d, ph = rows["local"].T
        errors["half_filling"] = max_error("half filling", n, np.ones_like(n), 1e-10)
        expected = self.seed(rows["td"][0, 0], case)[3:]
        errors["local"] = max_error("phonon seed", [ph[0], d[0], qx[0]], expected, 1e-11)
        if np.any((ph < 0) | (ph > self.cutoff(case)) | (d < 0) | (d > 0.5)):
            raise ValueError("Unphysical phonon or double occupancy")
        for key, v in (("double", d), ("n_ph", ph), ("charge_displacement", qx)):
            values[f"local/{key}"] = v[case.schedule(self, z)[0]]
        return values, errors
