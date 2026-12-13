"""Two independently hybridized orbitals coupled by ferromagnetic Hund exchange."""

from dataclasses import dataclass
from functools import cached_property

import numpy as np

from .chains import Chain, Series, custom, fermions, trace
from .reference import max_error


@dataclass(frozen=True)
class Hund(Chain):
    U: str
    J: str
    gamma: tuple[str, str]

    channels = 2
    symmetry = "ISO"
    columns = Chain.columns | {"spin_dot"}
    cases = (
        Series("primary", 2, 1100, target_beta=2.3),
        Series("finer", 3, 1100, target_beta=2.3),
        Series("fewer", 2, 850, target_beta=2.3),
        Series("window", 2, 1100, target_beta=2.0),
    )

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "U": "0.1", "J_H": "0.035", "Gamma": ["0.022", "0.006"]}
        if p != {**fixed, "temperature_indices": list(map(str, range(1, 17)))}:
            raise ValueError("Expected the two-band Hund screening study")
        return cls(tuple(range(1, 17)), p["U"], p["J_H"], tuple(p["Gamma"]))

    def inputs(self, case, z):
        # Both dots are neighbours of site zero, hence the same isospin sign.
        base = self.base(case, z).replace("diag=dsyevd", "diag=dsyevr")
        return {
            "param": f"""[extra]
u={self.U}
j={self.J}
Ga={self.gamma[0]}
Gb={self.gamma[1]}

[param]
model=hund.m
{base}ops=SaSd
prec_custom=17
width_custom=26
""",
            "hund.m": """def2ch[2];
Hloc = u/2 (pow[number[d[]]-1, 2]+pow[number[a[]]-1, 2])-j spinspin[d[],a[]];
H = H0 + Hloc + Sqrt[2 Ga/Pi] hop[f[0],d[]]+ Sqrt[2 Gb/Pi] hop[f[1],a[]];
nnop[d[]] = -1;
""",
        }

    def read(self, directory, flow, case, z):
        rows = super().read(directory, flow, case, z)
        rows["spin_dot"] = custom(directory, rows, ["SaSd"])[:, 0]
        return rows

    @cached_property
    def seed_matrix(self):
        f = fermions(8)
        n = [c.T @ c for c in f]
        H = np.zeros_like(f[0])
        for i, g in zip((0, 2), self.gamma):
            H += float(self.U) / 2 * (n[i] + n[i + 1] - np.eye(len(H))) ** 2
            t = f[i].T @ f[4 + i] + f[i + 1].T @ f[5 + i]
            H += np.sqrt(2 * float(g) / np.pi) * (t + t.T)
        flip = f[0].T @ f[1] @ f[3].T @ f[2]
        dot = (n[0] - n[1]) @ (n[2] - n[3]) / 4 + (flip + flip.T) / 2
        sz = sum(n[i] - n[i + 1] for i in range(0, 8, 2)).diagonal() / 2
        return H - float(self.J) * dot, sz, dot

    def seed(self, T, case):
        H, sz, _ = self.seed_matrix
        return trace(H, sz, T)

    def reduce(self, rows, case, z):
        values, errors = super().reduce(rows, case, z)
        corr = rows["spin_dot"]
        if corr.shape != (len(rows["td"]),) or np.any((corr < -0.75) | (corr > 0.25)):
            raise ValueError("Invalid interorbital spin correlation")
        H, _, dot = self.seed_matrix
        E, U = np.linalg.eigh(H)
        p = np.exp(-(E - E.min()) / rows["td"][0, 0])
        expected = p @ (U.T @ dot @ U).diagonal() / p.sum()
        errors["spin_dot"] = max_error("seed Hund correlation", corr[0], expected, 1e-11)
        values["local/spin_dot"] = corr[case.schedule(self, z)[0]]
        return values, errors
