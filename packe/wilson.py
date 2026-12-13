"""A hard stop after Wilson orbitals f0 and f1, without many-body truncation."""

from dataclasses import dataclass

from mpmath import mp

from . import siam


@dataclass(frozen=True)
class Wilson:
    epsilon_d: str
    U: str
    h: str
    Gamma: str
    Lambda: str
    beta: str
    n_iw: int

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "bath_sites": "2", "z": "1", "discretization": "arithmetic"}
        parameters = ("epsilon_d", "U", "h", "Gamma", "Lambda", "beta")
        if set(p) != fixed.keys() | {*parameters, "n_iw"} or any(p[k] != v for k, v in fixed.items()):
            raise ValueError("Expected the two-site arithmetic Wilson bath")
        if not all(mp.isfinite(mp.mpf(p[k])) for k in parameters):
            raise ValueError("Nonfinite Wilson parameter")
        if float(p["Lambda"]) <= 1 or min(float(p["beta"]), float(p["Gamma"]), int(p["n_iw"])) <= 0:
            raise ValueError("Expected Lambda > 1 and positive Gamma, beta and n_iw")
        return cls(*(p[k] for k in parameters), int(p["n_iw"]))


def solve(model, digits):
    with mp.workdps(digits):
        q = 1 / mp.mpf(model.Lambda)
        t = (1 + q) / (2 * mp.sqrt(1 + q + q**2))
        v = mp.sqrt(mp.mpf(model.Gamma) / mp.pi)
        # Diagonalize the bath exactly, keeping both irrational numbers at
        # working precision. The native check builds the chain directly.
        star = siam.Star(model.epsilon_d, model.U, model.h, (-t, t), (v, v), model.beta, model.n_iw)
        result = siam.solve(star, digits)
        result["bath/hopping"] = [mp.sqrt(2) * v, t]
        result["green/Delta"] = [
            2 * v**2 * mp.j * w / ((mp.j * w) ** 2 - t**2) for w in result["green/omega"]
        ]
        return result
