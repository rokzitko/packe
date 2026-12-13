"""Four-state Hubbard atom, including the static connected responses and self-energy."""

from dataclasses import dataclass
from fractions import Fraction

from mpmath import mp


@dataclass(frozen=True)
class Hubbard:
    epsilon_d: str
    U: str
    h: str
    beta: str
    n_iw: int

    @classmethod
    def from_parameters(cls, p):
        if set(p) != {"epsilon_d", "U", "h", "beta", "n_iw"}:
            raise ValueError("Unexpected Hubbard atom parameters")
        for key in ("epsilon_d", "U", "h", "beta"):
            Fraction(p[key])
        if Fraction(p["beta"]) <= 0 or int(p["n_iw"]) <= 0:
            raise ValueError("Expected positive beta and n_iw")
        return cls(**dict(p, n_iw=int(p["n_iw"])))


def solve(model, digits):
    with mp.workdps(digits):

        def exact(x):
            return mp.mpf(x.numerator) / x.denominator

        e, U, h = map(Fraction, (model.epsilon_d, model.U, model.h))
        beta = mp.mpf(model.beta)
        energy = [mp.zero, exact(e - h), exact(e + h), exact(2 * e + U)]
        x = [beta * (v - min(energy)) for v in energy]
        weights = [mp.exp(-v) for v in x]
        Z = mp.fsum(weights)
        p = [v / Z for v in weights]
        n = [p[1] + p[3], p[2] + p[3]]
        E = mp.fdot(p, energy)
        indices = list(range(-model.n_iw, model.n_iw))
        omega = [(2 * j + 1) * mp.pi / beta for j in indices]
        result = {
            "levels/energy": energy,
            "levels/N_up": [0, 1, 0, 1],
            "levels/N_down": [0, 0, 1, 1],
            "levels/probability": p,
            "thermo/E": E,
            "thermo/F": min(energy) - mp.log(Z) / beta,
            "thermo/S": mp.log(Z) + mp.fdot(p, x),
            "thermo/C": beta**2 * mp.fsum(q * (v - E) ** 2 for q, v in zip(p, energy)),
            "local/n_up": n[0],
            "local/n_down": n[1],
            "local/n_d": sum(n),
            "local/double": p[3],
            "local/Sz": (n[0] - n[1]) / 2,
            "spin/chi_static": beta * (p[1] + p[2] - (p[1] - p[2]) ** 2) / 4,
            "charge/chi_static": beta * (p[1] + p[2] + 4 * p[3] - sum(n) ** 2),
            "green/index": indices,
            "green/omega": omega,
        }
        for i, spin in enumerate(("up", "down")):
            low = e + (2 * i - 1) * h
            a, b = exact(low), exact(low + U)
            empty, filled = p[0] + p[1 + i], n[1 - i]
            result[f"spectral/{spin}/omega"] = [a, b]
            result[f"spectral/{spin}/weight"] = [empty, filled]
            z = [mp.j * w for w in omega]
            result[f"green/{spin}"] = [empty / (v - a) + filled / (v - b) for v in z]
            interaction = exact(U)
            result[f"self_energy/{spin}"] = [
                interaction * filled * (v - a) / (v - (a + interaction * empty)) for v in z
            ]
        return result
