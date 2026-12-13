"""Anderson–Holstein atom: displaced oscillator and independent bare-basis ED."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np
from mpmath import mp

# Inclusive bare phonon cutoffs for the independent ED and NRG checks only.
CUTOFFS = (8, 16, 24, 32)


@dataclass(frozen=True)
class Atom:
    epsilon_d: str
    U: str
    omega_0: str
    g: str
    beta: str
    n_iw: int
    max_sideband: int

    @classmethod
    def from_parameters(cls, p):
        if set(p) != {"epsilon_d", "U", "omega_0", "g", "beta", "n_iw", "max_sideband"}:
            raise ValueError("Unexpected or missing Anderson–Holstein parameters")
        return cls(**dict(p, n_iw=int(p["n_iw"]), max_sideband=int(p["max_sideband"])))

    def __post_init__(self):
        for value in (self.epsilon_d, self.U, self.omega_0, self.g, self.beta):
            if not mp.isfinite(mp.mpf(value)):
                raise ValueError("Model parameters must be finite")
        if min(mp.mpf(self.omega_0), mp.mpf(self.beta), self.n_iw) <= 0 or self.max_sideband < 0:
            raise ValueError("Expected positive omega_0, beta and n_iw and nonnegative max_sideband")


def _sidebands(alpha, beta, omega, bose, limit):
    """Thermal Franck–Condon factors for a signed change of oscillator quantum number."""
    # The change is the difference of two independent Poisson variables.
    # Its absolute value is bounded by their sum, of mean mu.
    mu = alpha**2 * (1 + 2 * bose)
    if limit + 2 <= mu:
        raise ValueError("Insufficient sideband range")
    first = mp.exp(-mu) * mu ** (limit + 1) / mp.factorial(limit + 1)
    bound = first / (1 - mu / (limit + 2))
    if max(1, beta / mp.pi) * bound > mp.mpf("1e-38"):
        raise ValueError("Insufficient sideband range for the spectral weight and Green function")
    indices = list(range(-limit, limit + 1))
    arg = 2 * alpha**2 * mp.sqrt(bose * (1 + bose))
    factors = [mp.exp(-mu + k * beta * omega / 2) * mp.besseli(abs(k), arg) for k in indices]
    return indices, factors, bound


def _energies(model, bands):
    # Form differences of exact decimal inputs before rounding. At U = 2 g^2 / omega_0
    # the two ladders of poles coincide, and an individual pole can be exactly zero.
    ed, U, omega, g = map(Fraction, (model.epsilon_d, model.U, model.omega_0, model.g))
    shift = g**2 / omega

    def energy(x):
        return mp.mpf(x.numerator) / x.denominator

    levels = [energy(e) for e in (-shift, ed, ed, 2 * ed + U - shift)]
    poles = [[energy(e + k * omega) for k in bands] for e in (ed + shift, ed + U - shift)]
    return levels, poles


def solve(model, digits):
    """Thermal trace over the infinite oscillator, with a bounded electronic sideband sum."""
    with mp.workdps(digits):
        ed, U, omega, g, beta = map(
            mp.mpf, (model.epsilon_d, model.U, model.omega_0, model.g, model.beta)
        )
        alpha = g / omega
        bose = 1 / mp.expm1(beta * omega)
        bands, factors, bound = _sidebands(alpha, beta, omega, bose, model.max_sideband)
        # Bottoms of the ladders with dot states empty, up, down, double.
        levels, poles = _energies(model, bands)
        ground = min(levels)
        weights = [mp.exp(-beta * (e - ground)) for e in levels]
        Z = mp.fsum(weights)
        p = [w / Z for w in weights]
        empty, single, _, double = p
        n = 2 * (single + double)
        q, q2 = double - empty, double + empty
        X = -2 * alpha * q
        Xq = -2 * alpha * q2
        X2 = 1 + 2 * bose + 4 * alpha**2 * q2
        electronic = mp.fdot(levels, p)
        E = electronic + omega * bose
        F = ground - (mp.log(Z) + mp.log1p(bose)) / beta
        variance = mp.fsum(w * (e - electronic) ** 2 for w, e in zip(p, levels))

        # For either spin, r=0,1 labels the occupation of the opposite spin.
        # Addition and removal sample opposite oscillator sidebands.
        residues = [
            [a * left + b * right for left, right in zip(factors, reversed(factors))]
            for a, b in ((empty, single), (single, double))
        ]
        x, w = poles[0] + poles[1], residues[0] + residues[1]
        first = ed + U * n / 2 + g * X
        second = ed**2 + U * (2 * ed + U) * n / 2 + 2 * ed * g * X + U * g * (Xq + X) + g**2 * X2
        for k, expected in enumerate((1, first, second)):
            moment = mp.fsum(a * e**k for e, a in zip(x, w))
            if abs(moment - expected) > mp.mpf("1e-30"):
                raise ValueError(f"Incorrect electronic spectral moment {k}")
        indices = list(range(-model.n_iw, model.n_iw))
        iw = [(2 * i + 1) * mp.pi / beta for i in indices]
        green = [mp.fsum(a / (mp.j * f - e) for e, a in zip(x, w)) for f in iw]

        # Grand-canonical fluctuations of the conserved charge affect only nu=0.
        bosons = list(range(model.n_iw))
        nu = [2 * i * mp.pi / beta for i in bosons]
        chi = [2 * omega / (v**2 + omega**2) for v in nu]
        chi[0] += 4 * beta * alpha**2 * (q2 - q**2)
        return {
            "levels/energy": levels,
            "levels/probability": p,
            "thermo/E": E,
            "thermo/F": F,
            "thermo/S": beta * (E - F),
            "thermo/C": beta**2 * (variance + omega**2 * bose * (1 + bose)),
            "local/n_d": n,
            "local/double": double,
            "local/n_ph": bose + alpha**2 * q2,
            "local/X": X,
            "local/X2": X2,
            "local/Xq": Xq,
            "spectral/sideband": bands,
            "spectral/factor": factors,
            "spectral/tail_bound": bound,
            "spectral/omega": poles,
            "spectral/weight": residues,
            "green/index": indices,
            "green/omega": iw,
            "green/up": green,
            "green/down": green,
            "phonon/index": bosons,
            "phonon/omega": nu,
            "phonon/chi": chi,
        }


def diagonalize(model, cutoff):
    """Independent thermal Lehmann sums in the bare number basis 0,...,cutoff."""
    ed, U, omega, g, beta = map(float, (model.epsilon_d, model.U, model.omega_0, model.g, model.beta))
    number = np.arange(cutoff + 1)
    lower = np.diag(np.sqrt(number[1:]), 1)
    X = lower + lower.T
    n = np.array([0, 1, 1, 2])
    H = np.array(
        [
            np.diag(ed * charge + U * (charge == 2) + omega * number) + g * (charge - 1) * X
            for charge in n
        ]
    )
    levels, V = np.linalg.eigh(H)
    weights = np.exp(-beta * (levels - levels.min()))
    Z = weights.sum()
    p = weights / Z
    E = (p * levels).sum()
    F = levels.min() - np.log(Z) / beta
    prob = p.sum(axis=1)
    matrix = V.transpose(0, 2, 1) @ X @ V
    diag = matrix.diagonal(axis1=1, axis2=2)
    mean = (p * diag).sum()
    out = {
        "levels/energy": levels[:, 0],
        "levels/probability": prob,
        "thermo/E": E,
        "thermo/F": F,
        "thermo/S": beta * (E - F),
        "thermo/C": beta**2 * (p * (levels - E) ** 2).sum(),
        "local/n_d": prob @ n,
        "local/double": prob[3],
        "local/n_ph": (V**2 * p[:, None, :] * number[None, :, None]).sum(),
        "local/X": mean,
        "local/X2": (p * (matrix**2).sum(axis=2)).sum(),
        "local/Xq": (p * diag).sum(axis=1) @ (n - 1),
    }

    z = 1j * np.pi * (2 * np.arange(-model.n_iw, model.n_iw) + 1) / beta
    for spin, a, b in (("up", [0, 2], [1, 3]), ("down", [0, 1], [2, 3])):
        overlap = V[a].transpose(0, 2, 1) @ V[b]
        poles = levels[b, None, :] - levels[a, :, None]
        residues = (p[a, :, None] + p[b, None, :]) * overlap**2
        out[f"green/{spin}"] = (residues.ravel() / (z[:, None] - poles.ravel())).sum(axis=1)

    # X preserves the dot state. Within each charge ladder its levels are simple.
    i, j = np.triu_indices(cutoff + 1, 1)
    delta = levels[:, j] - levels[:, i]
    w = 2 * (p[:, i] - p[:, j]) * matrix[:, i, j] ** 2 * delta
    nu = 2 * np.pi * np.arange(model.n_iw) / beta
    chi = (w.ravel() / (nu[:, None] ** 2 + delta.ravel() ** 2)).sum(axis=1)
    chi[0] += beta * (p * (diag - mean) ** 2).sum()
    out["phonon/chi"] = chi
    return levels, out
