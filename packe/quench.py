"""Sudden gate quench: exact work statistics and coherent evolution in a two-level bath."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from mpmath import mp

from . import siam

DIRECTIONS = ("forward", "reverse")
LOCAL = ("n_up", "n_down", "double")


@dataclass(frozen=True)
class Gate:
    epsilon_d: tuple[str, str]
    U: str
    h: str
    E: tuple[str, str]
    V: tuple[str, str]
    beta: str
    time_exponents: tuple[int, int]
    points_per_decade: int

    @classmethod
    def from_parameters(cls, p):
        pairs = ("epsilon_d", "E", "V", "time_exponents")
        if set(p) != {*pairs, "U", "h", "beta", "points_per_decade"}:
            raise ValueError("Unexpected or missing gate quench parameters")
        if not all(isinstance(p[key], list) and len(p[key]) == 2 for key in pairs):
            raise ValueError("Expected pairs of gate levels, bath energies, hoppings and time exponents")
        args = {k: tuple(p[k]) for k in pairs}
        args["time_exponents"] = tuple(map(int, p["time_exponents"]))
        return cls(**dict(p, **args, points_per_decade=int(p["points_per_decade"])))

    def __post_init__(self):
        for value in (*self.epsilon_d, self.U, self.h, *self.E, *self.V, self.beta):
            if not mp.isfinite(mp.mpf(value)):
                raise ValueError("Gate quench parameters must be finite")
        if mp.mpf(self.beta) <= 0 or self.points_per_decade <= 0:
            raise ValueError("Expected positive beta and points_per_decade")
        if self.time_exponents[0] >= self.time_exponents[1]:
            raise ValueError("Expected increasing time exponents")


def _endpoint(model, ed, beta):
    h = mp.mpf(model.h)
    bath, hopping = tuple(map(mp.mpf, model.E)), tuple(map(mp.mpf, model.V))
    blocks = siam._diagonalize((ed - h, ed + h), mp.mpf(model.U), bath, hopping)
    energies = [e for _, levels, _ in blocks.values() for e in levels]
    ground = min(energies)
    weights = [mp.exp(-beta * (e - ground)) for e in energies]
    Z = mp.fsum(weights)
    F = ground - mp.log(Z) / beta
    E = mp.fdot(weights, energies) / Z
    return blocks, {
        "levels/energy": energies,
        "thermo/E": E,
        "thermo/F": F,
        "thermo/S": beta * (E - F),
        "thermo/C": beta**2 * mp.fsum(w * (e - E) ** 2 for w, e in zip(weights, energies)) / Z,
    }


def _local(basis, vectors):
    """Local number operators in the post-quench eigenbasis."""
    up = [s & 1 for s in basis]
    down = [(s >> 1) & 1 for s in basis]
    for diagonal in (up, down, [a * b for a, b in zip(up, down)]):
        # A frozen spin has no off-diagonal matrix elements in this sector.
        if len(set(diagonal)) == 1:
            yield diagonal[0] * mp.eye(len(basis))
        else:
            yield vectors.T * mp.diag(diagonal) * vectors


def _direction(initial, final, beta, shift, times):
    before, row = initial
    after, equilibrium = final
    work = defaultdict(mp.mpf)
    omega = [mp.zero]  # The first coefficient holds the infinite-time average.
    coefficients = {name: [mp.zero] for name in LOCAL}
    for sector, (basis, ei, vi) in before.items():
        _, ef, vf = after[sector]
        size = len(basis)
        p = [mp.exp(-beta * (e - row["thermo/F"])) for e in ei]
        overlap = vf.T * vi if shift else mp.eye(size)
        for a, energy in enumerate(ei):
            # A state of definite dot charge q remains an eigenstate,
            # shifted by exactly q times the gate step. This also handles
            # the isolated dot without splitting coincident work lines.
            charges = {(s & 3).bit_count() for k, s in enumerate(basis) if vi[k, a]}
            fixed = shift * charges.pop() if len(charges) == 1 else None
            for b, target in enumerate(ef):
                mass = p[a] * overlap[b, a] ** 2
                if mass:
                    w = fixed if fixed is not None else target - energy
                    work[w] += mass

        rho = overlap * mp.diag(p) * overlap.T
        operators = dict(zip(LOCAL, _local(basis, vf)))
        for b in range(size):
            for c in range(b + 1):
                if b != c and not rho[b, c]:
                    continue
                gap = ef[b] - ef[c]
                if gap:
                    omega.append(gap)
                for name, op in operators.items():
                    # Real symmetric matrices: combine both orders of the pair.
                    weight = (2 if b != c else 1) * rho[b, c] * op[b, c]
                    if gap:
                        coefficients[name].append(weight)
                    else:
                        coefficients[name][0] += weight

    row = {**row, "cosine/omega": omega}
    for name, values in coefficients.items():
        row[f"cosine/{name}"] = values
        row[f"dynamics/{name}"] = []
    for t in times:
        cosines = [mp.cos(w * t) for w in omega]
        for name, values in coefficients.items():
            row[f"dynamics/{name}"].append(mp.fdot(values, cosines))
    row["dynamics/n_d"] = [a + b for a, b in zip(row["dynamics/n_up"], row["dynamics/n_down"])]

    w, mass = zip(*sorted(work.items()))
    delta = equilibrium["thermo/F"] - row["thermo/F"]
    mean = mp.fdot(w, mass)
    charge, double = row["dynamics/n_d"][0], row["dynamics/double"][0]
    checks = {
        "normalization": mp.fsum(mass) - 1,
        "mean work": mean - shift * charge,
        "second moment": mp.fsum(p * e**2 for e, p in work.items()) - shift**2 * (charge + 2 * double),
        "Jarzynski": mp.fsum(p * mp.exp(-beta * (e - delta)) for e, p in work.items()) - 1,
    }
    for name, residual in checks.items():
        if abs(residual) > mp.mpf("1e-30"):
            raise ValueError(f"Gate quench: {name} check failed")
    row["work/omega"] = w
    row["work/weight"] = mass
    row["work/delta_F"] = delta
    row["work/mean"] = mean
    row["work/variance"] = mp.fsum(p * (e - mean) ** 2 for e, p in work.items())
    row["work/dissipated"] = mean - delta
    return row


def solve(model, digits):
    """Sector-resolved ED; the reverse protocol starts in equilibrium at the second gate."""
    with mp.workdps(digits):
        beta = mp.mpf(model.beta)
        ed = list(map(mp.mpf, model.epsilon_d))
        start, stop = model.time_exponents
        n = model.points_per_decade
        times = [mp.zero] + [mp.power(10, mp.mpf(j) / n) for j in range(start * n, stop * n + 1)]
        a, b = (_endpoint(model, e, beta) for e in ed)
        forward = _direction(a, b, beta, ed[1] - ed[0], times)
        reverse = _direction(b, a, beta, ed[0] - ed[1], times)
        w = forward["work/omega"]
        if w != tuple(-x for x in reversed(reverse["work/omega"])):
            raise ValueError("Forward and reverse work lines do not match")
        pf, pr = forward["work/weight"], reverse["work/weight"][::-1]
        for e, p, q in zip(w, pf, pr):
            if abs(mp.log(p / q) - beta * (e - forward["work/delta_F"])) > mp.mpf("1e-30"):
                raise ValueError("Forward and reverse probabilities violate detailed balance")

        out = {k: [forward[k], reverse[k]] for k in forward}
        for i, spin in enumerate(("up", "down")):
            out[f"levels/N_{spin}"] = [s[i] for s, (basis, _, _) in a[0].items() for _ in basis]
        out["dynamics/time"] = times
        amplitudes = [[], []]
        for t in times:
            phase = [mp.expj(-e * t) for e in w]
            amplitudes[0].append(mp.fdot(pf, phase))
            amplitudes[1].append(mp.conj(mp.fdot(pr, phase)))
        out["dynamics/amplitude"] = amplitudes
        out["dynamics/echo"] = [[abs(g) ** 2 for g in row] for row in amplitudes]
        return out


def propagate(model, times):
    """Independent binary64 evolution of all 64 states without sector decomposition."""
    # Group spins, ordering each spin's sites as bath 0, dot, bath 1.
    # Both hoppings are nearest-neighbour, so there is no intervening parity.
    eye = np.eye(2)
    create = np.array([[0, 0], [1, 0]])
    number = create @ create.T
    link = np.kron(create, create.T) + np.kron(create.T, create)
    n = np.kron(eye, np.kron(number, eye))
    e0, e1 = map(float, model.E)
    v0, v1 = map(float, model.V)
    band = e0 * np.kron(number, np.eye(4)) + e1 * np.kron(np.eye(4), number)
    band += v0 * np.kron(link, eye) + v1 * np.kron(eye, link)
    up, down = np.kron(n, np.eye(8)), np.kron(np.eye(8), n)
    double = up * down
    common = np.kron(band, np.eye(8)) + np.kron(np.eye(8), band)
    common += float(model.U) * double - float(model.h) * (up - down)
    ends = [np.linalg.eigh(common + float(e) * (up + down)) for e in model.epsilon_d]
    rows = []
    for (ei, vi), (ef, vf) in (ends, ends[::-1]):
        p = np.exp(-float(model.beta) * (ei - ei.min()))
        p /= p.sum()
        # Columns of psi(t) are the propagated initial eigenstates.
        psi = vf @ (np.exp(-1j * np.outer(times, ef))[:, :, None] * (vf.T @ vi))
        density = abs(psi) ** 2 @ p
        returns = np.einsum("ab,tab->tb", vi, psi)
        amplitude = (np.exp(1j * np.outer(times, ei)) * returns) @ p
        rows.append(
            {
                "dynamics/n_up": density @ up.diagonal(),
                "dynamics/n_down": density @ down.diagonal(),
                "dynamics/n_d": density @ (up + down).diagonal(),
                "dynamics/double": density @ double.diagonal(),
                "dynamics/amplitude": amplitude,
                "dynamics/echo": abs(amplitude) ** 2,
            }
        )
    return {key: np.stack([r[key] for r in rows]) for key in rows[0]}
