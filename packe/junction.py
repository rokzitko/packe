"""Superconducting atomic limit of a two-terminal Anderson junction."""

from dataclasses import dataclass

import numpy as np
from mpmath import mp


@dataclass(frozen=True)
class Junction:
    epsilon_d: str
    U: str
    Gamma_L: str
    Gamma_R: str
    beta: str
    phase_steps: int
    n_iw: int

    @classmethod
    def from_parameters(cls, p):
        if set(p) != {"epsilon_d", "U", "Gamma_L", "Gamma_R", "beta", "phase_steps", "n_iw"}:
            raise ValueError("Unexpected or missing superconducting junction parameters")
        return cls(**dict(p, phase_steps=int(p["phase_steps"]), n_iw=int(p["n_iw"])))

    def __post_init__(self):
        ed, U, left, right, beta = map(
            mp.mpf, (self.epsilon_d, self.U, self.Gamma_L, self.Gamma_R, self.beta)
        )
        if not all(map(mp.isfinite, (ed, U, left, right, beta))) or min(U, left, right) < 0:
            raise ValueError("Expected finite parameters with nonnegative U and widths")
        if beta <= 0 or self.phase_steps <= 0 or self.n_iw <= 0:
            raise ValueError("beta, phase_steps and n_iw must be positive")


def _phase(model, j, omega):
    ed, U, left, right, beta = map(
        mp.mpf, (model.epsilon_d, model.U, model.Gamma_L, model.Gamma_R, model.beta)
    )
    fraction = mp.mpf(j) / model.phase_steps
    eta = left + right * mp.expjpi(fraction)
    xi = ed + U / 2
    R = mp.sqrt(xi**2 + abs(eta) ** 2)
    # For degenerate even levels use |0>, |up down> in that order.
    u, v = (xi / R, eta / R) if R else (mp.one, mp.zero)
    x = U / 2 - R, U / 2 + R  # singlet energies relative to either doublet member
    energies = [xi - R, ed, ed, xi + R]
    # Work relative to the doublet to preserve equal probabilities at the crossing.
    ground = min(0, x[0])
    weights = [mp.exp(-beta * (e - ground)) for e in (x[0], 0, 0, x[1])]
    Z = mp.fsum(weights)
    prob = [w / Z for w in weights]
    lower, odd, _, upper = prob
    imbalance = lower - upper
    E = mp.fdot(prob, energies)
    F = ed + ground - mp.log(Z) / beta

    # Psi = (d_up, d_down^dagger). Keep both orientations even at x=0:
    # their anomalous weights cancel but the diagonal spectral line survives.
    poles, residues = [], []
    for s, energy, p in ((-1, x[0], lower), (1, x[1], upper)):
        for direction in (1, -1):
            sign = direction * s
            a, b = sign * u, -sign * v
            scale = (p + odd) / 2
            poles.append(direction * energy)
            residues.append([[scale * (1 + a), scale * b], [scale * mp.conj(b), scale * (1 - a)]])

    def green(z, row, col):
        return mp.fsum(w[row][col] / (z - e) for e, w in zip(poles, residues))

    return {
        "phase/phi": mp.pi * fraction,
        "phase/eta": eta,
        "levels/energy": energies,
        "levels/probability": prob,
        "levels/gap": -x[0],
        "thermo/E": E,
        "thermo/F": F,
        "thermo/S": beta * (E - F),
        "thermo/C": beta**2 * mp.fsum(p * (e - E) ** 2 for p, e in zip(prob, energies)),
        "local/n_d": 1 - u * imbalance,
        "local/double": (lower * (1 - u) + upper * (1 + u)) / 2,
        "local/pair": v * imbalance / 2,
        "local/current": 2 * left * mp.im(v) * imbalance,  # 2 dF/dphi
        "spectral/omega": poles,
        "spectral/weight": residues,
        "green/nambu": [[[green(mp.j * w, a, b) for b in range(2)] for a in range(2)] for w in omega],
    }


def solve(model, digits):
    """Analytic parity eigenvalues and Nambu projectors, with a thermal trace over both parities."""
    with mp.workdps(digits):
        indices = list(range(-model.n_iw, model.n_iw))
        omega = [(2 * n + 1) * mp.pi / mp.mpf(model.beta) for n in indices]
        rows = [_phase(model, j, omega) for j in range(model.phase_steps + 1)]
        out = {k: [row[k] for row in rows] for k in rows[0]}
        out.update({"green/index": indices, "green/omega": omega})
        return out


def diagonalize(model):
    """Independent binary64 Fock-space calculation in the basis |0>, |up>, |down>, |up down>."""
    up, down = np.zeros((2, 4, 4))
    up[0, 1] = up[2, 3] = down[0, 2] = 1
    down[1, 3] = -1
    pair = down @ up
    number = up.T @ up + down.T @ down
    double = pair.T @ pair
    atom = float(model.epsilon_d) * number + float(model.U) * double
    beta = float(model.beta)
    omega = (2 * np.arange(-model.n_iw, model.n_iw) + 1) * np.pi / beta
    rows = []
    phases = np.exp(1j * np.linspace(0, np.pi, model.phase_steps + 1))
    phases[-1] = -1  # Avoid splitting a degenerate even sector by sin(float(pi)).
    for phase in phases:
        right = float(model.Gamma_R) * phase
        creation = (float(model.Gamma_L) + right) * pair.T
        H = atom - creation - creation.conj().T
        current = 2j * (right.conjugate() * pair - right * pair.T)
        # Preserve the parity labels at a crossing, where a full eigensolver
        # could mix the two doublet members with the degenerate singlet.
        V = np.eye(4, dtype=complex)
        even = np.ix_([0, 3], [0, 3])
        energies = H.diagonal().real.copy()
        energies[[0, 3]], V[even] = np.linalg.eigh(H[even])
        p = np.exp(-beta * (energies - energies.min()))
        p /= p.sum()
        rho = (V * p) @ V.conj().T
        psi = V.conj().T @ np.stack((up, down.T)) @ V
        # Nonzero <i|Psi|j>: <down|Psi|s> and <s|Psi|up>, for s = -, +.
        i, j = [2, 0, 2, 3], [0, 1, 3, 1]
        elements = psi[:, i, j].T
        poles = energies[j] - energies[i]
        weight = (p[i] + p[j])[:, None, None] * elements[:, :, None] * elements[:, None, :].conj()
        rows.append(
            {
                "levels/energy": energies,
                "levels/probability": p,
                "levels/gap": energies[1] - energies[0],
                "local/n_d": np.trace(rho @ number),
                "local/double": np.trace(rho @ double),
                "local/pair": np.trace(rho @ pair),
                "local/current": np.trace(rho @ current),
                "spectral/omega": poles,
                "spectral/weight": weight,
                "green/nambu": np.einsum("nk,kab->nab", 1 / (1j * omega[:, None] - poles), weight),
            }
        )
    return {k: np.array([row[k] for row in rows]) for k in rows[0]}
