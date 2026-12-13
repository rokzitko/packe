"""Independent thermodynamic checks for the symmetric, flat-band Wilson chain."""

import math
from functools import lru_cache

import numpy as np
from mpmath import mp


def dimer(U, gamma, T):
    """Entropy and <Sz_tot^2> of the untruncated d + f0 seed, D = 1."""
    v2 = 2 * gamma / math.pi
    a = U / 4
    r, s = math.sqrt(a * a + v2), math.sqrt(a * a + 4 * v2)
    # Singlets, spin triplet, particle/hole doublets and isospin triplet.
    energy = np.array([a - s, a + s, 0, a - r, a + r, 2 * a])
    x = (energy - energy.min()) / T
    weights = np.array([1, 1, 3, 4, 4, 3]) * np.exp(-x)
    prob = weights / weights.sum()
    return math.log(weights.sum()) + prob @ x, prob @ [0, 0, 2 / 3, 1 / 4, 1 / 4, 0]


@lru_cache(maxsize=24)
def hoppings(Lambda, twist, nmax):
    """Reconstruct the Z-discretized chain from the analytic flat-band star."""
    # The unorthogonalized recurrence loses precision rapidly in the tail.
    # Negative-energy partners have equal weights and alternate in parity.
    with mp.workdps(200):
        L, z = mp.mpf(Lambda), mp.mpf(twist)
        mmax = max(80, 2 * nmax)
        weights = [1 - L**-z] + [(1 - 1 / L) * L ** (1 - z - m) for m in range(1, mmax + 1)]
        energy = [w / mp.log(L) for w in weights]
        energy[0] += 1 - z
        norm = mp.fsum(weights)
        q = [mp.sqrt(w / norm) for w in weights]
        previous = [0] * len(q)
        b = 0
        xi = []
        for _ in range(nmax + 1):
            u = [e * y - b * x for e, y, x in zip(energy, q, previous)]
            b = mp.sqrt(mp.fdot(u, u))
            previous, q = q, [v / b for v in u]
            xi.append(float(b))
        return tuple(xi)


def host(xi, T):
    """Full grand-canonical trace of a free, spin-degenerate chain at zero field."""
    matrix = np.diag(xi, 1)
    x = np.abs(np.linalg.eigvalsh(matrix + matrix.T)) / T
    y = np.exp(-x)
    # Each spatial eigenmode contributes two spins with S_z = +/- 1/2.
    return 2 * np.sum(np.log1p(y) + x * y / (1 + y)), 0.5 * np.sum(y / (1 + y) ** 2)
