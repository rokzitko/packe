"""Independent thermodynamic checks for particle-hole symmetric Wilson chains."""

import math
from collections import defaultdict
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


def kondo_levels(J):
    """Energy, 2 S_tot + 1 and full degeneracy of the spin-1/2 two-channel seed."""
    # The two f0 orbitals contain five singlets, four doublets and one triplet.
    # Couple each to S=1/2 with J/2 [S_tot^2 - S^2 - S_bath^2].
    energy = J * np.array([-1, -3 / 4, 0, 1 / 4, 1 / 2])
    return energy, np.array([2, 1, 2, 3, 4]), [2, 4, 10, 12, 4]


def kondo_seed(J, T):
    """Entropy and <Sz_tot^2> of the 32-state exchange problem."""
    energy, multiplicity, degeneracy = kondo_levels(J)
    x = (energy - energy.min()) / T
    weights = degeneracy * np.exp(-x)
    prob = weights / weights.sum()
    return math.log(weights.sum()) + prob @ x, prob @ ((multiplicity**2 - 1) / 12)


@lru_cache(maxsize=32)
def kondo_extension(J, t, T):
    """Direct Fock-space trace after adding f1 in both channels (512 states)."""
    # Each channel occupies four successive bits: 0 up, 0 down, 1 up, 1 down.
    # Bit 8 is the impurity spin (1 = up), not a fermion.
    blocks = defaultdict(list)
    for state in range(512):
        sz2 = (state & 0x55).bit_count() - (state & 0xAA).bit_count() + 2 * (state >> 8) - 1
        blocks[(state & 15).bit_count(), (state & 240).bit_count(), sz2].append(state)

    energies, variances = [], []
    for (_, _, sz2), basis in blocks.items():
        H = np.zeros((len(basis), len(basis)))
        for col, state in enumerate(basis):
            spin = state >> 8
            for a in (0, 4):
                up, down = (state >> a) & 1, (state >> (a + 1)) & 1
                H[col, col] += J * (2 * spin - 1) * (up - down) / 4
                if spin == 1 and down and not up:  # S^- s_a^+
                    row = basis.index(state ^ (3 << a) ^ 256)
                    H[row, col] = H[col, row] = J / 2
                for b in (a, a + 1):
                    if (state >> b) & 5 == 1:  # f1^dagger f0, one intervening orbital
                        row = basis.index(state ^ (5 << b))
                        sign = 1 - 2 * ((state >> (b + 1)) & 1)
                        H[row, col] = H[col, row] = sign * t
        energies.extend(np.linalg.eigvalsh(H))
        variances.extend([sz2**2 / 4] * len(basis))
    x = (np.array(energies) - min(energies)) / T
    weights = np.exp(-x)
    prob = weights / weights.sum()
    return math.log(weights.sum()) + prob @ x, prob @ variances


@lru_cache(maxsize=24)
def hoppings(Lambda, twist, nmax, *, exponent=0):
    """Z-discretized symmetric power-law band, including the flat case."""
    # The unorthogonalized recurrence loses precision rapidly in the tail.
    # Negative-energy partners have equal weights and alternate in parity.
    # Successive normalizations amplify errors roughly as 1/prod_n xi_n,
    # with xi_n proportional to Lambda^(-n/2). Allow 50 extra digits.
    digits = max(200, 50 + math.ceil(nmax * (nmax + 1) * math.log10(Lambda) / 4))
    with mp.workdps(digits):
        # In the cumulative-weight coordinate x = |epsilon/D|^(1+r) the
        # star weights and representatives are those of a flat band.
        power = 1 + mp.mpf(exponent)
        L, z = mp.mpf(Lambda) ** power, mp.mpf(twist)
        mmax = max(80, 2 * nmax)
        weights = [1 - L**-z] + [(1 - 1 / L) * L ** (1 - z - m) for m in range(1, mmax + 1)]
        energy = [w / mp.log(L) for w in weights]
        energy[0] += 1 - z
        if exponent:
            energy = [x ** (1 / power) for x in energy]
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


def host(xi, T, *, paired=False):
    """Full grand-canonical trace of a free, spin-degenerate chain at zero field."""
    matrix = np.diag(xi, 1)
    if paired:
        # Preserve small energies on long chains. The bipartite hopping block
        # gives +/- singular values, plus an exact zero for odd chain length.
        s = np.linalg.svd((matrix + matrix.T)[::2, 1::2], compute_uv=False)
        x = np.concatenate((s, s, np.zeros(len(matrix) % 2))) / T
    else:
        x = np.abs(np.linalg.eigvalsh(matrix + matrix.T)) / T
    y = np.exp(-x)
    # Each spatial eigenmode contributes two spins with S_z = +/- 1/2.
    return 2 * np.sum(np.log1p(y) + x * y / (1 + y)), 0.5 * np.sum(y / (1 + y) ** 2)
