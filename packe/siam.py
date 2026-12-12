"""Full diagonalization of a real two-level bath in the original star basis."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product

from mpmath import mp


@dataclass(frozen=True)
class Star:
    # Keep decimal inputs as text until the working precision has been set.
    epsilon_d: str
    U: str
    h: str
    E: tuple[str, str]
    V: tuple[str, str]
    beta: str
    n_iw: int

    def __post_init__(self):
        if len(self.E) != 2 or len(self.V) != 2:
            raise ValueError("Expected two spin-degenerate bath levels")
        for value in (self.epsilon_d, self.U, self.h, *self.E, *self.V, self.beta):
            if not mp.isfinite(mp.mpf(value)):
                raise ValueError("Model parameters must be finite")
        if mp.mpf(self.beta) <= 0 or self.n_iw <= 0:
            raise ValueError("beta and n_iw must be positive")


def _parity(state, orbital):
    """Fermion sign for the occupied orbitals preceding this one."""
    return (-1) ** (state & ((1 << orbital) - 1)).bit_count()


def _diagonalize(eps, interaction, bath, hopping):
    # Bits 0..5: d_up, d_down, b0_up, b0_down, b1_up, b1_down.
    sectors = defaultdict(list)
    for state in range(64):
        sectors[(state & 0b010101).bit_count(), (state & 0b101010).bit_count()].append(state)

    blocks = {}
    for sector, basis in sorted(sectors.items()):
        H = mp.matrix(len(basis))
        for col, state in enumerate(basis):
            n = [(state >> i) & 1 for i in range(6)]
            H[col, col] = eps[0] * n[0] + eps[1] * n[1] + interaction * n[0] * n[1]
            for j, spin in product(range(2), range(2)):
                b = 2 + 2 * j + spin
                H[col, col] += bath[j] * n[b]
                if n[b] and not n[spin]:
                    row = basis.index(state ^ (1 << b) ^ (1 << spin))
                    sign = _parity(state, b) * _parity(state, spin)
                    H[row, col] = H[col, row] = sign * hopping[j]
        energies, vectors = mp.eigsy(H)
        blocks[sector] = basis, energies, vectors
    return blocks


def _transitions(blocks, probabilities, spin):
    """Lehmann poles of d_spin, with both thermal weights included."""
    for sector, (basis, energies, vectors) in blocks.items():
        if sector[spin] == 3:
            continue
        upper = (sector[0] + (spin == 0), sector[1] + (spin == 1))
        target, final, rotated = blocks[upper]
        creation = mp.matrix(len(target), len(basis))
        for i, state in enumerate(basis):
            if not state & (1 << spin):
                creation[target.index(state | (1 << spin)), i] = _parity(state, spin)
        elements = rotated.T * creation * vectors
        # With the other spin empty or full the active spin is quadratic.
        # In a nondegenerate 1 -> 2 particle block, pair j lacks mode 2-j.
        # Adding a fermion cannot remove the already occupied mode i.
        free_pair = (
            sector[spin] == 1 and sector[1 - spin] in (0, 3) and energies[0] < energies[1] < energies[2]
        )
        for i, j in product(range(len(basis)), range(len(target))):
            if free_pair and i + j == 2:
                if abs(elements[j, i]) > mp.mpf("1e-30"):
                    raise ValueError("Nonzero matrix element for a forbidden transition")
                continue
            weight = (probabilities[sector][i] + probabilities[upper][j]) * elements[j, i] ** 2
            yield final[j] - energies[i], weight


def solve(model, digits):
    """Return all 64 levels and grand-canonical observables at `digits` decimal digits."""
    with mp.workdps(digits):
        ed, U, h, beta = map(mp.mpf, (model.epsilon_d, model.U, model.h, model.beta))
        eps = ed - h, ed + h
        hopping = tuple(map(mp.mpf, model.V))
        blocks = _diagonalize(eps, U, tuple(map(mp.mpf, model.E)), hopping)
        levels = [e for _, energies, _ in blocks.values() for e in energies]
        out = {"levels/energy": levels}
        for spin, name in enumerate(("up", "down")):
            out[f"levels/N_{name}"] = [
                sector[spin] for sector, (basis, _, _) in blocks.items() for _ in basis
            ]

        ground = min(levels)
        Z = mp.fsum(mp.exp(-beta * (e - ground)) for e in levels)
        probabilities = {}
        occupancy = [mp.zero, mp.zero]
        double = mp.zero
        for sector, (basis, energies, vectors) in blocks.items():
            p = [mp.exp(-beta * (e - ground)) / Z for e in energies]
            probabilities[sector] = p
            for i, state in enumerate(basis):
                density = mp.fsum(p[j] * vectors[i, j] ** 2 for j in range(len(p)))
                occupancy[0] += density * (state & 1)
                occupancy[1] += density * ((state >> 1) & 1)
                if (state & 3) == 3:
                    double += density

        weights = [p for block in probabilities.values() for p in block]
        E = mp.fdot(levels, weights)
        F = ground - mp.log(Z) / beta
        out["thermo/E"] = E
        out["thermo/F"] = F
        out["thermo/S"] = beta * (E - F)
        out["thermo/C"] = beta**2 * mp.fsum(p * (e - E) ** 2 for p, e in zip(weights, levels))
        out["local/n_up"], out["local/n_down"] = occupancy
        out["local/n_d"] = sum(occupancy)
        out["local/double"] = double

        indices = list(range(-model.n_iw, model.n_iw))
        omega = [(2 * n + 1) * mp.pi / beta for n in indices]
        out.update({"green/index": indices, "green/omega": omega})
        for spin, name in enumerate(("up", "down")):
            poles = list(_transitions(blocks, probabilities, spin))
            out[f"spectral/{name}/omega"] = [x for x, _ in poles]
            out[f"spectral/{name}/weight"] = [w for _, w in poles]
            e, other = eps[spin], occupancy[1 - spin]
            moments = [1, e + U * other, e**2 + U * (2 * e + U) * other + mp.fdot(hopping, hopping)]
            for k, expected in enumerate(moments):
                actual = mp.fsum(w * x**k for x, w in poles)
                if abs(actual - expected) > mp.mpf("1e-30"):
                    raise ValueError(f"{name}: spectral moment {k} failed: {actual} vs {expected}")
            out[f"green/{name}"] = [mp.fsum(w / (mp.j * freq - x) for x, w in poles) for freq in omega]
        return out
