"""Spin-resolved star-basis ED of a two-orbital Kanamori impurity."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product

from mpmath import mp


@dataclass(frozen=True)
class Dimer:
    epsilon: tuple[str, str]
    t: str
    U: str
    J: str
    E: tuple[str, str]
    V: tuple[str, str]
    beta: str
    n_iw: int

    @classmethod
    def from_parameters(cls, p):
        if set(p) != {"epsilon", "t", "U", "J", "E", "V", "beta", "n_iw"}:
            raise ValueError("Unexpected or missing Kanamori dimer parameters")
        if not all(isinstance(p[key], list) for key in ("epsilon", "E", "V")):
            raise TypeError("epsilon, E and V must be arrays")
        pairs = {key: tuple(p[key]) for key in ("epsilon", "E", "V")}
        return cls(**dict(p, **pairs, n_iw=int(p["n_iw"])))

    def __post_init__(self):
        if any(len(pair) != 2 for pair in (self.epsilon, self.E, self.V)):
            raise ValueError("Expected two impurity orbitals and two shared bath levels")
        for value in (*self.epsilon, self.t, self.U, self.J, *self.E, *self.V, self.beta):
            if not mp.isfinite(mp.mpf(value)):
                raise ValueError("Model parameters must be finite")
        if mp.mpf(self.beta) <= 0 or self.n_iw <= 0:
            raise ValueError("beta and n_iw must be positive")


def _sign(state, bit):
    return (-1) ** (state & ((1 << bit) - 1)).bit_count()


def _creation(basis, target, bit):
    op = mp.matrix(len(target), len(basis))
    for i, state in enumerate(basis):
        if not state & (1 << bit):
            op[target.index(state | (1 << bit)), i] = _sign(state, bit)
    return op


def _impurity(model):
    """Local Fock basis, in bit order 0 up, 0 down, 1 up, 1 down."""
    up0, down0, up1, down1 = (_creation(range(16), range(16), i) for i in range(4))
    au, ad, bu, bd = (op * op.T for op in (up0, down0, up1, down1))
    n0, n1 = au + ad, bu + bd
    double0, double1 = au * ad, bu * bd
    hop = up0 * up1.T + down0 * down1.T
    flip = up0 * down0.T * down1 * up1.T
    pair = up0 * down0 * down1.T * up1.T
    hop, flip, pair = hop + hop.T, flip + flip.T, pair + pair.T
    dot = (au - ad) * (bu - bd) / 4 + flip / 2
    ops = {
        "n_0": n0,
        "n_1": n1,
        "double_0": double0,
        "double_1": double1,
        "density": n0 * n1,
        "hop": hop,
        "spin_dot": dot,
        "spin2": 3 * (n0 + n1 - 2 * (double0 + double1)) / 4 + 2 * dot,
        "pair_hop": pair,
    }
    e0, e1, t, U, J = map(mp.mpf, (*model.epsilon, model.t, model.U, model.J))
    H = e0 * n0 + e1 * n1 - t * hop + U * (double0 + double1)
    H += (U - 3 * J) * (au * bu + ad * bd) + (U - 2 * J) * (au * bd + ad * bu)
    return H - J * flip + J * pair, ops


def _diagonalize(H, basis, m):
    """Resolve total spin before diagonalizing H, including at accidental degeneracies."""
    # S^2 = m^2 + 1/2 per single occupancy + exchanges of opposite single spins.
    S2 = mp.matrix(len(basis))
    for i, state in enumerate(basis):
        sites = [(state >> bit) & 3 for bit in (0, 2, 4, 6)]
        up = [a for a, s in enumerate(sites) if s == 1]
        down = [a for a, s in enumerate(sites) if s == 2]
        S2[i, i] = m**2 + (len(up) + len(down)) / 2
        for a, b in product(up, down):
            S2[basis.index(state ^ (3 << (2 * a)) ^ (3 << (2 * b))), i] = 1
    ss, rotation = mp.eigsy(S2)
    spins = Counter(int(mp.nint(mp.sqrt(1 + 4 * x) - 1)) for x in ss)
    columns = []
    start = 0
    for two_s, count in spins.items():
        subspace = rotation[:, start : start + count]
        energy, V = mp.eigsy(subspace.T * H * subspace)
        vectors = subspace * V
        columns.extend((e, two_s, vectors[:, j]) for j, e in enumerate(energy))
        start += count
    columns.sort(key=lambda col: col[0])
    energy, two_s, vectors = zip(*columns)
    V = mp.matrix([list(v) for v in vectors]).T
    if mp.mnorm(H * V - V * mp.diag(energy), mp.inf) > mp.mpf("1e-30"):
        raise ValueError("Incorrect spin decomposition of the Hamiltonian")
    return energy, two_s, V


def _levels(model, out):
    impurity, ops = _impurity(model)
    bath, hopping = tuple(map(mp.mpf, model.E)), tuple(map(mp.mpf, model.V))
    sectors = defaultdict(list)
    for state in range(256):
        sectors[(state & 0x55).bit_count(), (state & 0xAA).bit_count()].append(state)

    blocks = {}
    for (u, d), basis in sorted(sectors.items()):
        H = mp.matrix(len(basis))
        for i, state in enumerate(basis):
            for j, other in enumerate(basis):
                if state >> 4 == other >> 4:
                    H[i, j] = impurity[state & 15, other & 15]
            for k, spin in product(range(2), range(2)):
                b = 4 + 2 * k + spin
                if state & (1 << b):
                    H[i, i] += bath[k]
                    for a in (spin, spin + 2):
                        if not state & (1 << a):
                            j = basis.index(state ^ (1 << b) ^ (1 << a))
                            H[i, j] = H[j, i] = _sign(state, b) * _sign(state, a) * hopping[k]
        energies, two_s, V = _diagonalize(H, basis, (u - d) / 2)
        blocks[u, d] = basis, len(out["levels/energy"]), V
        out["levels/energy"].extend(energies)
        out["levels/two_S"].extend(two_s)
        out["levels/N_up"].extend([u] * len(basis))
        out["levels/N_down"].extend([d] * len(basis))
    return blocks, ops


def _thermal(blocks, ops, beta, out):
    levels = out["levels/energy"]
    ground = min(levels)
    weights = [mp.exp(-beta * (e - ground)) for e in levels]
    Z = mp.fsum(weights)
    p = [w / Z for w in weights]
    E = mp.fdot(levels, p)
    F = ground - mp.log(Z) / beta
    out["thermo/E"], out["thermo/F"] = E, F
    out["thermo/S"] = beta * (E - F)
    out["thermo/C"] = beta**2 * mp.fsum(w * (e - E) ** 2 for w, e in zip(p, levels))

    # Trace out the two bath orbitals in the original Fock basis.
    rho = mp.matrix(16)
    for basis, start, V in blocks.values():
        density = V * mp.diag(p[start : start + len(basis)]) * V.T
        for i, state in enumerate(basis):
            for j, other in enumerate(basis):
                if state >> 4 == other >> 4:
                    rho[state & 15, other & 15] += density[i, j]
    for key, op in ops.items():
        out[f"local/{key}"] = mp.fdot(rho, op.T)
    return p


def _transitions(blocks, p, two_s, spin):
    for (u, d), (basis, start, V) in blocks.items():
        if (u, d)[spin] == 4:
            continue
        target, offset, W = blocks[u + (spin == 0), d + (spin == 1)]
        A, B = (W.T * _creation(basis, target, bit) * V for bit in (spin, spin + 2))
        for i, j in product(range(len(basis)), range(len(target))):
            a, b = start + i, offset + j
            x, y = A[j, i], B[j, i]
            if abs(two_s[a] - two_s[b]) != 1:
                if max(abs(x), abs(y)) > mp.mpf("1e-30"):
                    raise ValueError("Spin-forbidden transition has a nonzero matrix element")
                continue
            scale = p[a] + p[b]
            yield (a, b), (scale * x * x, scale * x * y, scale * y * y)


def _matrix(a, b, c):
    return [[a, b], [b, c]]


def _spectrum(model, blocks, p, spin, name, out):
    states, weights = zip(*_transitions(blocks, p, out["levels/two_S"], spin))
    levels = out["levels/energy"]
    poles = [levels[b] - levels[a] for a, b in states]
    out[f"spectral/{name}/states"] = states
    out[f"spectral/{name}/omega"] = poles
    out[f"spectral/{name}/weight"] = [_matrix(*w) for w in weights]

    # The real symmetric one-body density matrix has off-diagonal entry <hop>/4 per spin.
    e0, e1, t, U, J = map(mp.mpf, (*model.epsilon, model.t, model.U, model.J))
    n0, n1 = out["local/n_0"], out["local/n_1"]
    first = (
        e0 + (U * n0 + (2 * U - 5 * J) * n1) / 2,
        -t + (5 * J - U) * out["local/hop"] / 4,
        e1 + (U * n1 + (2 * U - 5 * J) * n0) / 2,
    )
    components = tuple(zip(*weights))
    for w, m0, m1 in zip(components, (1, 0, 1), first):
        if max(abs(mp.fsum(w) - m0), abs(mp.fdot(w, poles) - m1)) > mp.mpf("1e-30"):
            raise ValueError(f"{name}: incorrect matrix spectral moments")

    def green(freq):
        z = mp.j * freq
        resolvent = [1 / (z - x) for x in poles]
        return _matrix(*(mp.fdot(w, resolvent) for w in components))

    positive = [green(w) for w in out["green/omega"][model.n_iw :]]
    negative = [[[mp.conj(x) for x in row] for row in g] for g in reversed(positive)]
    out[f"green/{name}"] = negative + positive


def solve(model, digits):
    """All 256 many-body levels and both spin blocks of the impurity Green function."""
    with mp.workdps(digits):
        out = {"levels/energy": [], "levels/two_S": [], "levels/N_up": [], "levels/N_down": []}
        blocks, ops = _levels(model, out)
        beta = mp.mpf(model.beta)
        p = _thermal(blocks, ops, beta, out)
        indices = list(range(-model.n_iw, model.n_iw))
        out["green/index"] = indices
        out["green/omega"] = [(2 * n + 1) * mp.pi / beta for n in indices]
        for spin, name in enumerate(("up", "down")):
            _spectrum(model, blocks, p, spin, name, out)
        return out
