"""Complex spin-orbital Green function and self-energy of the TRIQS Dimer_SOC."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product

import numpy as np
from mpmath import mp


@dataclass(frozen=True)
class SpinOrbit:
    epsilon: tuple[str, str]
    mu: str
    t: str
    alpha: str
    E: tuple[str, str]
    t_bath: str
    V: str
    U: str
    U_parallel: str
    beta: str
    n_iw: int

    @classmethod
    def from_parameters(cls, p):
        keys = {"epsilon", "mu", "t", "alpha", "E", "t_bath", "V", "U", "U_parallel", "beta", "n_iw"}
        if set(p) != keys:
            raise ValueError("Unexpected or missing spin-orbit dimer parameters")
        if not all(isinstance(p[k], list) and len(p[k]) == 2 for k in ("epsilon", "E")):
            raise ValueError("Expected two impurity and two bath energies")
        return cls(**dict(p, epsilon=tuple(p["epsilon"]), E=tuple(p["E"]), n_iw=int(p["n_iw"])))

    def __post_init__(self):
        one_body = (*self.epsilon, self.mu, self.t, self.alpha, *self.E, self.t_bath, self.V)
        for x in (*one_body, self.U, self.U_parallel, self.beta):
            if not mp.isfinite(mp.mpf(x)):
                raise ValueError("Spin-orbit dimer parameters must be finite")
        if mp.mpf(self.beta) <= 0 or self.n_iw <= 0:
            raise ValueError("Expected positive beta and n_iw")


def _spin_z(plus, minus):
    """Return a spin-diagonal pair in x quantization to the TRIQS z basis."""
    same = (plus + minus) / 2
    flip = (plus - minus) / 2
    rows = list(zip(same.tolist(), flip.tolist()))
    return [a + b for a, b in rows] + [b + a for a, b in rows]


def _hops(basis, i, j):
    """Nonzero entries of c_i^dagger c_j in a number and parity sector."""
    between = (1 << max(i, j)) - (1 << (min(i, j) + 1))
    for col, state in enumerate(basis):
        if state & (1 << j) and not state & (1 << i):
            yield basis.index(state ^ (1 << i) ^ (1 << j)), col, (-1) ** (state & between).bit_count()


def _interaction(basis, U, parallel):
    # In the x basis X = N_up - N_down swaps + and - on a singly
    # occupied impurity site. Its square preserves (-1)^N_minus.
    H = mp.matrix(len(basis))
    for i, state in enumerate(basis):
        n = (state & 15).bit_count()
        singles = sum(((state >> shift) & 3) in (1, 2) for shift in (0, 2))
        H[i, i] = parallel * n * (n - 1) / 2 + (U - parallel) * (n**2 - singles) / 4
        if singles == 2:
            H[basis.index(state ^ 15), i] = -(U - parallel) / 2
    return H


def _levels(model, impurity, bath, out):
    # Site order d0, d1, b0, b1; adjacent bits are + and - along x.
    sectors = defaultdict(list)
    for state in range(256):
        sectors[state.bit_count(), (-1) ** (state & 0xAA).bit_count()].append(state)
    blocks = {}
    v, U, parallel = map(mp.mpf, (model.V, model.U, model.U_parallel))
    for n, parity in sorted(sectors, key=lambda k: (k[0], -k[1])):
        basis = sectors[n, parity]
        interaction = _interaction(basis, U, parallel)
        H = interaction.copy()
        for s, h in enumerate(impurity):
            for col, state in enumerate(basis):
                for j, e in enumerate((h[0, 0], h[1, 1], bath[0, 0], bath[1, 1])):
                    if state & (1 << (2 * j + s)):
                        H[col, col] += e
            for i, j, t in ((0, 1, h[0, 1]), (2, 3, bath[0, 1]), (0, 2, v), (1, 3, v)):
                for row, col, sign in _hops(basis, 2 * i + s, 2 * j + s):
                    H[row, col] += sign * t
                    H[col, row] += sign * mp.conj(t)
        energy, V = mp.eighe(H)
        blocks[n, parity] = basis, len(out["levels/energy"]), V, interaction
        out["levels/energy"].extend(energy)
        out["levels/N"].extend([n] * len(basis))
        out["levels/parity"].extend([parity] * len(basis))
    return blocks


def _thermal(blocks, beta, impurity, out):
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

    rho = [mp.matrix(2), mp.matrix(2)]
    double = [mp.zero, mp.zero]
    interaction = mp.zero
    for basis, start, V, hint in blocks.values():
        density = V * mp.diag(p[start : start + len(basis)]) * V.H
        interaction += mp.re(mp.fdot(density, hint.T))
        for col, state in enumerate(basis):
            prob = mp.re(density[col, col])
            for i in range(2):
                site = (state >> (2 * i)) & 3
                if site == 3:
                    double[i] += prob
                for s in range(2):
                    if site & (1 << s):
                        rho[s][i, i] += prob
        for s in range(2):
            # rho_01 = <d_1^dagger d_0>.
            for row, col, sign in _hops(basis, 2 + s, s):
                rho[s][0, 1] += sign * density[col, row]
    for r in rho:
        r[1, 0] = mp.conj(r[0, 1])
    out["local/rho"] = _spin_z(*rho)
    out["local/n"] = [rho[0][i, i] + rho[1][i, i] for i in range(2)]
    out["local/Sx"] = [(rho[0][i, i] - rho[1][i, i]) / 2 for i in range(2)]
    out["local/double"] = double
    out["local/interaction"] = interaction
    out["local/particle_current"] = -2 * mp.im(sum(h[0, 1] * r[1, 0] for h, r in zip(impurity, rho)))
    return p


def _transitions(blocks, p, s):
    for (n, parity), (basis, start, V, _) in blocks.items():
        upper = n + 1, parity * (-1) ** s
        if upper not in blocks:
            continue
        target, offset, W, _ = blocks[upper]
        amplitudes = []
        for bit in (s, 2 + s):
            creation = mp.matrix(len(target), len(basis))
            for col, state in enumerate(basis):
                if not state & (1 << bit):
                    row = target.index(state | (1 << bit))
                    creation[row, col] = (-1) ** (state & ((1 << bit) - 1)).bit_count()
            amplitudes.append(W.H * creation * V)
        # One minus electron (or hole) has a real Hamiltonian. For two,
        # the -- block is real and couples to ++ by a single pair transfer.
        # Its amplitudes share one phase, which cancels out of the residue.
        real = s == 1 and (n in (0, 7) or (n, parity) in ((1, -1), (6, 1)))
        for i, j in product(range(len(basis)), range(len(target))):
            a, b = start + i, offset + j
            x, y = (op[j, i] for op in amplitudes)
            cross = mp.conj(x) * y
            if real:
                if abs(mp.im(cross)) > mp.mpf("1e-30"):
                    raise ValueError("Unexpected phase in the minus-channel orbital residue")
                cross = mp.re(cross)
            scale = p[a] + p[b]
            yield (a, b), (scale * abs(x) ** 2, scale * cross, scale * abs(y) ** 2)


def _hermitian(a, b, c):
    return [[a, b], [mp.conj(b), c]]


def _spectrum(blocks, p, s, h, v2, omega, out):
    states, weights = zip(*_transitions(blocks, p, s))
    energy = out["levels/energy"]
    poles = [energy[b] - energy[a] for a, b in states]
    out["spectral/states"].extend(states)
    out["spectral/channel"].extend([(-1) ** s] * len(states))
    out["spectral/omega"].extend(poles)
    out["spectral/weight"].extend(_hermitian(*w) for w in weights)
    a, b, c = zip(*weights)
    moments = []
    for k in range(3):
        power = [x**k for x in poles]
        moments.append(mp.matrix(_hermitian(*(mp.fdot(w, power) for w in (a, b, c)))))
    if mp.mnorm(moments[0] - mp.eye(2), mp.inf) > mp.mpf("1e-30"):
        raise ValueError("Incorrect spectral normalization")
    static = moments[1] - h
    tail = moments[2] - moments[1] ** 2 - v2 * mp.eye(2)
    green = []
    b_star = [mp.conj(x) for x in b]
    for freq in omega:
        r = [1 / mp.mpc(-x, freq) for x in poles]
        g = [mp.fdot(w, r) for w in (a, b, b_star, c)]
        green.append(mp.matrix([g[:2], g[2:]]))
    return static, tail, green


def solve(model, digits):
    """ED at fixed total charge and spin-interchange parity, with no residue cutoff."""
    with mp.workdps(digits):
        e0, e1 = (mp.mpf(e) - mp.mpf(model.mu) for e in model.epsilon)
        t, alpha, t_bath, v, beta = map(
            mp.mpf, (model.t, model.alpha, model.t_bath, model.V, model.beta)
        )
        impurity = [mp.matrix(_hermitian(e0, hop, e1)) for hop in (-t - 2 * mp.j * alpha, -t)]
        bath = mp.matrix(_hermitian(mp.mpf(model.E[0]), -t_bath, mp.mpf(model.E[1])))
        out = {"levels/energy": [], "levels/N": [], "levels/parity": []}
        blocks = _levels(model, impurity, bath, out)
        p = _thermal(blocks, beta, impurity, out)
        indices = list(range(-model.n_iw, model.n_iw))
        out["green/index"] = indices
        out["green/omega"] = [(2 * n + 1) * mp.pi / beta for n in indices]
        omega = out["green/omega"][model.n_iw :]
        for key in ("states", "channel", "omega", "weight"):
            out[f"spectral/{key}"] = []
        static, tail, green = zip(
            *(_spectrum(blocks, p, s, h, v**2, omega, out) for s, h in enumerate(impurity))
        )
        out["self_energy/static"] = _spin_z(*static)
        out["self_energy/moment"] = _spin_z(*tail)
        # The static self-energy is the full Hartree-Fock matrix, including exchange.
        rho = mp.matrix(out["local/rho"])
        expected = mp.matrix(4)
        for i, j in product(range(4), repeat=2):
            if i != j:
                u = mp.mpf(model.U_parallel if i // 2 == j // 2 else model.U)
                expected[i, i] += u * rho[j, j]
                expected[i, j] = -u * rho[i, j]
        if mp.mnorm(expected - mp.matrix(out["self_energy/static"]), mp.inf) > mp.mpf("1e-30"):
            raise ValueError("Incorrect first spectral moment")

        positive = {"green/Delta": [], "green/matrix": [], "self_energy/matrix": []}
        for freq, gp, gm in zip(omega, *green):
            z = mp.j * freq * mp.eye(2)
            delta = v**2 * (z - bath) ** -1
            sigma = [z - delta - h - g**-1 for h, g in zip(impurity, (gp, gm))]
            positive["green/Delta"].append(_spin_z(delta, delta))
            positive["green/matrix"].append(_spin_z(gp, gm))
            positive["self_energy/matrix"].append(_spin_z(*sigma))
        for key, values in positive.items():
            out[key] = [mp.matrix(g).H.tolist() for g in reversed(values)] + values
        # F = Sigma G does not have the same frequency-reflection rule as G.
        out["self_energy/mixed"] = [
            (mp.matrix(s) * mp.matrix(g)).tolist()
            for s, g in zip(out["self_energy/matrix"], out["green/matrix"])
        ]
        return out


def _fock_space(model, phase=0.0):
    """Direct z-basis construction, impurity then bath, in TRIQS order."""
    c = []
    string = np.eye(1)
    for i in range(8):
        c.append(np.kron(string, np.kron([[0, 1], [0, 0]], np.eye(2 ** (7 - i)))))
        string = np.kron(string, np.diag([1, -1]))
    c = np.array(c)
    n = (c**2).sum(axis=1)
    up, down = n[0] + n[1], n[2] + n[3]
    hint = float(model.U) * up * down + float(model.U_parallel) * (n[0] * n[1] + n[2] * n[3])
    eps = np.array(model.epsilon, float) - float(model.mu)
    onsite = np.r_[eps, eps, np.tile(np.array(model.E, float), 2)]
    link = np.zeros((256, 256), complex)
    for i, j in product((0, 2), (1, 3)):
        hop = -1j * float(model.alpha) - (float(model.t) if i + 1 == j else 0)
        link += hop * np.exp(1j * phase) * (c[i].T @ c[j])
    for i in (0, 2):
        link -= float(model.t_bath) * (c[i + 4].T @ c[i + 5])
    for i in range(4):
        link += float(model.V) * (c[i].T @ c[i + 4])
    return np.diag(onsite @ n + hint) + link + link.conj().T, c, n, hint


def diagonalize(model):
    """Independent binary64 Fock-space check using the equation of motion."""
    H, c, n, hint = _fock_space(model)
    e, V = np.linalg.eigh(H)
    # Identify charge and spin-interchange parity after diagonalization.
    # The specified spectrum is nondegenerate. Swapping the two spin
    # groups gives one minus sign per crossing of two occupied modes.
    swap = np.arange(256).reshape(4, 4, 4, 4).transpose(1, 0, 3, 2).ravel()
    u, d, bu, bd = n.reshape(4, 2, 256).sum(axis=1)
    signs = (-1) ** (u * d + bu * bd)
    charge = n.sum(axis=0) @ abs(V) ** 2
    parity = np.sum(V.conj() * signs[:, None] * V[swap], axis=0).real
    if max(abs(charge - charge.round()).max(), abs(abs(parity) - 1).max()) > 1e-12:
        raise ValueError("Unresolved charge or spin-interchange parity")
    order = np.lexsort((e, -parity.round(), charge.round()))
    N = charge.round().astype(int)[order]
    P = parity.round().astype(int)[order]
    e, V = e[order], V[:, order]
    beta = float(model.beta)
    p = np.exp(-beta * (e - e.min()))
    F = e.min() - np.log(p.sum()) / beta
    p /= p.sum()
    E = p @ e
    prob = abs(V) ** 2 @ p
    # Measure the same circulating particle current on the real b1 -> b0 bond.
    link = c[5].T @ c[4] + c[7].T @ c[6]
    current = 2 * float(model.t_bath) * np.imag(np.vdot(V, (link @ V) * p))

    a, b = np.where(N[None, :] - N[:, None] == 1)
    channel = P[a] * P[b]
    idx = np.argsort(-channel, kind="stable")
    a, b, channel = a[idx], b[idx], channel[idx]
    x, scale = e[b] - e[a], p[a] + p[b]
    # q_i = [d_i, H_int]. The density interaction is diagonal in this basis.
    d = (V.conj().T @ c[:4] @ V)[:, a, b]
    q = (V.conj().T @ (c[:4] * (hint - hint[:, None])) @ V)[:, a, b]
    rho = (d * p[b]) @ d.conj().T
    v = (d[:2] + channel * d[2:]) / np.sqrt(2)
    weight = scale[:, None, None] * v.T[:, :, None] * v.T[:, None, :].conj()
    static = (q * scale) @ d.conj().T
    moment = (q * scale) @ q.conj().T - static @ static
    indices = np.arange(-model.n_iw, model.n_iw)
    omega = (2 * indices + 1) * np.pi / beta
    # Project onto c_i^dagger |vacuum> and sum over the actual bath eigenmodes.
    h = c[:, 0, :] @ H @ c[:, 0, :].T
    poles, modes = np.linalg.eigh(h[4:, 4:])
    coupling = h[:4, 4:] @ modes
    delta = (coupling / (1j * omega[:, None, None] - poles)) @ coupling.conj().T
    left, right = np.vstack((d, q)), d.conj().T
    response = np.array([(left * (scale / (1j * w - x))) @ right for w in omega])
    g, mixed = np.split(response, 2, axis=1)
    return {
        "levels/energy": e,
        "levels/N": N,
        "levels/parity": P,
        "thermo/E": E,
        "thermo/F": F,
        "thermo/S": beta * (E - F),
        "thermo/C": beta**2 * (p @ (e - E) ** 2),
        "local/rho": rho,
        "local/n": (n[:2] + n[2:4]) @ prob,
        "local/Sx": rho[:2, 2:].diagonal().real,
        "local/double": (n[:2] * n[2:4]) @ prob,
        "local/interaction": hint @ prob,
        "local/particle_current": current,
        "spectral/states": np.column_stack((a, b)),
        "spectral/channel": channel,
        "spectral/omega": x,
        "spectral/weight": weight,
        "green/index": indices,
        "green/omega": omega,
        "green/Delta": delta,
        "green/matrix": g,
        "self_energy/mixed": mixed,
        "self_energy/matrix": mixed @ np.linalg.inv(g),
        "self_energy/static": static,
        "self_energy/moment": moment,
    }
