"""Spin-degenerate end level on a semi-infinite Su–Schrieffer–Heeger chain."""

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from math import isfinite

import numpy as np
from mpmath import mp

ENDS = ("weak", "strong")
THERMAL = ("S_imp", "Tchi_imp", "Tchi_loc")
LONG_CHAINS = (97, 98)


@dataclass(frozen=True)
class SSH:
    weak: str
    strong: str
    V: str
    temperatures: tuple[str, ...]
    beta: str
    n_iw: int
    spectral_grid: tuple[str, ...]

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "epsilon_d": "0", "U": "0", "h": "0"}
        keys = {"weak", "strong", "V", "temperatures", "beta", "n_iw", "spectral_grid"}
        if set(p) != fixed.keys() | keys or any(p[k] != v for k, v in fixed.items()):
            raise ValueError("Expected the symmetric SSH end level in units of D with U=h=0")
        for key in ("temperatures", "spectral_grid"):
            if not isinstance(p[key], list) or not p[key]:
                raise ValueError(f"Expected a nonempty {key} grid")
        try:
            w, s, v, beta = (Decimal(p[k]) for k in ("weak", "strong", "V", "beta"))
            T = list(map(Decimal, p["temperatures"]))
            x = list(map(Decimal, p["spectral_grid"]))
        except InvalidOperation as error:
            raise ValueError("Invalid SSH parameter") from error
        if not all(map(isfinite, (w, s, v, beta, *T, *x))):
            raise ValueError("Expected finite SSH parameters")
        # Restrict to a gap pair for the weak end and just the zero mode
        # for the strong end, with no exterior poles for either termination.
        if not (0 < w < s and w + s == 1 and v > 0 and v**2 < min(w, s * (s - w))):
            raise ValueError("Expected D=weak+strong=1 and a subcritical end hopping")
        if not all(a > b for a, b in zip(T, [*T[1:], 0])) or not any(t * beta == 1 for t in T):
            raise ValueError("Expected decreasing positive temperatures including 1/beta")
        if int(p["n_iw"]) <= 0 or not all(a < b for a, b in zip([s - w, *x], [*x, 1])):
            raise ValueError("Expected positive n_iw and increasing energies inside the upper band")
        return cls(
            p["weak"],
            p["strong"],
            p["V"],
            tuple(p["temperatures"]),
            p["beta"],
            int(p["n_iw"]),
            tuple(p["spectral_grid"]),
        )

    @property
    def thermal_index(self):
        return next(j for j, t in enumerate(self.temperatures) if Decimal(t) * Decimal(self.beta) == 1)

    def bonds(self, i, length):
        """The length-1 bonds of an open host, starting at the impurity end."""
        pair = (float(self.weak), float(self.strong))
        return [pair[(i + j) % 2] for j in range(length - 1)]


def _surface(z, a, b):
    """End resolvent for bonds a,b,...; upper rim for positive real z."""
    # The product continues as z^2 at infinity and is negative in the gap.
    root = mp.sqrt(z**2 - 1) * mp.sqrt(z**2 - (b - a) ** 2)
    return (z**2 + b**2 - a**2 - root) / (2 * b**2 * z)


def _poles(a, b, v2):
    if a > b:
        return [(mp.zero, 1 / (1 + v2 / (a**2 - b**2)))]
    decay = -a * b / (b**2 - v2)
    energy = mp.sqrt(v2 * (1 - a**2 / (b**2 - v2)))
    weight = (1 - decay**2) * v2 / (2 * energy**2)
    return [(-energy, weight), (energy, weight)]


def _mode(x, T):
    """Entropy and spin variance of a spin-degenerate level."""
    u = x / T
    p = mp.exp(-u)
    return 2 * (mp.log1p(p) + u * p / (1 + p)), p / (2 * (1 + p) ** 2)


def _thermal(T, poles, band):
    # Integrate the displaced state count by parts. A removed host edge
    # state counts as -1, irrespective of its weight at the end site.
    energy, weight = poles[-1]
    entropy, spin = _mode(0, T)
    if energy:
        s, c = _mode(energy, T)
        entropy, spin = 2 * s - entropy, 2 * c - spin
        # Regular part of the local resolvent at the positive bound state.
        # The other pole and both signs of the band enter the finite part.
        regular = weight / (2 * energy) + mp.fsum(
            mass * 2 * energy / (energy**2 - x**2) for x, mass, _, _ in band
        )
        local = weight * regular * mp.tanh(energy / (2 * T))
    else:
        local = mp.zero
    for x, mass, real, shift in band:
        f = 1 / (1 + mp.exp(x / T))
        derivative = -shift * f * (1 - f) / T
        entropy += 2 * x / T * derivative
        spin += (1 - 2 * f) * derivative / 2
        local += mass * real * (1 - 2 * f)
    # Equal-energy terms of the static Kubo response, absent at nonzero nu.
    elastic = len(poles) * weight**2 / (8 * T * mp.cosh(energy / (2 * T)) ** 2)
    return entropy, spin, T * (local + elastic), elastic


def _end(model, a, b, v2, temperatures, iw, nu, panels):
    def green(z):
        return 1 / (z - v2 * _surface(z, a, b))

    poles = _poles(a, b, v2)
    # Trapezoidal quadrature in crystal momentum. Both end terms vanish.
    # Each row holds x, A(x) dx, Re G and (1 - excess count) dx.
    band = []
    for j in range(1, panels):
        k = mp.pi * j / panels
        x = mp.sqrt(a**2 + b**2 - 2 * a * b * mp.cos(k))
        dx = a * b * mp.sin(k) * mp.pi / (x * panels)
        g = green(x)
        band.append((x, -g.imag * dx / mp.pi, g.real, -2 * mp.arg(g) * dx / mp.pi))
    for power, expected in ((0, 1), (2, v2)):
        moment = 2 * mp.fsum(m * x**power for x, m, _, _ in band)
        moment += mp.fsum(m * x**power for x, m in poles)
        if abs(moment - expected) > mp.mpf("1e-30"):
            raise ValueError(f"Unresolved SSH spectral moment {power}")

    thermal = [_thermal(t, poles, band) for t in temperatures]
    index = model.thermal_index
    chi = [thermal[index][2] / temperatures[index]]
    # Fold the particle-hole symmetric bubble onto the positive half-axis.
    # A pole at zero has vanishing tanh factor in this representation.
    measure = [(x, m) for x, m, _, _ in band] + [(x, m) for x, m in poles if x > 0]
    weighted = [(x, m * mp.tanh(x / (2 * temperatures[index]))) for x, m in measure]
    for frequency in nu[1:]:
        chi.append(mp.fsum(m * green(x + mp.j * frequency).real for x, m in weighted))

    grid = list(map(mp.mpf, model.spectral_grid))
    retarded = [green(x) for x in grid]
    delta = [v2 * _surface(mp.j * w, a, b) for w in iw]
    mats = [1 / (mp.j * w - d) for w, d in zip(iw, delta)]
    sign = -1 if a < b else 1
    return poles, {
        "bath/first": a,
        "bath/edge_weight": max(0, 1 - (a / b) ** 2),
        **{f"thermo/{key}": [row[j] for row in thermal] for j, key in enumerate(THERMAL)},
        "limits/S_imp": sign * mp.log(4),
        "limits/Tchi_imp": mp.mpf(sign) / 8,
        "limits/Tchi_loc": mp.zero if a < b else poles[0][1] ** 2 / 8,
        "spectral/Gamma": [-v2 * _surface(x, a, b).imag for x in grid],
        "spectral/G_ret": retarded,
        "spectral/A": [-g.imag / mp.pi for g in retarded],
        "spectral/excess": [1 + 2 * mp.arg(g) / mp.pi for g in retarded],
        "green/Delta": delta,
        "green/up": mats,
        "green/down": mats,
        "spin/chi": chi,
        "spin/elastic": thermal[index][3],
    }


def solve(model, digits):
    """Semi-infinite chains, with the thermodynamic limit taken before T -> 0."""
    with mp.workdps(digits):
        w, s, v, beta = map(mp.mpf, (model.weak, model.strong, model.V, model.beta))
        T = list(map(mp.mpf, model.temperatures))
        fermions = list(range(-model.n_iw, model.n_iw))
        bosons = list(range(model.n_iw))
        iw = [(2 * n + 1) * mp.pi / beta for n in fermions]
        nu = [2 * n * mp.pi / beta for n in bosons]
        ends = [_end(model, a, b, v**2, T, iw, nu, 3 * digits) for a, b in ((w, s), (s, w))]
        poles = [(i, e, m) for i, (lines, _) in enumerate(ends) for e, m in lines]
        return {
            "thermo/T": T,
            "green/index": fermions,
            "green/omega": iw,
            "spin/index": bosons,
            "spin/omega": nu,
            "spectral/omega": list(map(mp.mpf, model.spectral_grid)),
            "poles/termination": [i for i, _, _ in poles],
            "poles/omega": [e for _, e, _ in poles],
            "poles/weight": [m for _, _, m in poles],
            **{key: [row[key] for _, row in ends] for key in ends[0][1]},
        }


def levels(bonds):
    """Open chain: energies and probabilities at the first site, for one spin."""
    h = np.diag(bonds, 1)
    e, u = np.linalg.eigh(h + h.T)
    return e, u[0] ** 2


def response(e, weights, T, frequencies=()):
    """Finite-chain Kubo sum, starting with the isothermal static response."""
    p = np.exp(-abs(e) / T)
    f = np.where(e < 0, 1, p) / (1 + p)
    de = e - e[:, None]
    df = f[:, None] - f
    static = np.broadcast_to(p / (T * (1 + p) ** 2), de.shape).copy()
    np.divide(df, de, out=static, where=de != 0)
    chi = [0.5 * weights @ static @ weights]
    for nu in frequencies:
        chi.append(0.5 * weights @ (df * de / (de**2 + nu**2)) @ weights)
    return np.array(chi)


def open_chain(model, i, length):
    """Independent one-particle ED; end on a strong bond to avoid a remote edge mode."""
    bonds = model.bonds(i, length)
    if not bonds or bonds[-1] != float(model.strong):
        raise ValueError("The distant end must terminate on a strong bond")
    v = float(model.V)
    host, site = levels(bonds)
    e, weights = levels([v, *bonds])
    temperatures = np.array(model.temperatures, float)
    gap = float(model.strong) - float(model.weak)
    inside = abs(e) < gap
    beta = float(model.beta)
    iw = 1j * np.pi * (2 * np.arange(-model.n_iw, model.n_iw) + 1) / beta
    nu = 2 * np.pi * np.arange(1, model.n_iw) / beta

    def modes(energies):
        x = abs(energies[:, None]) / temperatures
        p = np.exp(-x)
        return np.array([2 * (np.log1p(p) + x * p / (1 + p)), p / (2 * (1 + p) ** 2)])

    # Subtract interlacing levels before summing to avoid cancellation
    # between extensive entropies at the highest temperatures.
    full, clean = modes(e), modes(host)
    entropy, spin = (full[:, :-1] - clean).sum(axis=1) + full[:, -1]
    local = [t * response(e, weights, t)[0] for t in temperatures]
    green = (weights / (iw[:, None] - e)).sum(axis=1)
    # Only the subgap diagonal terms survive as discrete elastic weights
    # in the thermodynamic limit. All levels enter the static Kubo sum.
    elastic = beta / 8 * np.sum((weights[inside] / np.cosh(beta * e[inside] / 2)) ** 2)
    return {
        "bath/edge_weight": site[abs(host) < gap].sum(),
        "thermo/S_imp": entropy,
        "thermo/Tchi_imp": spin,
        "thermo/Tchi_loc": np.array(local),
        "poles/omega": e[inside],
        "poles/weight": weights[inside],
        "green/Delta": v**2 * (site / (iw[:, None] - host)).sum(axis=1),
        "green/up": green,
        "green/down": green,
        "spin/chi": response(e, weights, 1 / beta, nu),
        "spin/elastic": elastic,
    }


def diagonalize(model, lengths=LONG_CHAINS):
    rows = [open_chain(model, i, length) for i, length in enumerate(lengths)]
    return {
        key: (np.concatenate if key.startswith("poles/") else np.stack)([r[key] for r in rows])
        for key in rows[0]
    }
