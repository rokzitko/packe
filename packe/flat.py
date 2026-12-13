"""Symmetric finite-band resonant level and local spin response."""

import numpy as np
from mpmath import mp


def _edge(gamma):
    # For Gamma/D=0.01 even 80-digit arithmetic rounds 1+offset to 1.
    offset = 2 * mp.exp(-mp.pi / gamma)
    for _ in range(12):
        updated = (2 + offset) * mp.exp(-mp.pi * (1 + offset) / gamma)
        if updated == offset:
            return offset, 1 / (1 + 2 * gamma / (mp.pi * offset * (2 + offset)))
        offset = updated
    raise ValueError("Unresolved flat-band pole")


def _spin(w, T, density):
    """Positive-frequency commutator density of S_z, including both spin projections."""
    # Particle-hole symmetry halves the zero-temperature integral. Combine the
    # two thermal boundary layers analytically before integrating in units of T.
    step = mp.quadgl(lambda x: density(x) * density(w - x), [0, w / 2])

    def correction(y):
        x = T * y
        return density(x) * (density(w + x) - density(w - x)) / (1 + mp.exp(y))

    # The omitted continuum tail is bounded by T exp(-100)/(pi Gamma)^2.
    return step + T * mp.quadgl(correction, [0, 4, 16, 40, 100])


def solve(model, digits):
    with mp.workdps(digits):
        gamma, T = mp.mpf(model.band.Gamma), mp.mpf(model.T)
        w = list(map(mp.mpf, model.spectral_grid))
        eta = [x * mp.mpf(model.eta_over_omega) for x in w]

        def real_part(x):
            return x - 2 * gamma * mp.atanh(x) / mp.pi

        def density(x):
            return gamma / (mp.pi * (real_part(x) ** 2 + gamma**2))

        offset, weight = _edge(gamma)
        return {
            "spectral/omega": w,
            "spectral/G_ret": [1 / (real_part(x) + mp.j * gamma) for x in w],
            "spectral/A": [density(x) for x in w],
            "spin/B": [_spin(x, T, density) for x in w],
            "resolved/eta": eta,
            "resolved/G": [1 / (real_part(x + mp.j * y) + mp.j * gamma) for x, y in zip(w, eta)],
            "poles/offset": offset,
            "poles/residue": weight,
        }


def quadrature(model):
    """Independent bath integral and direct Fermi-difference convolution in binary64."""
    gamma, T = float(model.band.Gamma), float(model.T)
    w = np.array(model.spectral_grid, float)
    nodes, weights = np.polynomial.legendre.leggauss(40)

    def panels(edges):
        half = np.diff(edges)[:, None] / 2
        return (edges[:-1, None] + half * (1 + nodes)).ravel(), (half * weights).ravel()

    # Integrate the bare, uniformly weighted bath on dyadic panels at positive
    # resolution. On the real rim use the analytic principal value.
    edges = np.r_[0, 2.0 ** np.arange(-24, 1)]
    x, dx = panels(np.r_[-edges[:0:-1], edges])
    z = w * (1 + 1j * float(model.eta_over_omega))
    delta = gamma / np.pi * ((1 / (z[:, None] - x)) @ dx)

    def rim(e):
        shift = gamma / np.pi * (np.log1p(e) - np.log1p(-e))
        return 1 / (e - shift + 1j * gamma)

    def spin(omega):
        # Half of the symmetric convolution, from -omega/2 through the Fermi surface.
        cuts = np.r_[T * np.array([4, 16, 50]), gamma * 2.0 ** np.arange(-3, 4)]
        e, de = panels(np.r_[-omega / 2, -cuts[cuts < omega / 2][::-1], 0, cuts[:3]])
        f = np.exp(-np.logaddexp(0, e / T)) - np.exp(-np.logaddexp(0, (e + omega) / T))
        return de @ (f * rim(e).imag * rim(e + omega).imag) / np.pi**2

    return {
        "resolved/G": 1 / (z - delta),
        "spectral/A": -rim(w).imag / np.pi,
        "spin/B": np.array([spin(x) for x in w]),
    }
