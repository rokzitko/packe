"""Symmetric square-root pseudogap: continuum spectral shift and independent star trace."""

import numpy as np
from mpmath import mp


def _bound_state(gamma):
    """Positive pole and its *local* residue, including the hard band edge."""

    # If y = sqrt(pole), solve for s = log((y+1)/(y-1)) away from the branch point.
    def equation(s):
        return mp.coth(s / 2) - gamma / mp.pi * (s - 2 * mp.atan(mp.tanh(s / 2)))

    s = mp.findroot(equation, mp.pi / gamma + mp.pi / 2)
    pole = mp.coth(s / 2) ** 2
    if pole <= 1:
        raise ValueError("Precision insufficient to resolve the band-edge pole")
    residue = 1 / (mp.mpf("0.5") + 2 * gamma / (mp.pi * (pole**2 - 1)))
    return pole, residue


def _ratio(y, gamma):
    """Re G^{-1} / Im G^{-1} on the upper rim, at energy y^2 in (0, 1)."""
    return 1 + y / gamma - 2 / mp.pi * (mp.atanh(y) + mp.atan(y))


def _excess(x, gamma):
    """Excess number of one-spin states in [-x,x] up to the band edge."""
    if x >= 1:
        return -mp.one
    return 2 / mp.pi * mp.atan(_ratio(mp.sqrt(x), gamma))


def _thermodynamics(T, gamma, pole):
    # Integrate the excess count against minus the derivative of each mode
    # function. Use the same quadrature nodes for S (real) and T chi (imaginary).
    def kernel(u):
        f = 1 / (mp.exp(u) + 1)
        return _excess(T * u, gamma) * f * (1 - f) * mp.mpc(2 * u, (1 - 2 * f) / 2)

    def mode(x):
        u = x / T
        p = mp.exp(-u)
        return mp.mpc(2 * (mp.log1p(p) + u * p / (1 + p)), p / (2 * (1 + p) ** 2))

    # The discarded entropy integral beyond u=220 is at most 442 exp(-220).
    end = min(1 / T, 220)
    grid = [0, *[x for x in (1, 8, 32) if x < end], end]
    integral, error = mp.quad(kernel, grid, error=True)
    if error > mp.mpf("1e-30"):
        raise ValueError("Unresolved continuum thermodynamics integral")
    # The count is -1 from the edge to the pole and +1 above it. Each
    # exterior eigenmode counts once here, regardless of its local residue.
    result = integral - mode(1) + 2 * mode(pole)
    return result.real, result.imag


def _check_moments(gamma, pole, residue):
    # x = y^2 cancels the 1/sqrt(x) divergence. Include both signs of energy.
    def integrand(y):
        return 4 / (mp.pi * gamma) * mp.mpc(1, y**4) / (1 + _ratio(y, gamma) ** 2)

    moments = mp.quad(integrand, [0, 1]) + 2 * residue * mp.mpc(1, pole**2)
    if abs(moments - mp.mpc(1, 4 * gamma / (3 * mp.pi))) > mp.mpf("1e-30"):
        raise ValueError("Incorrect zeroth or second local spectral moment")


def solve(model, digits):
    """Finite-band solution in units of the half-bandwidth D."""
    with mp.workdps(digits):
        gamma = mp.mpf(model.Gamma_0)
        pole, residue = _bound_state(gamma)
        _check_moments(gamma, pole, residue)
        temperatures = [mp.power(10, -mp.mpf(j) / 2) for j in model.temperature_indices]
        entropy, tchi = zip(*(_thermodynamics(t, gamma, pole) for t in temperatures))
        x = list(map(mp.mpf, model.spectral_grid))
        retarded = [1 / (gamma * y * (_ratio(y, gamma) + mp.j)) for y in map(mp.sqrt, x)]

        def hybridization(w):
            y = mp.sqrt(mp.j * w)
            delta = 2 * gamma / mp.pi * y * (mp.atanh(1 / y) - mp.atan(1 / y))
            # Particle-hole symmetry makes the real part exactly zero.
            return mp.j * delta.imag

        indices = list(range(-model.n_iw, model.n_iw))
        iw = [(2 * n + 1) * mp.pi / mp.mpf(model.beta) for n in indices]
        delta = [hybridization(w) for w in iw]
        green = [1 / (mp.j * w - d) for w, d in zip(iw, delta)]
        return {
            "thermo/T": temperatures,
            "thermo/S_imp": entropy,
            "thermo/Tchi_imp": tchi,
            "limits/S_imp": mp.log(2),
            "limits/Tchi_imp": mp.mpf(1) / 16,
            "spectral/omega": x,
            "spectral/G_ret": retarded,
            "spectral/A": [-v.imag / mp.pi for v in retarded],
            "spectral/excess": [_excess(e, gamma) for e in x],
            "poles/omega": [-pole, pole],
            "poles/weight": [residue, residue],
            "green/index": indices,
            "green/omega": iw,
            "green/Delta": delta,
            "green/up": green,
            "green/down": green,
        }


def _positive_levels(e, v2):
    """Interlacing roots of a particle-hole symmetric star with baths at +/-e."""
    # In addition to a zero mode, there is one positive root per interval
    # (e_i, e_{i+1}) and one above the last bath energy. Bisect locally to
    # resolve splittings on scales much smaller than the bandwidth.
    lo = e.copy()
    hi = np.append(e[1:], np.sqrt(e[-1] ** 2 + 2 * v2.sum()))
    for _ in range(80):
        mid = (lo + hi) / 2
        active = (mid > lo) & (mid < hi)
        if not active.any():
            return mid
        x = mid[active, None]
        below = (2 * v2 / ((x - e) * (x + e))).sum(axis=1) > 1
        lo[active] = np.where(below, mid[active], lo[active])
        hi[active] = np.where(below, hi[active], mid[active])
    raise ValueError("Star eigenvalues did not converge")


def star(model, order=16):
    """Independent binary64 bath quadrature and one-particle diagonalization."""
    # Gauss-Legendre on dyadic panels in sqrt(e), resolving both the
    # smallest thermal scale and the hard-edge bound state.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    left = np.r_[0, 2.0 ** np.arange(-11, 0)]
    edges = np.r_[left, 1 - left[-2::-1]]
    half = np.diff(edges)[:, None] / 2
    e = (edges[:-1, None] + half * (1 + nodes)) ** 2
    v2 = 2 * float(model.Gamma_0) / np.pi * e * half * weights
    e, v2 = e.ravel(), v2.ravel()
    levels = _positive_levels(e, v2)
    pole = levels[-1]
    residue = 1 / (1 + (v2 / (pole - e) ** 2 + v2 / (pole + e) ** 2).sum())
    T = 10.0 ** (-0.5 * np.asarray(model.temperature_indices))

    def modes(energies):
        x = energies[:, None] / T
        p = np.exp(-x)
        return np.array([2 * (np.log1p(p) + x * p / (1 + p)), p / (2 * (1 + p) ** 2)])

    # Subtract corresponding levels before summing. The extra zero mode
    # contributes ln(4) and 1/8; finite-energy levels come in +/- pairs.
    entropy, tchi = 2 * (modes(levels) - modes(e)).sum(axis=1)
    iw = 1j * np.pi * (2 * np.arange(-model.n_iw, model.n_iw) + 1) / float(model.beta)
    delta = (v2 / (iw[:, None] - e) + v2 / (iw[:, None] + e)).sum(axis=1)
    return {
        "thermo/S_imp": entropy + np.log(4),
        "thermo/Tchi_imp": tchi + 1 / 8,
        "poles/omega": [-pole, pole],
        "poles/weight": [residue, residue],
        "green/Delta": delta,
        "green/up": 1 / (iw - delta),
        "green/down": 1 / (iw - delta),
    }
