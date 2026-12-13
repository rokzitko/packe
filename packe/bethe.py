"""Approach to the zero-temperature wide-band Bethe-ansatz limit at U/Gamma=10."""

from dataclasses import dataclass
from decimal import Decimal

import numpy as np
from mpmath import mp

from .chains import Anderson, Chain, Series
from .reference import max_error


def exact(ratio, digits):
    """Dimensionless Gamma*chi_s and Gamma*lim(S_imp/T), symmetric wide band."""
    with mp.workdps(digits):
        x = mp.mpf(ratio) / mp.pi
        # Forward recursion excites the factorially growing complementary solution.
        # Continue ratios of the minimal solution backwards instead.
        ratios = []
        r = 0
        for n in range(3 * digits, 0, -1):
            r = (mp.pi / 2) ** 2 / (2 * n + 1 - r)
            ratios.append(r)
        terms = [mp.one]
        for r in reversed(ratios):
            terms.append(terms[-1] * r * x)
        return mp.fsum(terms) / (2 * mp.pi), 2 * mp.pi * mp.fsum(terms[::2]) / 3


def _check_sensitivity(data, key):
    x = data[key]
    u = data[f"convergence/twist/{key}"] + sum(
        abs(data[f"convergence/{series}/{key}"] - x) for series in ("coarser", "fewer")
    )
    # Generation scales the sum, whereas here we subtract scaled means.
    name = f"uncertainty/{key}"
    max_error(name, data[name], u, 4 * np.spacing(x.max()))


def _check_scaled_curves(data, archive, key):
    # Dividing a host subtraction by T/Gamma amplifies LAPACK roundoff.
    # Check each curve against the native reduction before propagating
    # differences and extrapolating from the archived binary64 values.
    for prefix in (
        "",
        "convergence/coarser/",
        "convergence/fewer/",
        "convergence/twist/",
        "uncertainty/",
    ):
        name = prefix + key
        if name not in archive or archive[name].dtype != np.float64:
            raise ValueError(f"{name}: expected a binary64 curve")
        curve = archive[name][()]
        if prefix != "uncertainty/":
            max_error(name, curve, data[name], 1e-12)
        data[name] = curve
    _check_sensitivity(data, key)


@dataclass(frozen=True)
class Band(Chain):
    gamma: str
    symmetry = "ISO"
    cases = (
        Series("primary", 3, 900, target_beta=1.6),
        Series("coarser", 2, 900, target_beta=1.6),
        Series("fewer", 3, 620, target_beta=1.6),
    )

    def inputs(self, case, z):
        return {
            "param": f"""[extra]
delta=0
U={10 * Decimal(self.gamma)}
Gamma={self.gamma}

[param]
model=SIAM
{self.base(case, z)}"""
        }

    def seed(self, T, case):
        g = Decimal(self.gamma)
        return Anderson((), str(-5 * g), str(10 * g), self.gamma, "0").seed(T, case)


@dataclass(frozen=True)
class WideBand(Chain):
    widths: tuple[str, ...]
    cases = Band.cases

    @classmethod
    def from_parameters(cls, p):
        if p != {
            "D": "1",
            "U_over_Gamma": "10",
            "epsilon_over_U": "-0.5",
            "h": "0",
            "Gamma": ["0.01", "0.001", "0.0001"],
            "temperature_indices_over_Gamma": ["4", "5", "6", "7"],
        }:
            raise ValueError("Expected the symmetric wide-band scaling sequence")
        return cls((4, 5, 6, 7), tuple(p["Gamma"]))

    def system(self, i):
        return Band(tuple(range(1, 12 + 2 * i)), self.widths[i])

    def tasks(self, primary=False):
        return {
            f"{i}/{name}": (*args, i)
            for name, args in super().tasks(primary).items()
            for i in range(len(self.widths))
        }

    def inputs(self, case, z, i):
        return self.system(i).inputs(case, z)

    def read(self, directory, flow, case, z, i):
        return self.system(i).read(directory, flow, case, z)

    def unit(self, key):
        return "D" if key.endswith("/Gamma") else super().unit(key)

    def evaluate(self, native, *, archive=None):
        ratios = 10.0 ** (-0.5 * np.asarray(self.temperature_indices))
        results, reports = [], []
        used = set()
        for i, g in enumerate(self.widths):
            prefix = f"native/{i}/"
            selected = {k: v for k, v in native.items() if k.startswith(prefix)}
            used.update(selected)
            rows = {k.replace(prefix, "native/", 1): v for k, v in selected.items()}
            values, report = self.system(i).evaluate(rows)
            reports.append(report)
            t = values.pop("thermo/T")[-len(ratios) :]
            max_error("T/Gamma", t / float(g), ratios, 1e-16)
            results.append({k: v[-len(t) :] / ratios for k, v in values.items()})
        if native.keys() != used:
            raise ValueError("Unexpected width in the scaling series")
        data = {}
        low, high = (exact(10, d) for d in (40, 80))
        delta = max(float(abs(a - b)) for a, b in zip(low, high))
        if delta > 1e-30 or tuple(map(float, low)) != tuple(map(float, high)):
            raise ValueError("Bethe-ansatz series failed precision check")
        comparison = {}
        for old, new, target in zip(("Tchi_imp", "S_imp"), ("Gamma_chi", "Gamma_S_over_T"), high):
            for key in results[0]:
                if key.endswith("/" + old):
                    data[key.removesuffix(old) + new] = np.stack([r[key] for r in results])
            data[f"bethe/{new}"] = np.float64(target)
            data[f"uncertainty/bethe/{new}"] = np.spacing(float(target)) + 1e-30
            _check_sensitivity(data, f"thermo/{new}")
            if archive is not None:
                _check_scaled_curves(data, archive, f"thermo/{new}")
            x = data[f"thermo/{new}"]
            errors = x[:, -1] / float(target) - 1
            # Adjacent squared temperatures and widths each differ by ten.
            # Use two choices of each fit window to expose cancellation.
            zero = (10 * x[:, 2:] - x[:, 1:-1]) / 9
            limits = (10 * zero[1:] - zero[:-1]) / 9
            estimate = limits[-1, -1]
            u = data[f"uncertainty/thermo/{new}"][-2:, -2:]
            coeff = np.array([1, 10]) / 9
            spread = abs(limits[-1, 0] - estimate) + abs(limits[0, -1] - estimate)
            sensitivity = coeff @ u @ coeff + spread
            data[f"diagnostics/{new}"] = limits
            if (
                abs(errors[-1]) >= 0.01
                or abs(errors[-1]) >= abs(errors[0])
                or abs(estimate - float(target)) > sensitivity
            ):
                raise ValueError(f"{new}: wide-band limit inconsistent with Bethe ansatz")
            comparison[new] = {
                "limit": float(target),
                "cold_relative_deviation": errors.tolist(),
                "extrapolation": estimate,
                "extrapolation_sensitivity": sensitivity,
            }
        data["bath/Gamma"] = np.array(self.widths, float)
        data["thermo/T_over_Gamma"] = ratios
        return data, {"precision_change": delta, "comparison": comparison, "bands": reports}
