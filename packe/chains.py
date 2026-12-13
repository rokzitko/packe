"""Single-channel Wilson flows with exact, shell-matched clean-bath traces."""

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation

import numpy as np

from . import continuum, spectra, thermo
from .continuum import TWISTS, Series
from .reference import max_error


def fermions(count):
    """Canonical annihilators; bit i labels spin-orbital i."""
    ops = np.zeros((count, 1 << count, 1 << count))
    for i, op in enumerate(ops):
        mask = 1 << i
        for ket in range(1 << count):
            if ket & mask:
                op[ket ^ mask, ket] = (-1) ** (ket & (mask - 1)).bit_count()
    return ops


def trace(H, sz, T):
    e, U = np.linalg.eigh(H)
    x = (e - e.min()) / T
    w = np.exp(-x)
    p = w / w.sum()
    rho = (U**2) @ p
    return [np.log(w.sum()) + p @ x, rho @ (sz**2), rho @ sz]


def manual(case, z, nmax, theta, exponent=0):
    xi = thermo.hoppings(case.Lambda, z, nmax, exponent=exponent)
    return {
        "theta.dat": f"{theta:.17g}\n",
        "xi.dat": "".join(f"{t:.17g}\n" for t in xi),
        "zeta.dat": "0\n" * len(xi),
    }


CASES = (
    Series("primary", 3, 1000, target_beta=1.6),
    Series("coarser", 2, 1000, target_beta=1.6),
    Series("fewer", 3, 700, target_beta=1.6),
    Series("window", 3, 1000, target_beta=2.0),
)


@dataclass(frozen=True)
class Chain:
    temperature_indices: tuple[int, ...]

    cases = CASES
    symmetry = "QS"
    channels = 1
    exponent = 0
    columns = frozenset(("td", "xi"))

    def tasks(self, primary=False):
        return {
            f"{c.name}/{z}": (c, z) for c in (self.cases[:1] if primary else self.cases) for z in TWISTS
        }

    def length(self, case):
        return case.schedule(self, TWISTS[0])[0][-1]

    def base(self, case, z):
        _, beta = case.schedule(self, z)
        return f"""symtype={self.symmetry}
band=flat
bandrescale=1
discretization=Z
tri=old
Lambda={case.Lambda:.17g}
z={z}
Ninit=0
Nmax={self.length(case)}
keep={case.keep}
keepenergy=-1
safeguard=1e-7
calc0=true
betabar={beta:.17g}
prec_td=17
width_td=26
diag=dsyevd
diagratio=1
diag_mode=serial
data_has_rescaled_energies=false
done=true
dumpflow=1
"""

    def read(self, directory, flow, case, z):
        if (
            flow["symtype"] != self.symmetry
            or flow["channels"] != self.channels
            or flow["Nmax"] != self.length(case)
        ):
            raise ValueError(f"{directory}: wrong symmetry or chain")
        chain = flow["chain"]
        max_error("onsite energies", chain["zeta"], np.zeros((self.channels, self.length(case) + 1)), 0)
        max_error("equivalent bands", chain["xi"], [chain["xi"][0]] * self.channels, 0)
        with (directory / "td").open() as f:
            fields = f.readline().split()[1:]
            table = np.loadtxt(f)
        rows = dict(zip(fields, table.T, strict=True))
        max_error("thermodynamic identity", rows["<E>"] - rows["F"], rows["S"], 1e-12)
        mean = rows["<Sz>"] if self.symmetry == "QSZ" else np.zeros_like(rows["T"])
        td = np.column_stack((rows["T"], rows["S"], rows["<Sz^2>"], mean))
        return {"td": td, "xi": chain["xi"][0]}

    def reduce(self, rows, case, z):
        indices, _ = case.schedule(self, z)
        nmax = self.length(case)
        if (
            rows.keys() != self.columns
            or rows["td"].shape != (nmax + 1, 4)
            or rows["xi"].shape != (nmax + 1,)
        ):
            raise ValueError(f"{case.name}: inconsistent shell tables")
        t, entropy, square, mean = rows["td"].T
        offset = indices[0] - case.k
        grid = 10.0 ** ((offset - np.arange(nmax + 1)) / (2 * case.k))
        continuum.check_temperatures(t, grid)
        xi = thermo.hoppings(case.Lambda, z, nmax, exponent=self.exponent)
        max_error("relative hopping", rows["xi"] / xi, np.ones(nmax + 1), 1e-12)
        seed = self.seed(t[0], case)
        error = max_error("seed", [entropy[0], square[0], mean[0]], seed[:3], 1e-11)
        clean = self.channels * np.array([thermo.host(xi[:n], t[n], paired=True) for n in indices])
        curves = {
            "thermo/S_imp": entropy[indices] - clean[:, 0],
            "thermo/Tchi_imp": (square - mean**2)[indices] - clean[:, 1],
        }
        return curves, {"seed": error}

    def evaluate(self, native):
        curves, checks = {}, {}
        used = set()
        for case in self.cases:
            values, errors = [], []
            for z in TWISTS:
                prefix = f"native/{case.name}/{z}/"
                rows = {k.removeprefix(prefix): v for k, v in native.items() if k.startswith(prefix)}
                reduced, check = self.reduce(rows, case, z)
                used.update(prefix + k for k in rows)
                values.append(reduced)
                errors.append(check)
            curves[case.name] = {k: np.array([v[k] for v in values]) for k in values[0]}
            checks[case.name] = {
                "Lambda": case.Lambda,
                "keep": case.keep,
                "Nmax": int(self.length(case)),
                "target_beta": case.target_beta,
                "max_error": {k: max(e[k] for e in errors) for k in errors[0]},
            }
        if used != native.keys():
            raise ValueError("Unexpected run in archive")
        primary = curves.pop("primary")
        for name in ("narrow", "wide"):
            keys = [k for k in primary if k.startswith(name + "/")]
            if keys:
                curves[name] = {k.split("/", 1)[1]: primary.pop(k) for k in keys}
                for case in self.cases[1:]:
                    for k in keys:
                        del curves[case.name][k]
        values, errors = spectra._sensitivity(curves, primary)
        values["thermo/T"] = 10.0 ** (-0.5 * np.asarray(self.temperature_indices))
        return values, {"series": checks, "twists": TWISTS, "max_estimated_abs_error": errors}

    def unit(self, key):
        if key.endswith("/td"):
            return "D 1 1 1"
        return spectra._unit(key)


def custom(directory, rows, names):
    with (directory / "custom").open() as f:
        next(f)
        fields = next(f).split()[1:]
        table = np.loadtxt(f)
    if fields != ["T", *sorted(names)]:
        raise ValueError(f"{directory}: wrong local observables")
    continuum.check_temperatures(table[:, 0], rows["td"][:, 0])
    return table[:, 1:]


@dataclass(frozen=True)
class Anderson(Chain):
    epsilon_d: str
    U: str
    Gamma: str
    h: str
    columns = Chain.columns | {"local"}

    @classmethod
    def from_parameters(cls, p):
        names = ("epsilon_d", "U", "Gamma", "h")
        if set(p) != {*names, "D", "temperature_indices"} or p["D"] != "1":
            raise ValueError("Expected flat-band SIAM parameters in units of D")
        try:
            eps, U, gamma, h = (Decimal(p[k]) for k in names)
        except InvalidOperation as error:
            raise ValueError("Invalid Anderson parameters") from error
        if not np.isfinite(list(map(float, (eps, U, gamma, h)))).all() or min(U, gamma) <= 0:
            raise ValueError("Expected finite parameters and positive U, Gamma")
        if p["temperature_indices"] != list(map(str, range(1, 13))):
            raise ValueError("Expected twelve temperatures")
        return cls(tuple(range(1, 13)), *(p[k] for k in names))

    @property
    def symmetry(self):
        return "QSZ" if float(self.h) else "QS"

    @property
    def cases(self):
        if self.symmetry == "QS":
            return CASES
        return (
            Series("primary", 3, 1600, target_beta=1.8),
            Series("coarser", 2, 1600, target_beta=1.8),
            Series("fewer", 3, 1200, target_beta=1.8),
            Series("window", 3, 1600, target_beta=2.2),
        )

    @property
    def ops(self):
        return ("n_d", "n_d_ud") + (("n_d_up", "n_d_down") if self.symmetry == "QSZ" else ())

    def inputs(self, case, z):
        field = f"B={-2 * float(self.h):.17g}\n" if float(self.h) else ""
        param = f"""[extra]
eps={self.epsilon_d}
U={self.U}
Gamma={self.Gamma}
{field}
[param]
model=SIAM
variant={"MAGFIELDEPS" if field else "EPS"}
{self.base(case, z)}ops={" ".join(self.ops)}
prec_custom=17
width_custom=26
"""
        return {"param": param}

    def seed_matrix(self):
        up, down, a, b = fermions(4)
        n, m = up.T @ up, down.T @ down
        hop = a.T @ up + b.T @ down
        H = float(self.epsilon_d) * (n + m) + float(self.U) * n @ m - float(self.h) * (n - m)
        H += np.sqrt(2 * float(self.Gamma) / np.pi) * (hop + hop.T)
        return H, (n - m + a.T @ a - b.T @ b).diagonal() / 2, n + m

    def seed(self, T, case):
        H, sz, _ = self.seed_matrix()
        return trace(H, sz, T)

    def read(self, directory, flow, case, z):
        rows = super().read(directory, flow, case, z)
        rows["local"] = custom(directory, rows, self.ops)
        return rows

    def reduce(self, rows, case, z):
        values, errors = super().reduce(rows, case, z)
        if rows["local"].shape != (len(rows["td"]), len(self.ops)):
            raise ValueError("Incomplete local data")
        local = dict(zip(sorted(self.ops), rows["local"].T))
        idx = case.schedule(self, z)[0]
        n, d = local["n_d"], local["n_d_ud"]
        if np.any((d < -1e-12) | (d > n / 2 + 1e-12) | (1 - n + d < -1e-12)):
            raise ValueError("Invalid dot probabilities")
        values.update({"local/n_d": n[idx], "local/double": d[idx]})
        if self.symmetry == "QSZ":
            up, down = local["n_d_up"], local["n_d_down"]
            errors["charge"] = max_error("charge", up + down, n, 1e-11)
            values["local/Sz"] = (up[idx] - down[idx]) / 2
        return values, errors


@dataclass(frozen=True)
class Exchange(Chain):
    spin: str
    J: str
    T: str
    spectral_grid: tuple[str, ...]
    columns = Chain.columns | {"electron", "vertex", "gt_electron", "gt_vertex"}

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "channels": "1", "h": "0", "potential": "0", "J": "0.4", "T": "1e-7"}
        if set(p) != fixed.keys() | {"spin", "temperature_indices", "spectral_grid"} or any(
            p[k] != v for k, v in fixed.items()
        ):
            raise ValueError("Expected the one-channel antiferromagnetic exchange study")
        grid = np.asarray(p["spectral_grid"], float)
        if (
            p["spin"] not in ("1/2", "1")
            or p["temperature_indices"] != list(map(str, range(1, 19)))
            or grid.ndim != 1
            or not grid.size
            or not np.all(np.diff(grid) > 0)
            or not 1e-6 <= grid[0] <= grid[-1] <= 0.2
        ):
            raise ValueError("Invalid spin or Kondo grid")
        return cls(tuple(range(1, 19)), p["spin"], p["J"], p["T"], tuple(p["spectral_grid"]))

    @property
    def S(self):
        return 0.5 if self.spin == "1/2" else 1.0

    def inputs(self, case, z):
        _, beta = case.schedule(self, z)
        param = f"""[extra]
spin={self.spin}
Jkondo={self.J}
B=0

[param]
model=KONDO
{self.base(case, z)}ops=A_f O_f
specgt=A_f-A_f O_f-O_f
gtp={1 / beta:.17g}
specd=A_f-A_f O_f-O_f
T={self.T}
fdm=true
prec_xy=17
bins={spectra.BINS}
savebins=true
broaden=false
"""
        return {
            "param": param,
            "modeloperators.m": """mtDoubletOp["O_f", {exchangeCreationUp[MAKESPINKET, {1}, f[0]],
                      exchangeCreationDown[MAKESPINKET, {1}, f[0]]}];
""",
        }

    def read(self, directory, flow, case, z):
        rows = super().read(directory, flow, case, z)
        for name, op in (("electron", "A_f"), ("vertex", "O_f")):
            rows[name] = spectra._bins(directory / f"spec_FDM_dens_{op}-{op}.bin")
            rows[f"gt_{name}"] = np.loadtxt(directory / f"gt_GT_dens_{op}-{op}.dat")[::-1]
        return rows

    def operators(self):
        up, down = fermions(2)
        m = np.arange(-self.S, self.S + 1)
        plus = np.diag(np.sqrt((self.S - m[:-1]) * (self.S + 1 + m[:-1])), -1)
        transverse = np.kron(plus, down.T @ up)
        sz = (up.T @ up - down.T @ down) / 2
        H = float(self.J) * (np.kron(np.diag(m), sz) + (transverse + transverse.T) / 2)
        electron = np.kron(np.eye(len(m)), up.T)
        return H, np.repeat(m, 4) + np.tile(sz.diagonal(), len(m)), electron

    def seed(self, T, case):
        H, sz, _ = self.operators()
        return trace(H, sz, T)

    def reduce(self, rows, case, z):
        curves, errors = super().reduce(rows, case, z)
        t = rows["td"][:, 0]
        indices = case.schedule(self, z)[0]
        H, _, electron = self.operators()
        e, U = np.linalg.eigh(H)
        x = (e - e.min()) / t[0]
        factor = 1 / (t[0] * np.exp(-x).sum() * (np.exp(x[:, None]) + np.exp(x)))
        omega = np.asarray(self.spectral_grid, float)
        for key, name, op, scale in (
            ("X", "electron", electron, 2),
            ("Y", "vertex", H @ electron - electron @ H, np.pi**2 / 2),
        ):
            gt = rows[f"gt_{name}"]
            continuum.check_temperatures(gt[:, 0], t)
            expected = np.sum(factor * (U.T @ op @ U) ** 2)
            # O_f in nrginit++ is [S.s, f^dagger], without the J in T_imp.
            prefactor = 1 if name == "electron" else float(self.J) ** 2
            errors[name] = max_error(f"seed {name}", gt[0, 1] * prefactor, expected, 1e-12)
            if gt.shape != (len(t), 2) or np.any(gt[:, 1] < 0):
                raise ValueError(f"Bad thermal integral: {key}")
            curves[f"transport/{key}"] = scale * prefactor * gt[indices, 1]
            bins = rows[name]
            if bins.shape != (2, len(spectra.ENERGY)):
                raise ValueError("Invalid FDM bins")
            for label, alpha in (("", 0.2), ("narrow/", 0.14), ("wide/", 0.28)):
                matrix = spectra.kernel(omega, spectra.ENERGY, alpha)
                curves[f"{label}spectral/{key}"] = scale * prefactor * (matrix @ bins.mean(axis=0))
        errors["electron_sum"] = max_error("FDM sum", rows["electron"].sum(), 1, 1e-10)
        return curves, errors

    def evaluate(self, native):
        values, report = super().evaluate(native)
        values["transport/T"] = values["thermo/T"]
        values["spectral/omega"] = np.asarray(self.spectral_grid, float)
        values["bins/energy_grid"] = spectra.ENERGY
        for k, v in (("S_imp", np.log(2 * self.S)), ("Tchi_imp", (self.S**2 - 0.25) / 3), ("Y", 1.0)):
            values[f"limits/{k}"] = np.float64(v)
        for case in self.cases:
            root = "" if case.name == "primary" else f"convergence/{case.name}/"
            for k, tol in (("S_imp", 0.02), ("Tchi_imp", 0.035)):
                max_error(k, values[root + "thermo/" + k][-1], values["limits/" + k], tol)
            x, y = (values[root + "transport/" + k][-1] for k in ("X", "Y"))
            max_error("unitarity", y, 1, 0.035)
            max_error("electron + vertex", x + y, 1, 0.035)
        report["alpha"] = [0.2, 0.14, 0.28]
        return values, report

    def unit(self, key):
        if key.endswith("/energy_grid"):
            return "D"
        if key.endswith(("/gt_vertex", "/gt_electron")):
            return "D 1/D"
        if key.endswith("/vertex"):
            return "1"
        return super().unit(key)
