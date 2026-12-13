"""Two-channel scattering via a singly occupied auxiliary orbital and FDM."""

from dataclasses import dataclass

import numpy as np

from . import continuum, spectra, thermo
from .chains import TWISTS, Chain, Series
from .reference import Dynamics, max_error


@dataclass(frozen=True)
class FDM(Chain):
    band: Dynamics
    symmetry = "ISO"
    channels = 2
    columns = Chain.columns | {"electron", "vertex", "gt_electron", "gt_vertex"}
    cases = (
        Series("primary", 2, 320, target_beta=1.8),
        Series("finer", 3, 320, target_beta=1.8),
        Series("fewer", 2, 230, target_beta=1.8),
    )

    @classmethod
    def from_parameters(cls, p):
        p = p.copy()
        if p.pop("eta_over_omega") != "0.3":
            raise ValueError("Expected eta/omega = 0.3")
        band = Dynamics.from_parameters("kondo-flat-2ch-scattering/v1", p)
        if band.band.temperature_indices != tuple(range(1, 19)) or band.T != "1e-7":
            raise ValueError("Expected the two-channel scattering grid")
        return cls(band.band.temperature_indices, band)

    def inputs(self, case, z):
        _, beta = case.schedule(self, z)
        base = self.base(case, z).replace("diag=dsyevd", "diag=dsyev")
        return {
            "param": f"""[extra]
Jkondo={self.band.band.J}

[param]
model=k.m
{base}ops=A_f O_f
specgt=A_f-A_f O_f-O_f
gtp={1 / beta:.17g}
specd=A_f-A_f O_f-O_f
T={self.band.T}
fdm=true
prec_xy=17
bins={spectra.BINS}
savebins=true
broaden=false
""",
            "k.m": """def2ch[1];
BASISRULE = "projector1[d[]]";
H = H0 + Jkondo (spinspin[f[0],d[]]+spinspin[f[1],d[]]);
""",
            "modeloperators.m": """exchange = spinspin[f[0], d[]];
sign = isospinSign[f[0]];
mtDoubletOp["O_f", {komutator[exchange, creation[f[0], UP]],
                    komutator[exchange, creation[f[0], DO]],
                    sign komutator[exchange, annihilation[f[0], DO]],
                   -sign komutator[exchange, annihilation[f[0], UP]]}];
""",
        }

    def read(self, directory, flow, case, z):
        rows = super().read(directory, flow, case, z)
        for name, op in (("electron", "A_f"), ("vertex", "O_f")):
            rows[name] = spectra._bins(directory / f"spec_FDM_dens_{op}-{op}.bin")
            rows[f"gt_{name}"] = np.loadtxt(directory / f"gt_GT_dens_{op}-{op}.dat")[::-1]
        return rows

    def seed(self, T, case):
        return [*thermo.kondo_seed(float(self.band.band.J), T), 0.0]

    def reduce(self, rows, case, z):
        _, checks = super().reduce(rows, case, z)
        w = np.array(self.band.spectral_grid, float)
        t = rows["td"][:, 0]
        J = float(self.band.band.J)
        target = spectra.kondo_seed(J, t[0])
        values = {}
        frequency = w[:, None] * (1 + 0.3j)
        transform = 1 / (frequency - spectra.ENERGY) + 1 / (frequency + spectra.ENERGY)
        for i, (name, key, gf, scale) in enumerate(
            (("electron", "X", "G_f", 2), ("vertex", "Y", "T_matrix", np.pi**2 / 2))
        ):
            gt = rows[f"gt_{name}"]
            if gt.shape != (len(t), 2) or np.any(gt[:, 1] <= 0):
                raise ValueError(f"{name}: invalid shell integral")
            continuum.check_temperatures(gt[:, 0], t)
            # The commutator is with S.s, not J S.s.
            prefactor = J**2 if i else 1
            checks[name] = max_error(f"seed {name}", gt[0, 1] * prefactor, target[i], 1e-12)
            bins = rows[name]
            if bins.shape != (2, len(spectra.ENERGY)):
                raise ValueError(f"{name}: invalid FDM bins")
            folded = bins.mean(axis=0) * prefactor
            values[f"resolved/{gf}"] = transform @ folded
            for label, alpha in (("", 0.30), ("narrow/", 0.22), ("wide/", 0.40)):
                values[f"{label}spectral/{key}"] = (
                    scale * spectra.kernel(w, spectra.ENERGY, alpha) @ folded
                )
        checks["electron_sum"] = max_error("FDM sum", rows["electron"].sum(), 1, 1e-10)
        return values, checks

    def evaluate(self, native):
        values, report = super().evaluate(native)
        del values["thermo/T"]
        w = np.asarray(self.band.spectral_grid, float)
        values.update({"spectral/omega": w, "resolved/eta": 0.3 * w, "bins/energy_grid": spectra.ENERGY})
        z = w * (1 + 0.3j)
        g = np.log((z + 1) / (z - 1)) / 2
        G, T = values["resolved/G_f"], values["resolved/T_matrix"]
        for key in ("spectral/X", "spectral/Y"):
            if np.any(values[key] <= 0):
                raise ValueError(f"{key}: nonpositive FDM spectrum")
        for key, actual, other in (("G_f", G, g + g**2 * T), ("T_matrix", T, (G - g) / g**2)):
            if np.any(actual.imag >= 0):
                raise ValueError(f"Noncausal {key}")
            values[f"diagnostics/{key}_eom"] = other
            error = values[f"uncertainty/resolved/{key}"]
            error += abs(actual - other)
            report["max_estimated_abs_error"][f"resolved/{key}"] = error.max()
        report["max_eom_residual"] = float(np.max(abs(G - g - g**2 * T)))
        report["alpha"] = [0.30, 0.22, 0.40]
        # Kept-state transport is a separate truncation diagnostic. It does
        # not have the electron sum rule of the FDM spectral calculation.
        report["shell_transport"] = self.shell_transport(native)
        return values, report

    def shell_transport(self, native):
        scales = {"electron": 2, "vertex": np.pi**2 * float(self.band.band.J) ** 2 / 2}
        curves = {}
        for case in self.cases:
            data = {}
            for name, key in zip(scales, ("X", "Y")):
                traces = []
                for z in TWISTS:
                    indices, _ = case.schedule(self, z)
                    gt = native[f"native/{case.name}/{z}/gt_{name}"]
                    traces.append(scales[name] * gt[indices, 1])
                data[f"transport/{key}"] = np.asarray(traces)
            curves[case.name] = data
        values, _ = spectra._sensitivity(curves, curves.pop("primary"))
        values["transport/T"] = 10.0 ** (-0.5 * np.asarray(self.temperature_indices))
        return {key: value.tolist() for key, value in values.items()}

    def unit(self, key):
        if key.endswith(("/energy_grid", "/T_matrix", "/T_matrix_eom")):
            return "D"
        if key.endswith(("/G_f", "/G_f_eom")):
            return "1/D"
        if key.endswith(("/gt_vertex", "/gt_electron")):
            return "D 1/D"
        if key.endswith("/vertex"):
            return "1"
        return super().unit(key)
