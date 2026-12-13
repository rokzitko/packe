"""Symmetric pseudogap Anderson model: two basins and finite-temperature crossings."""

from dataclasses import dataclass

import numpy as np

from .chains import Anderson, Chain, Series, manual


@dataclass(frozen=True)
class SoftBand(Chain):
    gamma: str
    exponent = 0.25
    cases = (
        Series("primary", 3, 800, target_beta=1.6),
        Series("coarser", 2, 800, target_beta=1.6),
        Series("fewer", 3, 550, target_beta=1.6),
    )

    def inputs(self, case, z):
        theta = 2 * float(self.gamma) / (1 + self.exponent)
        base = self.base(case, z).replace("band=flat", "band=manual").replace("tri=old", "tri=manual")
        return {
            **manual(case, z, self.length(case), theta, self.exponent),
            "param": f"""[extra]
eps=-0.05
U=0.1
Gamma=-1

[param]
model=SIAM
variant=EPS
{base}""",
        }

    def seed(self, T, case):
        effective = str(float(self.gamma) / (1 + self.exponent))
        return Anderson((), "-0.05", "0.1", effective, "0").seed(T, case)


@dataclass(frozen=True)
class Critical(Chain):
    widths: tuple[str, ...]
    cases = SoftBand.cases

    @classmethod
    def from_parameters(cls, p):
        fixed = {
            "D": "1",
            "U": "0.1",
            "epsilon_d": "-0.05",
            "r": "1/4",
            "h": "0",
            "temperature_indices": list(map(str, range(1, 21))),
        }
        if set(p) != fixed.keys() | {"Gamma_0"} or any(p[k] != v for k, v in fixed.items()):
            raise ValueError("Expected the r=1/4 symmetric Anderson study")
        g = np.asarray(p["Gamma_0"], float)
        if (
            g.ndim != 1
            or len(g) < 3
            or g[0] <= 0
            or not np.all(np.diff(g) > 0)
            or not np.isfinite(g[-1])
        ):
            raise ValueError("Expected increasing hybridization strengths")
        return cls(tuple(range(1, 21)), tuple(p["Gamma_0"]))

    def tasks(self, primary=False):
        return {
            f"{i}/{name}": (*args, i)
            for name, args in super().tasks(primary).items()
            for i in range(len(self.widths))
        }

    def inputs(self, case, z, i):
        return SoftBand(self.temperature_indices, self.widths[i]).inputs(case, z)

    def read(self, directory, flow, case, z, i):
        return super().read(directory, flow, case, z)

    def unit(self, key):
        return "D" if key.endswith("/Gamma_0") else super().unit(key)

    def evaluate(self, native):
        widths = np.array(self.widths, float)
        datasets, seeds = [], []
        used = set()
        for i, g in enumerate(self.widths):
            prefix = f"native/{i}/"
            selected = {k: v for k, v in native.items() if k.startswith(prefix)}
            used.update(selected)
            rows = {k.replace(prefix, "native/", 1): v for k, v in selected.items()}
            results, report = SoftBand(self.temperature_indices, g).evaluate(rows)
            datasets.append(results)
            seeds.extend(r["max_error"]["seed"] for r in report["series"].values())
        if native.keys() != used:
            raise ValueError("Unexpected hybridization")
        values = {k: np.stack([d[k] for d in datasets]) for k in datasets[0] if k != "thermo/T"}
        values["thermo/T"] = datasets[0]["thermo/T"]
        values["bath/Gamma_0"] = widths
        brackets = {}
        for case in self.cases:
            root = "" if case.name == "primary" else f"convergence/{case.name}/"
            chi = values[root + "thermo/Tchi_imp"]
            for hi, lo in ((12, 16), (16, 20)):
                change = chi[:, lo - 1] - chi[:, hi - 1]
                # Sign change on the critical branch; the far strong-coupling tail
                # can already be flat to numerical precision.
                crossing = np.flatnonzero((change[:-1] > 0) & (change[1:] < 0))
                if len(crossing) != 1:
                    raise ValueError(f"{case.name}: unresolved or ambiguous flow crossing")
                i = crossing[0]
                if case.name == "primary":
                    u = values["uncertainty/thermo/Tchi_imp"]
                    margin = u[:, hi - 1] + u[:, lo - 1]
                    if np.any(abs(change[i : i + 2]) <= margin[i : i + 2]):
                        raise ValueError("Critical flow signs unresolved within sensitivity")
                brackets[f"{case.name}:{hi}-{lo}"] = widths[i : i + 2].tolist()
        if values["thermo/Tchi_imp"][0, -1] < 0.23 or values["thermo/Tchi_imp"][-1, -1] > 0.06:
            raise ValueError("Temperature grid does not reach the two stable basins")
        return values, {"crossings": brackets, "max_seed_error": max(seeds), "twists": report["twists"]}
