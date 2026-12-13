"""Reproduce the reference from the problem specification, independently of solver archives."""

from __future__ import annotations

import platform
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from math import isfinite, ulp
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import mpmath
import numpy as np
import yaml
from mpmath import mp

from . import atom, flat, holstein, hund, junction, pseudogap, quench, siam, soc, ssh, wilson

if TYPE_CHECKING:
    from .chains import Chain

PROBLEMS = Path(__file__).resolve().parents[1] / "problems"
PRECISIONS = (40, 80)
PRECISION_LIMIT = 1e-30
WEIGHT_REL_ERROR = ulp(1.0) / 2 + PRECISION_LIMIT
FORMAT = "packe/1"
SOLVER_ATOL = 1e-12
GRID_ATOL = 1e-13


def _temperature_indices(indices):
    if (
        not isinstance(indices, list)
        or not indices
        or indices != [str(j + 1) for j in range(len(indices))]
    ):
        raise ValueError("Expected consecutive temperature indices starting at one")
    return tuple(map(int, indices))


@dataclass(frozen=True)
class FlatBand:
    """Zero field, epsilon_d = -U/2, in units of the half-bandwidth."""

    U: str
    Gamma: str
    temperature_indices: tuple[int, ...]

    @classmethod
    def from_parameters(cls, p, *, dynamics=False):
        required = {"D", "epsilon_d", "U", "Gamma", "h"}
        if not dynamics:
            required.add("temperature_indices")
        if set(p) != required:
            raise ValueError("Unexpected or missing flat-band SIAM parameters")
        try:
            D, eps, U, gamma, h = (Decimal(p[key]) for key in ("D", "epsilon_d", "U", "Gamma", "h"))
        except InvalidOperation as error:
            raise ValueError("Invalid flat-band parameter") from error
        if not all(isfinite(x) for x in (D, eps, U, gamma, h)) or U <= 0 or gamma <= 0:
            raise ValueError("Expected finite parameters with positive U and Gamma")
        if D != 1 or 2 * eps != -U or h != 0:
            raise ValueError("Expected a symmetric SIAM in units of D at zero field")
        indices = () if dynamics else _temperature_indices(p["temperature_indices"])
        return cls(p["U"], p["Gamma"], indices)


@dataclass(frozen=True)
class TwoChannelKondo:
    """Isotropic spin-1/2 exchange with two identical normalized flat bands."""

    J: str
    temperature_indices: tuple[int, ...]

    @classmethod
    def from_parameters(cls, p):
        if set(p) != {"D", "spin", "channels", "J", "h", "potential", "temperature_indices"}:
            raise ValueError("Unexpected or missing two-channel Kondo parameters")
        if p["spin"] != "1/2" or p["channels"] != "2":
            raise ValueError("Expected a spin-1/2 impurity and two channels")
        try:
            D, J, h, V = (Decimal(p[key]) for key in ("D", "J", "h", "potential"))
        except InvalidOperation as error:
            raise ValueError("Invalid Kondo parameter") from error
        if not all(isfinite(x) for x in (D, J, h, V)) or J <= 0:
            raise ValueError("Expected finite parameters with antiferromagnetic exchange")
        if D != 1 or h != 0 or V != 0:
            raise ValueError("Expected D=1, zero field and zero potential scattering")
        return cls(p["J"], _temperature_indices(p["temperature_indices"]))


@dataclass(frozen=True)
class Pseudogap:
    """Noninteracting symmetric level in a square-root bath, D = 1."""

    Gamma_0: str
    temperature_indices: tuple[int, ...]
    beta: str
    n_iw: int
    spectral_grid: tuple[str, ...]

    @classmethod
    def from_parameters(cls, p):
        fixed = {"D": "1", "r": "1/2", "epsilon_d": "0", "U": "0", "h": "0"}
        if set(p) != fixed.keys() | {"Gamma_0", "temperature_indices", "beta", "n_iw", "spectral_grid"}:
            raise ValueError("Unexpected or missing pseudogap parameters")
        if any(p[k] != v for k, v in fixed.items()):
            raise ValueError("Expected D=1, r=1/2 and epsilon_d=U=h=0")
        indices = _temperature_indices(p["temperature_indices"])
        if not isinstance(p["spectral_grid"], list) or not p["spectral_grid"]:
            raise ValueError("Expected positive in-band energies")
        try:
            gamma, beta = Decimal(p["Gamma_0"]), Decimal(p["beta"])
            grid = list(map(Decimal, p["spectral_grid"]))
        except InvalidOperation as error:
            raise ValueError("Invalid pseudogap parameter") from error
        if not all(map(isfinite, (gamma, beta, *grid))) or min(gamma, beta, int(p["n_iw"])) <= 0:
            raise ValueError("Expected finite parameters and positive Gamma_0, beta and n_iw")
        if not all(a < b for a, b in zip([0, *grid], [*grid, 1])):
            raise ValueError("Expected strictly increasing positive in-band energies")
        return cls(p["Gamma_0"], indices, p["beta"], int(p["n_iw"]), tuple(p["spectral_grid"]))


# Cases whose reference data come from archived shell thermodynamics.
Continuum = FlatBand | TwoChannelKondo


@dataclass(frozen=True)
class Dynamics:
    """Positive real frequencies; eta/omega specifies a separate complex-frequency grid."""

    band: Continuum
    T: str
    spectral_grid: tuple[str, ...]
    eta_over_omega: str | None = None

    @property
    def scattering(self):
        return isinstance(self.band, TwoChannelKondo)

    @property
    def free(self):
        return not self.scattering and Decimal(self.band.U) == 0

    @classmethod
    def from_parameters(cls, name, parameters):
        p = parameters.copy()
        T, grid = p.pop("T"), p.pop("spectral_grid")
        if not isinstance(grid, list) or not grid:
            raise ValueError("Expected a nonempty spectral grid")
        eta = None
        try:
            w = list(map(Decimal, grid))
            if not all(map(isfinite, w)) or not all(a < b for a, b in zip([0, *w], [*w, 1])):
                raise ValueError("Expected strictly increasing positive in-band energies")
            if Decimal(T) != Decimal("1e-7") or w[0] < 10 * Decimal(T) or w[-1] > Decimal("0.2"):
                raise ValueError("Spectral study requires T/D=1e-7 and 10 T <= omega <= 0.2 D")
            if name == "kondo-flat-2ch-scattering/v1":
                band = TwoChannelKondo.from_parameters(p)
                if len(band.temperature_indices) != 18:
                    raise ValueError("Expected 18 scattering temperatures")
            else:
                eta = p.pop("eta_over_omega")
                if not isfinite(Decimal(eta)) or Decimal(eta) <= 0:
                    raise ValueError("Expected a positive resolution ratio")
                if name == "resonant-level-flat/v1":
                    if p != {"D": "1", "epsilon_d": "0", "U": "0", "Gamma": "0.01", "h": "0"}:
                        raise ValueError("Expected the symmetric U=0 control with Gamma/D=0.01")
                    band = FlatBand(p["U"], p["Gamma"], ())
                else:
                    band = FlatBand.from_parameters(p, dynamics=True)
        except InvalidOperation as error:
            raise ValueError("Invalid spectral parameter") from error
        return cls(band, T, tuple(grid), eta)


@dataclass(frozen=True)
class Problem:
    directory: Path
    revision: int
    title: str
    specification: str
    model: (
        siam.Star
        | atom.Hubbard
        | wilson.Wilson
        | hund.Dimer
        | junction.Junction
        | holstein.Atom
        | quench.Gate
        | soc.SpinOrbit
        | ssh.SSH
        | Pseudogap
        | Continuum
        | Dynamics
        | Chain
    )

    @property
    def id(self):
        return self.directory.name

    @property
    def digest(self):
        return sha256(self.specification.encode()).hexdigest()


def load_problem(directory):
    from . import bethe, chains, critical, multiorbital, transitions, twochannel, vibronic

    text = (directory / "problem.yaml").read_text(encoding="utf-8")
    # BaseLoader preserves the decimal literals, including the field and temperature.
    spec = yaml.load(text, Loader=yaml.BaseLoader)
    if spec["id"] != directory.name or int(spec["revision"]) < 1:
        raise ValueError(f"{directory}: invalid problem identifier or revision")
    continuum = {
        "siam-flat-symmetric/v1": FlatBand,
        "siam-flat-local/v1": chains.Anderson,
        "siam-wide-band/v1": bethe.WideBand,
        "siam-bcs/v1": transitions.Superconductor,
        "hund-flat-2ch/v1": multiorbital.Hund,
        "siam-wilson-2/v1": wilson.Wilson,
        "anderson-holstein-flat/v1": vibronic.Phonon,
        "kondo-flat-2ch/v1": TwoChannelKondo,
        "kondo-2ch-fdm/v1": twochannel.FDM,
        "kondo-flat-1ch/v1": chains.Exchange,
        "resonant-level-pseudogap/v1": Pseudogap,
        "siam-pseudogap-critical/v1": critical.Critical,
        "resonant-level-ssh/v1": ssh.SSH,
    }
    if spec["model"] in continuum and spec["energy_unit"] == "D":
        model = continuum[spec["model"]].from_parameters(spec["parameters"])
        return Problem(directory, int(spec["revision"]), spec["title"], text, model)
    spectra = {"resonant-level-flat/v1", "siam-flat-dynamics/v1", "kondo-flat-2ch-scattering/v1"}
    if spec["model"] in spectra and spec["energy_unit"] == "D":
        model = Dynamics.from_parameters(spec["model"], spec["parameters"])
        return Problem(directory, int(spec["revision"]), spec["title"], text, model)
    discrete = {
        "hubbard-atom/v1": atom.Hubbard,
        "siam-junction-atomic/v1": junction.Junction,
        "kanamori-dimer-star/v1": hund.Dimer,
        "anderson-holstein-atomic/v1": holstein.Atom,
        "siam-star-gate-quench/v1": quench.Gate,
        "dimer-soc/v1": soc.SpinOrbit,
    }
    if spec["model"] in discrete and spec["energy_unit"] == "E_star":
        model = discrete[spec["model"]].from_parameters(spec["parameters"])
        return Problem(directory, int(spec["revision"]), spec["title"], text, model)
    if spec["model"] != "siam-star-2/v1" or spec["energy_unit"] != "E_star":
        raise ValueError("Unsupported model or energy unit")
    p = spec["parameters"]
    if set(p) != {"epsilon_d", "U", "h", "E", "V", "beta", "n_iw"}:
        raise ValueError("Unexpected or missing SIAM parameters")
    if not isinstance(p["E"], list) or not isinstance(p["V"], list):
        raise TypeError("E and V must be arrays")
    model = siam.Star(
        p["epsilon_d"], p["U"], p["h"], tuple(p["E"]), tuple(p["V"]), p["beta"], int(p["n_iw"])
    )
    return Problem(directory, int(spec["revision"]), spec["title"], text, model)


def _unit(key, model):
    unit = "D" if isinstance(model, (Pseudogap, ssh.SSH, Dynamics, wilson.Wilson)) else "E_star"
    energies = (
        "levels/energy",
        "levels/gap",
        "phase/eta",
        "thermo/E",
        "thermo/F",
        "thermo/T",
        "green/Delta",
        "local/interaction",
        "self_energy/matrix",
        "self_energy/up",
        "self_energy/down",
        "self_energy/static",
        "bath/first",
        "bath/hopping",
        "spectral/Gamma",
        "poles/offset",
        "resolved/eta",
        "work/delta_F",
        "work/mean",
        "work/dissipated",
    )
    if key in energies or key.endswith("/omega"):
        return unit
    if key in (
        "green/up",
        "green/down",
        "green/nambu",
        "green/matrix",
        "phonon/chi",
        "spectral/G_ret",
        "spectral/A",
        "resolved/G",
        "spin/B",
        "spin/chi",
        "spin/elastic",
        "spin/chi_static",
        "charge/chi_static",
    ):
        return f"1/{unit}"
    if key == "phase/phi":
        return "rad"
    if key == "local/current":
        return "e*E_star/hbar"
    if key == "local/particle_current":
        return "E_star/hbar"
    if key == "dynamics/time":
        return "hbar/E_star"
    if key in ("work/variance", "self_energy/moment"):
        return "E_star^2"
    return "1"


def _solver(model):
    if isinstance(model, wilson.Wilson):
        return wilson
    if isinstance(model, atom.Hubbard):
        return atom
    if isinstance(model, Dynamics) and model.free:
        return flat
    if isinstance(model, soc.SpinOrbit):
        return soc
    if isinstance(model, ssh.SSH):
        return ssh
    if isinstance(model, quench.Gate):
        return quench
    if isinstance(model, Pseudogap):
        return pseudogap
    if isinstance(model, holstein.Atom):
        return holstein
    if isinstance(model, hund.Dimer):
        return hund
    return junction if isinstance(model, junction.Junction) else siam


def _precision_limit(key, value):
    # These positive scalars are much smaller than the absolute precision budget.
    if key in ("spectral/tail_bound", "poles/offset", "poles/residue"):
        return PRECISION_LIMIT * float(value)
    return PRECISION_LIMIT


def _relative_weights(key, model):
    return key == "work/weight" or (key == "spectral/weight" and isinstance(model, soc.SpinOrbit))


def _evaluate(model):
    """Estimate precision sensitivity before rounding, then require identical binary64 results."""
    low, high = (_solver(model).solve(model, d) for d in PRECISIONS)
    values, changes = {}, {}
    integer_data = (
        "green/index",
        "spin/index",
        "poles/termination",
        "phonon/index",
        "spectral/sideband",
        "levels/N_up",
        "levels/N_down",
        "levels/two_S",
        "levels/N",
        "levels/parity",
        "spectral/states",
        "spectral/channel",
        "spectral/up/states",
        "spectral/down/states",
    )
    complex_data = (
        "green/up",
        "green/down",
        "green/nambu",
        "green/Delta",
        "green/matrix",
        "local/rho",
        "self_energy/matrix",
        "self_energy/up",
        "self_energy/down",
        "self_energy/static",
        "self_energy/moment",
        "self_energy/mixed",
        "spectral/G_ret",
        "resolved/G",
        "dynamics/amplitude",
        "phase/eta",
        "local/pair",
    )
    with mp.workdps(PRECISIONS[1]):
        for key, raw in high.items():
            if key in integer_data:
                dtype = np.int32
            elif key in complex_data or (
                key == "spectral/weight" and isinstance(model, (junction.Junction, soc.SpinOrbit))
            ):
                dtype = np.complex128
            else:
                dtype = np.float64
            value = np.asarray(raw, dtype=dtype)
            delta = np.asarray(raw, dtype=object) - np.asarray(low[key], dtype=object)
            change = float(np.max(np.abs(delta)))
            if not np.all(np.isfinite(value)) or not change <= _precision_limit(key, value):
                raise ValueError(f"{key}: insufficient precision (change {change:.3g})")
            # Even the smallest work probabilities and spin-orbital residues matter.
            if _relative_weights(key, model):
                magnitude = value if key == "work/weight" else np.abs(value)
                if (
                    np.any(magnitude < np.finfo(float).tiny)
                    or np.max(np.abs(delta / raw)) > PRECISION_LIMIT
                ):
                    raise ValueError(f"{key}: insufficient relative precision")
            if not np.array_equal(value, np.asarray(low[key], dtype=dtype)):
                raise ValueError(f"{key}: rounding depends on working precision")
            values[key], changes[key] = value, change
    return values, changes


def _estimate(key, value):
    if value.dtype.kind == "i":
        return 0.0
    # One ULP at the largest magnitude covers rounding of both complex components.
    return ulp(float(np.max(np.abs(value)))) + _precision_limit(key, value)


def _identity(problem):
    method = "full ED (star basis)"
    if isinstance(problem.model, atom.Hubbard):
        method = "analytic (grand-canonical Hubbard atom)"
    elif isinstance(problem.model, wilson.Wilson):
        method = "two Wilson orbitals (exact bath rotation, full star ED)"
    elif isinstance(problem.model, junction.Junction):
        method = "analytic (superconducting atom)"
    elif isinstance(problem.model, holstein.Atom):
        method = "analytic (displaced oscillator)"
    elif isinstance(problem.model, Pseudogap):
        method = "continuum resolvent and spectral shift (square-root pseudogap)"
    elif isinstance(problem.model, quench.Gate):
        method = "full ED (star basis, sudden gate quench)"
    elif isinstance(problem.model, ssh.SSH):
        method = "semi-infinite SSH chain (surface resolvent, spectral shift and local spin response)"
    elif isinstance(problem.model, soc.SpinOrbit):
        method = "complex ED (charge and spin-interchange parity, matrix Dyson equation)"
    elif isinstance(problem.model, Dynamics) and problem.model.free:
        method = "continuum flat-band resolvent and finite-temperature spin bubble"
    return {
        "format": FORMAT,
        "id": problem.id,
        "revision": problem.revision,
        "problem_yaml": problem.specification,
        "problem_sha256": problem.digest,
        "method": method,
        "decimal_digits": PRECISIONS,
    }


def generate(problem, destination):
    values, changes = _evaluate(problem.model)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(destination, "x") as archive:
        archive.attrs.update(_identity(problem))
        source = Path(_solver(problem.model).__file__)
        archive.attrs["solver_sha256"] = sha256(source.read_bytes()).hexdigest()
        if isinstance(problem.model, (quench.Gate, wilson.Wilson)):
            archive.attrs["star_solver_sha256"] = sha256(Path(siam.__file__).read_bytes()).hexdigest()
        archive.attrs["python"] = platform.python_version()
        archive.attrs["numpy"] = np.__version__
        archive.attrs["h5py"] = h5py.__version__
        archive.attrs["mpmath"] = mpmath.__version__
        archive.attrs["mpmath_backend"] = mpmath.libmp.BACKEND
        for key, value in values.items():
            dataset = archive.create_dataset(key, data=value, track_times=False)
            dataset.attrs["unit"] = _unit(key, problem.model)
            dataset.attrs["precision_change"] = changes[key]
            dataset.attrs["estimated_abs_error"] = _estimate(key, value)
            if _relative_weights(key, problem.model):
                dataset.attrs["estimated_rel_error"] = WEIGHT_REL_ERROR


def verify(problem, path):
    """Check every stored datum, type, axis and estimate against a fresh calculation."""
    with h5py.File(path, "r") as archive:
        for field, expected in _identity(problem).items():
            if not np.array_equal(archive.attrs[field], expected):
                raise ValueError(f"{path}: inconsistent {field}")
        for field in ("solver_sha256", "python", "numpy", "h5py", "mpmath", "mpmath_backend"):
            if not archive.attrs[field]:
                raise ValueError(f"{path}: missing provenance: {field}")
        if (
            isinstance(problem.model, (quench.Gate, wilson.Wilson))
            and not archive.attrs["star_solver_sha256"]
        ):
            raise ValueError(f"{path}: missing star solver provenance")
        calculated, _ = _evaluate(problem.model)
        keys = set()
        archive.visititems(lambda k, obj: keys.add(k) if isinstance(obj, h5py.Dataset) else None)
        if keys != set(calculated):
            raise ValueError(f"{path}: missing or extra datasets: {keys ^ set(calculated)}")
        for key, value in calculated.items():
            ds = archive[key]
            if ds.dtype != value.dtype or not np.array_equal(ds[()], value):
                raise ValueError(f"{path}: {key} differs from the recomputed reference")
            estimate = _estimate(key, value)
            unit = _unit(key, problem.model)
            if ds.attrs["unit"] != unit or ds.attrs["estimated_abs_error"] != estimate:
                raise ValueError(f"{path}: {key} has inconsistent units or error estimate")
            if (
                _relative_weights(key, problem.model)
                and ds.attrs["estimated_rel_error"] != WEIGHT_REL_ERROR
            ):
                raise ValueError(f"{path}: inconsistent relative error estimate in {key}")
            if not 0 <= ds.attrs["precision_change"] <= _precision_limit(key, value):
                raise ValueError(f"{path}: {key} failed the precision check")
    return calculated


def max_error(label, actual, expected, tolerance=None):
    """Require a complete comparison on the same grid; never broadcast or ignore NaNs."""
    actual, expected = np.asarray(actual), np.asarray(expected)
    if not expected.size or actual.shape != expected.shape:
        raise ValueError(f"{label}: expected {expected.shape}, got {actual.shape}")
    errors = np.abs(actual - expected)
    worst = float(errors.max())
    if not isfinite(worst):
        raise ValueError(f"{label}: nonfinite value")
    if tolerance is not None and worst > tolerance:
        raise ValueError(
            f"{label}: max absolute error {worst:.6g} exceeds {tolerance:g} at flat index {errors.argmax()}"
        )
    return worst
