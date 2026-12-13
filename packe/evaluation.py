"""Use and limitations of each observable on its actual reference grid."""

import json
import math
from hashlib import sha256
from itertools import groupby
from pathlib import Path

import h5py
import numpy as np
import yaml

from . import reference, siam

EXACT = {
    "atom-001": "Four-state trace. Half filling fixes the charge; the self-energy pole is at zero.",
    "atom-002": "Four-state trace. Use the thermal opposite-spin occupation in the pole residues.",
    "atom-003": "Four-state trace. The Zeeman splitting is 2h; the spin response is connected.",
    "siam-001": "Two discrete bath levels. Retain the specified local field and spin order.",
    "siam-007": "Two Wilson orbitals only. Rotating the bath is exact; extending the chain changes H.",
    "hund-001": "Finite Kanamori dimer. Keep pair hopping, spin exchange and orbital coherence.",
    "soc-001": "Use the specified spin-orbital order and complex hopping, including its phase.",
    "sc-001": "Infinite gap only. At phase π/2 the degeneracy contributes a zero-energy line.",
    "holstein-001": "Displaced oscillator without a cutoff on the initial phonon number.",
    "quench-001": "Closed finite system. Keep forward and reverse traces separate; no long-time bath.",
    "ssh-001": "Semi-infinite bath. Compare each termination with its own clean host.",
    "pseudogap-001": "Free square-root band. Keep bound states separate from the continuous density.",
    "rlm-001": "Free finite band. NRG calibration errors are distinct from continuum precision.",
}

# Labels, mesh coordinates and supporting evidence are not independent reference results.
SUPPORT = ("native/", "shells/", "diagnostics/", "convergence/", "uncertainty/", "bins/")
AXES = {
    "thermo/T",
    "thermo/T_over_Gamma",
    "transport/T",
    "green/omega",
    "spin/omega",
    "phonon/omega",
    "dynamics/time",
    "phase/phi",
    "bath/Delta",
    "bath/Gamma",
    "bath/Gamma_0",
    "bath/first",
    "resolved/eta",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def evidence(problem, archive):
    """Tie the saved assessment to the actual data, specification and external evidence."""
    root = problem.directory
    report = json.loads((root / "validation.json").read_text())
    identity = {"id": problem.id, "revision": problem.revision, "problem_sha256": problem.digest}
    for key, value in identity.items():
        if archive.attrs[key] != value or report[key] != value:
            raise ValueError(f"{problem.id}: inconsistent {key}")
    if report["reference_sha256"] != digest(root / "reference.h5"):
        raise ValueError(f"{problem.id}: reference digest mismatch")
    if "nrg_provenance" in archive.attrs:
        info = json.loads(archive.attrs["nrg_provenance"])
        if "inputs_sha256" in archive.attrs:
            info["inputs_sha256"] = archive.attrs["inputs_sha256"]
        if info != report["nrg"]:
            raise ValueError(f"{problem.id}: NRG provenance mismatch")
    else:
        solver = reference._solver(problem.model)
        if archive.attrs["solver_sha256"] != digest(Path(solver.__file__)):
            raise ValueError(f"{problem.id}: exact generator differs from archive")
        if "star_solver_sha256" in archive.attrs and archive.attrs["star_solver_sha256"] != digest(
            Path(siam.__file__)
        ):
            raise ValueError(f"{problem.id}: star generator differs from archive")
    replicas = root / "cthyb.json"
    if ("cthyb" in report or replicas.exists()) and report["cthyb"]["sha256"] != digest(replicas):
        raise ValueError(f"{problem.id}: CT-HYB digest mismatch")
    return report


def check_report(key, saved, calculated):
    """Compare nested reduction summaries, including the reported crossover brackets."""
    if isinstance(calculated, dict) and isinstance(saved, dict) and saved.keys() == calculated.keys():
        for field, value in calculated.items():
            check_report(f"{key}.{field}", saved[field], value)
        return
    if (
        isinstance(calculated, (list, tuple))
        and isinstance(saved, list)
        and len(saved) == len(calculated)
    ):
        for i, value in enumerate(calculated):
            check_report(f"{key}[{i}]", saved[i], value)
        return
    if isinstance(calculated, float) and isinstance(saved, float):
        if math.isclose(calculated, saved, rel_tol=0, abs_tol=1e-12):
            return
    elif type(calculated) is type(saved) and calculated == saved:
        return
    raise ValueError(f"{key}: saved validation differs from the offline calculation")


def exact_note(name, path):
    note = EXACT[name]
    group = path.split("/")[0]
    if name == "holstein-001" and group in ("green", "spectral"):
        return "Sidebands |ℓ| ≤ 40. Omitted weight < 1.172e-42 per spin; no renormalization."
    if name == "quench-001" and group == "work":
        return "Use log probabilities for rare lines. Include both directions in the Crooks check."
    if name == "ssh-001" and group == "spin":
        return "Local response. The elastic term contributes only at zero Matsubara frequency."
    if name == "rlm-001" and group == "poles":
        return "Store the distance from the band edge; adding it to D loses the pole in binary64."
    if group == "spectral" and name in ("siam-001", "siam-007", "hund-001", "soc-001"):
        return "Compare summed residues at degenerate energies, not basis-dependent individual lines."
    if group == "green" and name in ("siam-001", "hund-001"):
        return note + " Pomerol misses tolerance with its residue cutoff; see validation.json."
    if group == "resolved":
        return "Cauchy transform at η/ω = 0.3. This is not a real-axis density."
    return note


def checks(report, key):
    """List only tests actually recorded for this dataset."""
    tests = []
    for field, label in (
        ("ed_max_abs_error", "independent ED"),
        ("star_max_abs_error", "bath quadrature"),
        ("chain_max_abs_error", "open chain"),
        ("propagation_max_abs_error", "direct propagation"),
        ("quadrature_max_abs_error", "continuum quadrature"),
    ):
        if key in report.get(field, {}):
            tests.append(label)
    if key in report["nrg"].get("max_abs_error", {}):
        tests.append("untruncated NRG Ljubljana")
    for name, result in report.get("triqs", {}).get("solvers", {}).items():
        if key in result["max_abs_error"] and result["within_tolerance"]:
            tests.append(f"TRIQS/{name}")
    return tests


def numerical_note(name, key, x, width):
    """Scope of the physics inference, in addition to the size of the numerical shifts."""
    group, quantity = key.split("/")
    if name == "sc-002":
        if 0.000834 <= x <= 0.000835:
            return "Twists disagree on parity. Neither a sign nor a nonzero excitation is resolved."
        if 0.000833 <= x <= 0.000836:
            return "Twists agree on parity. Use the sign to bracket the transition, not the magnitude."
        return "Ground-state splitting. Positive signed gap means a singlet; excitation is unsigned."
    if name == "pseudogap-002":
        if width in (0.0288, 0.029) and x <= 1e-6:
            return "Cooling brackets the finite-temperature flow reversal, not the critical coupling."
        return "Finite-temperature flow. The asymptotic fixed-point values apply only after crossover."
    if name == "siam-008":
        return "Finite band and temperature. Compare to the Bethe ansatz only after taking both limits."
    if name == "hund-002":
        if group == "local":
            return "Positive interorbital correlation probes Hund alignment, not an unscreened moment."
        if x < 1e-7:
            return "Parity cancellation and mesh shifts obscure the residual. Do not fit a cold slope."
        if x <= 1e-5:
            return "All four series show a second screening stage. Its precise scale is uncertain."
        return "Use the paired-shell mean. The intermediate spin-1/2 crossover is not a fixed point."
    if name == "holstein-002":
        if x > 0.1:
            return "Hot shell: retention and shell position matter more than the phonon cutoff."
        return "Retarded interaction. The oscillator cutoff was checked separately at 16 and 24."
    if name == "siam-003":
        if group == "resolved":
            return "η/ω = 0.3. Includes the continuum Dyson residual; do not infer a real-axis lifetime."
        if key == "spin/chi_static":
            return "Static local response including degeneracies; distinct from uniform susceptibility."
        if key == "spin/B":
            return "Odd commutator density at ω ≥ 50T. Do not extrapolate its slope to zero."
        if quantity == "Sigma":
            return "Retarded, including Hartree. The complex error can exceed the decay rate."
        if x >= 0.03:
            return "Use Dyson for the satellite height. Shared bins and sparse grid limit peak location."
        if 0.002 <= x <= 0.01:
            return "The direct density is more stable than the Dyson reconstruction here."
        return "Shared bins. Pinning tests the low-frequency normalization, not the full line shape."
    if name in ("kondo-002", "kondo-005"):
        if group == "transport":
            return "Unbroadened thermal average. Use Y to test the half-unitary limit."
        if group == "resolved":
            return "η/ω = 0.3. Equation-of-motion mismatch contributes to the complex uncertainty."
        if x >= (0.005 if quantity == "X" else 5e-6):
            return "FDM has smaller sensitivity here. A sum rule does not establish pointwise accuracy."
        return "Patching has smaller sensitivity here but loses integrated weight. Check transport."
    if name in ("kondo-003", "kondo-004"):
        if group == "spectral":
            return "Broadened at fixed T. Use the separate thermal integral for boundary tests."
        if name == "kondo-004":
            return "The logarithmic correction to the residual-spin limit exceeds numerical errors."
        return "Test the screened limit in absolute units. A tiny overshoot of unitary Y is numerical."
    if name == "kondo-001":
        if quantity == "Tchi_imp":
            return "Host subtraction limits the cold response. Dividing by T amplifies its error."
        return "Use entropy for the residual ln(2)/2 test. The colder diagnostic shells are separate."
    if name == "siam-002":
        return "Finite bandwidth. The cold slope overlaps siam-008 at Γ/D = 0.01."
    if name in ("siam-004", "siam-005", "siam-006"):
        if group == "local":
            if name == "siam-006" and quantity == "n_d":
                return "Particle-hole symmetry with spin reversal fixes n_d = 1."
            return "Local expectation. CT-HYB sampling errors are separate from NRG sensitivity."
        if x <= 1e-5 and name != "siam-004":
            return "Small host difference. Avoid inferring a zero-temperature slope from the cold tail."
        return "Matched host subtraction. The spin variance is connected and refers to a uniform field."
    raise ValueError(f"No assessment for {name} {key}")


def axis_for(archive, key):
    if "bath/Delta" in archive:
        return "bath/Delta"
    if "thermo/T_over_Gamma" in archive:
        return "thermo/T_over_Gamma"
    if key == "spin/chi_static":
        return None
    if key.startswith("transport/"):
        return "transport/T"
    if key.startswith(("spectral/", "resolved/", "spin/")):
        return "spectral/omega"
    return "thermo/T"


def ranges(problem, archive, key, report):
    """Split at changes of control parameter, evidence, interpretation or resolving power."""
    ds = archive[key]
    axis = axis_for(archive, key)
    grid = archive[axis][:] if axis else [None]
    widths = [None]
    if ds.ndim == 2:
        parameter = "bath/Gamma_0" if "bath/Gamma_0" in archive else "bath/Gamma"
        widths = archive[parameter][:]
    values = np.asarray(ds[()])
    errors = np.asarray(archive[ds.attrs["uncertainty_path"]][()])
    if (
        values.shape != errors.shape
        or values.size != len(widths) * len(grid)
        or not np.isfinite(errors).all()
        or np.any(errors < 0)
    ):
        raise ValueError(f"{problem.id} {key}: inconsistent uncertainty grid")
    samples = []
    for i, (q, u) in enumerate(zip(values.flat, errors.flat, strict=True)):
        x, width = grid[i % len(grid)], widths[i // len(grid)]
        note = numerical_note(problem.id, key, x, width)
        use = "unresolved" if abs(q) <= u else "coarse" if u >= 0.1 * abs(q) else "estimate"
        if np.iscomplexobj(q):
            for label, component in (("Re", q.real), ("Im", q.imag)):
                if abs(component) <= u:
                    note += f" {label} consistent with zero."
        external = []
        for check in report.get("cthyb", {}).get("checks", []):
            if check["key"] == key and check["T"] == x:
                external.append("TRIQS/CT-HYB")
        point = {"x": x, "value": [q.real, q.imag] if np.iscomplexobj(q) else q, "u": u}
        samples.append(((width, use, note, external), point))
    start = 0
    for (width, use, note, external), block in groupby(samples, key=lambda a: a[0]):
        points = [p for _, p in block]
        stop = start + len(points)
        domain = "static"
        if axis:
            domain = f"{axis}={points[0]['x']:.8g}"
            if len(points) > 1:
                domain += f" … {points[-1]['x']:.8g}"
        if width is not None:
            domain = f"{parameter}={width:g}, {domain}"
        yield {
            "scope": f"{key}@{start}:{stop}",
            "domain": domain,
            "use": use,
            "note": note,
            "checks": external,
            "max_u": max(p["u"] for p in points),
            "points": points,
        }
        start = stop


def evaluate(problem):
    root = problem.directory
    spec = yaml.load(problem.specification, Loader=yaml.BaseLoader)
    with h5py.File(root / "reference.h5") as archive:
        report = evidence(problem, archive)
        result = {
            "id": problem.id,
            "title": problem.title,
            "revision": problem.revision,
            "model": spec["model"],
            "parameters": spec["parameters"],
            "energy_unit": spec["energy_unit"],
            "method": archive.attrs["method"],
            "reference_sha256": report["reference_sha256"],
            "observables": {},
        }

        def assess(key, ds):
            if not isinstance(ds, h5py.Dataset) or key.startswith(SUPPORT):
                return
            if key in AXES or ds.dtype.kind == "i":
                return
            if key == "spectral/omega" and ("spectral/X" in archive or "spectral/A" in archive):
                return
            if key.startswith(("limits/", "bethe/")):
                note = "Analytical zero-temperature limit, separate from the finite grid."
                if key.startswith("bethe/"):
                    note = "Wide-band, zero-temperature series. The finite-band NRG extrapolation is a check."
                use = "limit"
            elif "uncertainty_path" in ds.attrs:
                sections = list(ranges(problem, archive, key, report))
                use = None
            else:
                note = exact_note(problem.id, key)
                use = "precision"
            if use:
                sections = [
                    {
                        "scope": key,
                        "domain": "T = 0" if use == "limit" else "full dataset",
                        "use": use,
                        "note": note,
                        "checks": checks(report, key),
                        "max_u": ds.attrs.get("estimated_abs_error"),
                    }
                ]
            result["observables"][key] = {
                "unit": ds.attrs["unit"],
                "shape": list(ds.shape),
                "ranges": sections,
            }

        archive.visititems(assess)
    return result


def display(record, observable=None, as_json=False):
    observables = record["observables"]
    if observable:
        if observable not in observables:
            raise ValueError(f"Unknown observable: {observable}")
        observables = {observable: observables[observable]}
    if as_json:
        print(json.dumps({**record, "observables": observables}, indent=2, allow_nan=False))
        return
    status = "complete" if record["review_complete"] else "pending"
    print(f"{record['id']} r{record['revision']} · {record['method']} · review {status}")
    for key, obs in observables.items():
        print(f"{key} [{obs['unit']}]")
        for section in obs["ranges"]:
            u = section["max_u"]
            precision = "" if u is None else f", max u={u:.4g}"
            tests = ", ".join(section["checks"])
            if section["review"] != "pending":
                tests += f" [review: {section['review']}]"
            print(
                f"  {section['domain']}: {section['use']}{precision}. {section['note']} {tests}".rstrip()
            )
