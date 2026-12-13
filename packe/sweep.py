"""Reproducible parameter sweeps with offline reduction of native NRG evidence."""

import json
import platform
import tempfile
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np

from . import continuum, nrg
from .bethe import WideBand
from .reference import FORMAT, max_error

GRIDS = {
    "thermo/T",
    "thermo/T_over_Gamma",
    "transport/T",
    "spectral/omega",
    "resolved/eta",
    "bins/energy_grid",
    "bath/Gamma",
    "bath/Gamma_0",
    "bath/Delta",
}


def _digest(files):
    return {name: sha256(text.encode()).hexdigest() for name, text in files.items()}


def _inputs(model, tasks):
    return {name: _digest(model.inputs(*args)) for name, args in tasks.items()}


def _run(problem, tasks, jobs):
    root = Path("runs") / problem.id
    root.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(prefix="nrg-", dir=root))
    print(f"NRG Ljubljana inputs, logs and outputs: {work}", flush=True)
    # Manual Wilson chains use mpmath's process-wide working precision.
    inputs = {name: problem.model.inputs(*args) for name, args in tasks.items()}

    def run(name):
        directory = work / name
        directory.mkdir(parents=True)
        info = nrg.execute(inputs[name], directory, timeout=3600)
        (directory / "provenance.json").write_text(json.dumps(info, indent=2) + "\n")

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i, _ in enumerate(pool.map(run, tasks), 1):
            if not i % 8 or i == len(tasks):
                print(f"{problem.id}: {i}/{len(tasks)} runs", flush=True)
    return work


def sweep(problem, jobs):
    return _run(problem, problem.model.tasks(), jobs)


def collect(problem, work, tasks):
    versions, evidence = None, {}
    for name, args in tasks.items():
        directory = work / name
        inputs = problem.model.inputs(*args)
        info = json.loads((directory / "provenance.json").read_text())
        flow = json.loads((directory / "flow.json").read_text())
        if (
            not (directory / "DONE").is_file()
            or info.pop("input_sha256") != _digest(inputs)
            or flow["param_file"] != inputs["param"]
            or any((directory / k).read_text() != v for k, v in inputs.items())
            or any(
                "WARNING:" in (directory / f"{tool}.log").read_text() for tool in ("nrginit++", "nrg")
            )
        ):
            raise ValueError(f"{directory}: wrong inputs, warnings or incomplete calculation")
        if versions is not None and versions != info:
            raise ValueError("Mixed NRG versions or platforms")
        versions = info
        for key, value in problem.model.read(directory, flow, *args).items():
            evidence[f"native/{name}/{key}"] = np.asarray(value, dtype=float)
    return evidence, versions


def _identity(problem, tasks):
    inputs = json.dumps(_inputs(problem.model, tasks), sort_keys=True)
    return {
        "format": FORMAT,
        "id": problem.id,
        "revision": problem.revision,
        "problem_yaml": problem.specification,
        "problem_sha256": problem.digest,
        "method": "NRG Ljubljana (nrginit++ and nrg)",
        "inputs_sha256": sha256(inputs.encode()).hexdigest(),
    }


def _metadata(model, key, values):
    attrs = {"unit": model.unit(key)}
    error = f"uncertainty/{key}"
    if error in values:
        attrs.update(uncertainty_path=f"/{error}", estimated_abs_error=np.max(values[error]))
    return attrs


def _evaluate(model, native, *, archive=None):
    if not all(v.size and np.isfinite(v).all() for v in native.values()):
        raise ValueError("Empty or nonfinite NRG data")
    if isinstance(model, WideBand):
        values, report = model.evaluate(native, archive=archive)
    else:
        values, report = model.evaluate(native)
    for key, v in values.items():
        if not np.isfinite(v).all() or (key.startswith("uncertainty/") and np.min(v) < 0):
            raise ValueError(f"{key}: invalid estimate")
    return values, report


def generate(problem, destination, work):
    tasks = problem.model.tasks()
    native, info = collect(problem, work, tasks)
    values, _ = _evaluate(problem.model, native)
    destination.parent.mkdir(exist_ok=True, parents=True)
    with h5py.File(destination, "x") as archive:
        archive.attrs.update(_identity(problem, tasks))
        archive.attrs.update(
            nrg_provenance=json.dumps(info, sort_keys=True),
            native_sha256=continuum._digest(native),
            python=platform.python_version(),
            numpy=np.__version__,
            h5py=h5py.__version__,
        )
        for key, v in (native | values).items():
            opts = {"compression": "gzip", "shuffle": True} if np.size(v) > 500 else {}
            ds = archive.create_dataset(key, data=v, track_times=False, **opts)
            ds.attrs.update(_metadata(problem.model, key, values))


def verify(problem, path):
    model = problem.model
    tasks = model.tasks()
    with h5py.File(path) as archive:
        for field, expected in _identity(problem, tasks).items():
            if archive.attrs[field] != expected:
                raise ValueError(f"{path}: inconsistent {field}")
        info = json.loads(archive.attrs["nrg_provenance"])
        if (
            not info["platform"]
            or not all(info["versions"][tool] for tool in ("nrginit++", "nrg"))
            or not all(archive.attrs[k] for k in ("python", "numpy", "h5py"))
        ):
            raise ValueError("Missing provenance")
        keys = set()
        archive.visititems(lambda k, obj: keys.add(k) if isinstance(obj, h5py.Dataset) else None)
        native = {k: archive[k][()] for k in keys if k.startswith("native/")}
        if continuum._digest(native) != archive.attrs["native_sha256"]:
            raise ValueError("NRG evidence digest mismatch")
        values, report = _evaluate(model, native, archive=archive)
        if keys != native.keys() | values.keys():
            raise ValueError("Unexpected or missing datasets")
        for key in keys:
            ds = archive[key]
            expected = values.get(key)
            exact = key.startswith(("limits/", "bethe/", "uncertainty/bethe/"))
            if ds.dtype != (np.complex128 if np.iscomplexobj(expected) else np.float64):
                raise ValueError(f"{key}: wrong type")
            for name, value in _metadata(model, key, values).items():
                if name == "estimated_abs_error":
                    max_error(key, ds.attrs[name], value, 0 if exact else 1e-12)
                elif ds.attrs[name] != value:
                    raise ValueError(f"{key}: inconsistent {name}")
            if expected is not None:
                if key in GRIDS:
                    continuum.check_temperatures(ds[()], expected, label=key)
                else:
                    max_error(key, ds[()], expected, 0 if exact else 1e-12)
    return (
        values,
        {"runs": len(tasks), **report},
        {**info, "inputs_sha256": _identity(problem, tasks)["inputs_sha256"]},
    )


def reproduce(problem, path, jobs):
    tasks = problem.model.tasks(primary=True)
    evidence, info = collect(problem, _run(problem, tasks, jobs), tasks)
    errors = {}
    with h5py.File(path) as archive:
        for key, values in evidence.items():
            label = key.split("/")[-1]
            delta = max_error(key, values, archive[key][()], continuum.REPLAY_ATOL)
            errors[label] = max(delta, errors.get(label, 0))
    return {**info, "runs": len(tasks), "atol": continuum.REPLAY_ATOL, "max_abs_error": errors}
