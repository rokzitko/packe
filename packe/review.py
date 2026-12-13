"""Bind a human scientific review to a particular set of evaluated values."""

import json
from datetime import date
from hashlib import sha256

from . import evaluation


def sections(record):
    for observable in record["observables"].values():
        yield from observable["ranges"]


def template(problem, record):
    """A blank worksheet cannot be mistaken for an attestation."""
    root = problem.directory
    files = [root / name for name in ("README.md", "problem.yaml", "reference.h5", "validation.json")]
    if (root / "cthyb.json").exists():
        files.append(root / "cthyb.json")
    files.extend(sorted(root.parent.glob("*.md")))
    content = json.dumps(record, sort_keys=True, allow_nan=False).encode()
    return {
        "id": problem.id,
        "revision": problem.revision,
        "evidence": {str(p.relative_to(root.parent)): evaluation.digest(p) for p in files},
        "evaluation_sha256": sha256(content).hexdigest(),
        "reviewer": "",
        "date": "",
        "independent": False,
        "checks_performed": "",
        "findings": {s["scope"]: {"decision": "pending", "reason": ""} for s in sections(record)},
    }


def _text(value):
    return isinstance(value, str) and bool(value.strip())


def validate(doc, expected, record):
    if doc.keys() != expected.keys() or any(
        doc[k] != expected[k] for k in ("id", "revision", "evidence", "evaluation_sha256")
    ):
        raise ValueError("Review does not match the current revision, data, notes or evaluation")
    if doc["independent"] is not True or not all(
        _text(doc[k]) for k in ("reviewer", "checks_performed")
    ):
        raise ValueError("Review needs an independent reviewer and a description of checks performed")
    if date.fromisoformat(doc["date"]) > date.today():
        raise ValueError("Review date is in the future")
    findings = doc["findings"]
    if not findings or not findings.keys() <= expected["findings"].keys():
        raise ValueError("Missing or unknown review scope")
    for s in sections(record):
        key = s["scope"]
        if key not in findings:
            continue
        item = findings[key]
        if (
            set(item) != {"decision", "reason"}
            or item["decision"] not in ("accept", "withhold", "revise")
            or not _text(item["reason"])
        ):
            raise ValueError(f"{key}: incomplete review finding")
        if item["decision"] == "accept" and s["use"] == "unresolved":
            raise ValueError(f"{key}: unresolved values cannot be accepted")


def assess(problem, additional=None):
    record = evaluation.evaluate(problem)
    expected = template(problem, record)
    paths = sorted((problem.directory / "reviews").glob("*.json"))
    if additional is not None and additional not in paths:
        paths.append(additional)
    reports = []
    for path in paths:
        doc = json.loads(path.read_text())
        validate(doc, expected, record)
        reports.append(doc)
    decisions = set()
    for s in sections(record):
        findings = [d["findings"][s["scope"]] for d in reports if s["scope"] in d["findings"]]
        votes = {item["decision"] for item in findings}
        # A conflicting approval never erases a request for revision or exclusion.
        decision = next((v for v in ("revise", "withhold", "accept") if v in votes), "pending")
        s["review"] = decision
        decisions.add(decision)
    record["reviews"] = reports
    record["review_complete"] = (
        not decisions.intersection({"pending", "revise"}) and "accept" in decisions
    )
    return record


def prepare(problem, path):
    form = template(problem, evaluation.evaluate(problem))
    with path.open("x", encoding="utf-8") as f:
        json.dump(form, f, indent=2)
        f.write("\n")
