"""Reproducible, local release archives and independently stored version records."""

import json
import re
import subprocess
from datetime import date
from hashlib import sha256
from zipfile import BadZipFile, ZipFile, ZipInfo

import yaml

from . import review
from .evaluation import digest
from .reference import PROBLEMS, load_problem

ROOT = PROBLEMS.parent
VERSION = re.compile(r"(?:0|[1-9]\d*)(?:\.(?:0|[1-9]\d*)){2}(-rc\.[1-9]\d*)?")
MEMBER = re.compile(
    r"README\.md|requirements\.txt|ruff\.toml|LICENSE|packe/(?:\w+\.py|site\.(?:js|css))|"
    r"tests/test_\w+\.py|problems/(?:CHAINS|CTHYB|EVALUATION|REVIEW|RELEASE)\.md|"
    r"problems/[a-z]+-\d{3}/(?:problem\.yaml|README\.md|reference\.h5|validation\.json|"
    r"cthyb\.json|reviews/[\w-]+\.json)"
)


def encode(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True)


def sources():
    if git("status", "--porcelain", "--untracked-files=all"):
        raise ValueError("A release requires a clean committed checkout")
    commit = git("rev-parse", "HEAD").strip()
    files = {}
    for row in git("ls-tree", "-rz", commit).split("\0"):
        if not row:
            continue
        info, name = row.split("\t", 1)
        if MEMBER.fullmatch(name):
            if not info.startswith("100") or (ROOT / name).is_symlink():
                raise ValueError(f"{name}: expected a regular file")
            files[name] = (ROOT / name).read_bytes()
    return commit, files


def citation(version, metadata):
    """Create CFF only from explicit editorial metadata and a reserved version DOI."""
    data = json.loads(metadata.read_text())
    authors = data["creators"]
    if (
        not isinstance(authors, list)
        or not authors
        or not all(isinstance(a, str) and a.strip() for a in authors)
        or not data["license"].strip()
        or not re.fullmatch(r"10\.5281/zenodo\.[1-9]\d*", data["version_doi"])
    ):
        raise ValueError("Expected creators, SPDX license and a reserved Zenodo version DOI")
    return {
        "cff-version": "1.2.0",
        "type": "dataset",
        "title": "packe: Reference data for quantum impurity problems",
        "message": "Cite this version with the problem ID, revision, observable and sampled parameters.",
        "authors": [{"name": a} for a in authors],
        "license": data["license"],
        "date-released": date.fromisoformat(data["publication_date"]).isoformat(),
        "version": version,
        "doi": data["version_doi"],
    }


def assemble(version, metadata=None):
    match = VERSION.fullmatch(version)
    if not match:
        raise ValueError("Expected MAJOR.MINOR.PATCH with optional -rc.N")
    candidate = bool(match[1])
    if candidate and metadata:
        raise ValueError("Private candidates do not carry publication metadata")
    commit, files = sources()
    records = []
    for path in sorted(PROBLEMS.glob("*/problem.yaml")):
        record = review.assess(load_problem(path.parent))
        if not candidate and not record["review_complete"]:
            raise ValueError(f"{record['id']}: incomplete scientific review")
        for doc in record["reviews"]:
            if any(f"problems/{name}" not in files for name in doc["evidence"]):
                raise ValueError(f"{record['id']}: review cites missing evidence")
        for extra in [path.with_name("cthyb.json"), *path.with_name("reviews").glob("*.json")]:
            if extra.exists() and str(extra.relative_to(ROOT)) not in files:
                raise ValueError(f"{extra}: missing from release")
        records.append(record)
    if not records:
        raise ValueError("Empty catalogue")
    files["catalogue.json"] = encode(records)
    doi = None
    if not candidate:
        if not metadata:
            raise ValueError("A reviewed release requires --metadata")
        cff = citation(version, metadata)
        doi = cff["doi"]
        files["CITATION.cff"] = yaml.safe_dump(cff, allow_unicode=True).encode()
    manifest = {
        "format": "packe-release/v1",
        "version": version,
        "edition": "candidate" if candidate else "reviewed",
        "source_commit": commit,
        "version_doi": doi,
        "entries": {rec["id"]: rec["revision"] for rec in records},
        "sha256": {name: sha256(data).hexdigest() for name, data in files.items()},
    }
    files["manifest.json"] = encode(manifest)
    return manifest, files


def write_zip(path, files):
    # Stored members avoid platform-dependent compression streams and timestamps.
    with ZipFile(path, "x") as archive:
        for name, data in sorted(files.items()):
            item = ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            item.create_system = 3
            item.external_attr = 0o100444 << 16
            archive.writestr(item, data)


def check(path, record):
    if digest(path) != record["archive_sha256"]:
        raise ValueError("Release SHA-256 differs from the version record")
    try:
        with ZipFile(path) as archive:
            manifest = json.loads(archive.read("manifest.json"))
            if manifest != {k: v for k, v in record.items() if k != "archive_sha256"}:
                raise ValueError("Unexpected release manifest")
            members = manifest["sha256"]
            if sorted(archive.namelist()) != sorted([*members, "manifest.json"]):
                raise ValueError("Unexpected, missing or duplicate release members")
            for name, expected in members.items():
                if sha256(archive.read(name)).hexdigest() != expected:
                    raise ValueError(f"Release member digest mismatch: {name}")
            catalogue = json.loads(archive.read("catalogue.json"))
            if {r["id"]: r["revision"] for r in catalogue} != manifest["entries"]:
                raise ValueError("Release inventory differs from catalogue")
            for entry in catalogue:
                root = f"problems/{entry['id']}/"
                if members[root + "reference.h5"] != entry["reference_sha256"]:
                    raise ValueError(f"{root}: wrong reference")
                for relative in ("problem.yaml", "README.md", "validation.json"):
                    if root + relative not in members:
                        raise ValueError(f"{root}: missing {relative}")
    except BadZipFile as error:
        raise ValueError("Invalid release archive") from error


def freeze(version, output, metadata=None, lock=False):
    manifest, files = assemble(version, metadata)
    output.mkdir(parents=True, exist_ok=True)
    archive = output / f"packe-{version}.zip"
    saved = ROOT / "releases" / f"{version}.json"
    if saved.exists():
        raise ValueError(f"Version {version} already frozen; use its source commit to reproduce it")
    write_zip(archive, files)
    record = {**manifest, "archive_sha256": digest(archive)}
    check(archive, record)
    archive.chmod(0o444)
    if lock:
        saved.parent.mkdir(exist_ok=True)
        with saved.open("xb") as f:
            f.write(encode(record))
    print(f"{archive}  SHA-256 {record['archive_sha256']}")
