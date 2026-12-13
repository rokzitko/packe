import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from packe import release
from packe.reference import PROBLEMS


class PrivateEdition(unittest.TestCase):
    def test_version_gate_and_reproducibility(self):
        root = PROBLEMS / "atom-001"
        files = {f"problems/atom-001/{p.name}": p.read_bytes() for p in root.iterdir() if p.is_file()}
        with (
            patch.object(release, "sources", return_value=("1" * 40, files)),
            patch.object(release, "PROBLEMS") as problems,
        ):
            problems.glob.return_value = [root / "problem.yaml"]
            with self.assertRaisesRegex(ValueError, "incomplete scientific review"):
                release.assemble("1.0.0")
            manifest, files = release.assemble("0.1.0-rc.1")
        self.assertIsNone(manifest["version_doi"])
        with tempfile.TemporaryDirectory() as work:
            a, b = Path(work) / "a.zip", Path(work) / "b.zip"
            release.write_zip(a, files)
            release.write_zip(b, dict(reversed(files.items())))
            record = {**manifest, "archive_sha256": release.digest(a)}
            release.check(b, record)
            with self.assertRaises(FileExistsError):
                release.write_zip(a, files)
            with b.open("ab") as f:
                f.write(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                release.check(b, record)

    def test_no_local_material(self):
        for name in ("runs/log.py", ".git/config", "problems/atom-001/notes.md", "runs/site/index.html"):
            self.assertIsNone(release.MEMBER.fullmatch(name))
