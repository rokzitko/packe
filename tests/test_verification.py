"""Protect the connection between a case, its archive and external solver results."""

import json
import shutil
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np

from packe import sweep
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify


class SweepVerification(unittest.TestCase):
    def test_subpicounit_changes_to_resolution_exact_limits_and_sensitivity(self):
        for name, key, index in (
            ("kondo-005", "resolved/eta", 0),
            ("siam-008", "bethe/Gamma_chi", ()),
            ("siam-008", "uncertainty/thermo/Gamma_S_over_T", (0, 3)),
        ):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as work:
                problem = load_problem(PROBLEMS / name)
                path = shutil.copy(problem.directory / "reference.h5", work)
                with h5py.File(path, "r+") as h:
                    h[key][index] += 4e-13
                with self.assertRaisesRegex(ValueError, key):
                    sweep.verify(problem, path)


class Verification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.problem = load_problem(PROBLEMS / "siam-001")
        cls.path = cls.problem.directory / "reference.h5"
        cls.data = verify(cls.problem, cls.path)

    def test_saved_evaluation_matches_inputs(self):
        report = json.loads((self.problem.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], self.problem.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())

    def test_changed_reference_is_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            modified = Path(work) / "modified.h5"
            shutil.copyfile(self.path, modified)
            with h5py.File(modified, "r+") as f:
                # Preserve the fermionic reflection identity but reverse the spin assignment.
                f["green/up"][:] = f["green/down"][:]
            with self.assertRaisesRegex(ValueError, "green/up"):
                verify(self.problem, modified)

    def test_solver_table_requires_both_spins_and_matched_grid(self):
        up, down = self.data["green/up"], self.data["green/down"]
        rows = np.column_stack((self.data["green/omega"], up.real, up.imag, down.real, down.imag))
        corrupted = rows.copy()
        corrupted[10, 4] = np.nan
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "G.dat"
            for table in (rows, rows[50:]):
                np.savetxt(path, table)
                compare_table(path, self.data, SOLVER_ATOL)
            for bad in (rows[1:], rows[::-1], rows[:, [0, 3, 4, 1, 2]], corrupted):
                np.savetxt(path, bad)
                with self.assertRaises(ValueError):
                    compare_table(path, self.data, SOLVER_ATOL)
