"""Analytical limits and consistency checks for the continuum entries."""

import json
import shutil
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np

from packe import continuum, siam, thermo
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, load_problem

CASE = load_problem(PROBLEMS / "siam-002")
KONDO = load_problem(PROBLEMS / "kondo-001")


class ShellPhysics(unittest.TestCase):
    def test_decoupled_atom_and_free_site(self):
        # With one spin-degenerate bath orbital at zero energy the host trace
        # adds ln(4) and 1/8; only singly occupied impurity states carry spin.
        for T in (0.001, 0.05, 0.25):
            x = 0.05 / T
            p = 1 / (1 + np.exp(-x))
            S = np.log(2 * (1 + np.exp(-x))) + (1 - p) * x
            expected = (S + np.log(4), p / 4 + 1 / 8)
            np.testing.assert_allclose(thermo.dimer(0.1, 0, T), expected, atol=1e-14, rtol=0)

    def test_noninteracting_dimer(self):
        for gamma in (0, 0.01, 0.4):
            v = np.sqrt(2 * gamma / np.pi)
            for T in (0.01, 0.5):
                result = thermo.dimer(0, gamma, T)
                np.testing.assert_allclose(result, thermo.host([v], T), atol=1e-14, rtol=0)

    def test_unshifted_wilson_chain(self):
        for problem in (CASE, KONDO):
            for case in continuum.study(problem.model).series:
                L = case.Lambda
                nmax = case.nmax(problem.model)
                n = np.arange(nmax + 1)
                c = (1 - 1 / L) / np.log(L)
                exact = c * L ** (-n / 2) * (1 - L ** (-n - 1))
                exact /= np.sqrt((1 - L ** (-2 * n - 1)) * (1 - L ** (-2 * n - 3)))
                np.testing.assert_allclose(thermo.hoppings(L, 1, nmax), exact, atol=0, rtol=1e-13)

    def test_twist_pairs_match_at_opposite_parity(self):
        for problem in (CASE, KONDO):
            model = problem.model
            for case in continuum.study(model).series:
                for z in continuum.TWISTS[:4]:
                    a, beta = case.schedule(model, z)
                    b, other = case.schedule(model, z + 0.5)
                    np.testing.assert_array_equal(a, b + 1)
                    self.assertEqual(beta, other)
                    self.assertTrue(b[0] > 0 and a[-1] <= case.nmax(model))


class ContinuumReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data, cls.study, _ = continuum.verify(CASE, cls.path)

    def test_interacting_first_iteration_against_star_ed(self):
        # Diagonalize the f0-f1 bond: energies +/- xi0, amplitudes V/sqrt(2).
        with h5py.File(self.path, "r") as f:
            t = f["shells/primary/xi"][-1, 0]
            T, S, Tchi = f["shells/primary/SIAM"][-1, 1]
        v = str(np.sqrt(0.01 / np.pi))
        star = siam.Star("-0.05", "0.1", "0", (str(-t), str(t)), (v, v), str(1 / T), 1)
        values = siam.solve(star, 40)
        energies = np.asarray(values["levels/energy"], float)
        sz = (np.array(values["levels/N_up"]) - np.array(values["levels/N_down"])) / 2
        weights = np.exp(-energies / T)
        self.assertAlmostEqual(S, float(values["thermo/S"]), places=13)
        self.assertAlmostEqual(Tchi, weights @ (sz**2) / weights.sum(), places=13)

    def test_archive_matches_report(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(self.study["runs"], report["study"]["runs"])

    def test_altered_archive_is_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            modified = Path(work) / "modified.h5"
            for key, index, change, message in (
                ("uncertainty/S_imp", 0, 0.1, "uncertainty/S_imp"),
                ("thermo/T", -1, 1e-15, "T/T_expected"),
                ("shells/primary/CLEAN", (0, 1, 1), 0.01, "digest"),
            ):
                with self.subTest(key=key):
                    shutil.copyfile(self.path, modified)
                    with h5py.File(modified, "r+") as f:
                        f[key][index] += change
                    with self.assertRaisesRegex(ValueError, message):
                        continuum.verify(CASE, modified)

    def test_compare_temperature_and_susceptibility_conventions(self):
        T, S, Tchi = (self.data[f"thermo/{key}"] for key in ("T", "S_imp", "Tchi_imp"))
        with tempfile.TemporaryDirectory() as work:
            table = Path(work) / "thermo.dat"
            np.savetxt(table, np.column_stack((T, S, Tchi)))
            compare_table(table, self.data, 1e-12)
            for wrong in ((T, S, Tchi / T), (T[::-1], S[::-1], Tchi[::-1])):
                np.savetxt(table, np.column_stack(wrong))
                with self.assertRaises(ValueError):
                    compare_table(table, self.data, 1e-12)
