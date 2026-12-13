"""Spin multiplets, orbital coherence and spectral checks for the Kanamori dimer."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from math import fsum
from pathlib import Path

import numpy as np

from packe import hund, triqs
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify

CASE = load_problem(PROBLEMS / "hund-001")


class DimerLimits(unittest.TestCase):
    def test_free_shared_bath(self):
        data = hund.solve(replace(CASE.model, U="0", J="0", n_iw=3), 40)
        h = np.array([[0, -0.2, 1, 1], [-0.2, 0.1, 1, 1], [1, 1, 0.27, 0], [1, 1, 0, -0.4]])
        z = 1j * np.asarray(data["green/omega"], float)
        expected = np.linalg.inv(z[:, None, None] * np.eye(4) - h)[:, :2, :2]
        for spin in ("up", "down"):
            actual = np.asarray(data[f"green/{spin}"], complex)
            np.testing.assert_allclose(actual, expected, atol=1e-15, rtol=0)
        F = -2 * np.logaddexp(0, -5 * np.linalg.eigvalsh(h)).sum() / 5
        self.assertAlmostEqual(float(data["thermo/F"]), F, places=13)

    def test_isolated_kanamori_multiplets(self):
        model = replace(CASE.model, epsilon=("0", "0"), t="0", V=("0", "0"), n_iw=1)
        data = hund.solve(model, 40)
        # Two electrons: a triplet at U-3J, two singlets at U-J and one at U+J.
        levels = np.repeat([0, 0.4, 0.8, 1.2, 2, 4], [5, 3, 2, 1, 4, 1])
        Z = np.exp(-5 * levels).sum()
        bath = 2 * np.logaddexp(0, -5 * np.array([0.27, -0.4])).sum()
        self.assertAlmostEqual(float(data["thermo/F"]), -(np.log(Z) + bath) / 5, places=14)
        dot = 0.75 * (np.exp(-2) - np.exp(-4)) / Z
        pair = (np.exp(-6) - np.exp(-4)) / Z
        self.assertAlmostEqual(float(data["local/spin_dot"]), dot, places=15)
        self.assertAlmostEqual(float(data["local/pair_hop"]), pair, places=15)
        self.assertLess(abs(data["green/up"][1][0][1]), 1e-30)


class DimerReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_report_and_cutoff_diagnostic(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        self.assertEqual(report["nrg"]["states"], 256)
        self.assertLessEqual(max(report["nrg"]["max_abs_error"].values()), SOLVER_ATOL)
        solvers = report["triqs"]["solvers"]
        for name in ("atomdiag", "pyed"):
            self.assertLessEqual(max(solvers[name]["max_abs_error"].values()), SOLVER_ATOL)
        self.assertFalse(solvers["pomerol"]["within_tolerance"])
        for spin in ("up", "down"):
            cutoff = solvers["pomerol"]["cutoff_diagnostic"][spin]
            self.assertLessEqual(cutoff["max_abs_error"], SOLVER_ATOL)
            w = self.data[f"spectral/{spin}/weight"]
            np.testing.assert_array_equal((abs(w) > 1e-8).sum(axis=0), cutoff["retained"])

    def test_total_spin_and_transition_labels(self):
        energy, u, d, s = (self.data[f"levels/{k}"] for k in ("energy", "N_up", "N_down", "two_S"))
        np.testing.assert_array_equal(np.bincount(s), [42, 96, 81, 32, 5])
        np.testing.assert_array_equal(energy[s == 4], 0.37)  # all sites singly occupied, maximal spin
        for e in np.unique(energy):
            mask = energy == e
            two_s = s[mask][0]
            np.testing.assert_array_equal(s[mask], two_s)
            np.testing.assert_array_equal((u - d)[mask], np.arange(-two_s, two_s + 1, 2))
        for spin, dn in (("up", u), ("down", d)):
            allowed = (np.subtract.outer(dn, dn) == -1) & (np.subtract.outer(u + d, u + d) == -1)
            self.assertEqual(allowed.sum(), 3920)
            allowed &= abs(np.subtract.outer(s, s)) == 1
            states = self.data[f"spectral/{spin}/states"]
            np.testing.assert_array_equal(states, np.argwhere(allowed))
            a, b = states.T
            x = self.data[f"spectral/{spin}/omega"]
            np.testing.assert_allclose(energy[b] - energy[a], x, atol=2e-15, rtol=0)

    def test_matrix_residues_and_equal_time_correlators(self):
        n0, n1, k = (self.data[f"local/{key}"] for key in ("n_0", "n_1", "hop"))
        rho = np.array([[n0 / 2, k / 4], [k / 4, n1 / 2]])
        moment = np.array([[0, -0.2], [-0.2, 0.1]]) + (n0 + n1) * np.eye(2) / 2  # U = 5J
        omega = self.data["green/omega"]
        np.testing.assert_array_equal(self.data["green/up"], self.data["green/down"])
        for spin in ("up", "down"):
            g = self.data[f"green/{spin}"]
            x, w = (self.data[f"spectral/{spin}/{key}"] for key in ("omega", "weight"))
            np.testing.assert_array_equal(w, w.transpose(0, 2, 1))
            self.assertTrue(np.all(w[:, 0, 0] > 0) and np.all(w[:, 1, 1] > 0))
            np.testing.assert_allclose(w[:, 0, 0] * w[:, 1, 1], w[:, 0, 1] ** 2, rtol=6e-16, atol=0)
            for i, j in np.ndindex(2, 2):
                a = w[:, i, j]
                self.assertAlmostEqual(fsum(a), int(i == j), places=15)
                self.assertAlmostEqual(fsum(a * x), moment[i, j], places=15)
                self.assertAlmostEqual(fsum(a / (1 + np.exp(5 * x))), rho[i, j], places=15)
                reconstructed = (a / (1j * omega[:, None] - x)).sum(axis=1)
                np.testing.assert_allclose(reconstructed, g[:, i, j], atol=1e-15, rtol=0)

    def test_interaction_energy_from_removal_spectrum(self):
        # Sum <d^dagger [d,K]> over both spins and orbitals. Each quartic term
        # enters twice and each real hybridization bond contributes half its energy.
        x, w = (self.data[f"spectral/up/{key}"] for key in ("omega", "weight"))
        f = 1 / (1 + np.exp(5 * x))
        removal = 2 * fsum(f * x * w.trace(axis1=1, axis2=2))
        # G_bd(z) = V G_dd(z)/(z-E_j); each row of V is (1,1).
        hybridization = 0
        for e in (0.27, -0.4):
            hybridization += 4 * fsum((f - 1 / (1 + np.exp(5 * e))) / (x - e) * w.sum(axis=(1, 2)))
        one_body = 0.1 * self.data["local/n_1"] - 0.2 * self.data["local/hop"]
        interaction = (
            self.data["local/double_0"]
            + self.data["local/double_1"]
            + 0.5 * self.data["local/density"]
            - 0.4 * self.data["local/spin_dot"]
            + 0.2 * self.data["local/pair_hop"]
        )
        self.assertAlmostEqual(removal, one_body + 2 * interaction + hybridization / 2, places=14)

    def test_comparison_requires_both_matrices(self):
        g = np.stack((self.data["green/up"], self.data["green/down"]), axis=1)
        pairs = np.stack((g.real, g.imag), axis=-1).reshape(len(g), 16)
        rows = np.column_stack((self.data["green/omega"], pairs))
        flipped, missing = rows.copy(), rows.copy()
        flipped[:, 11:15] *= -1  # change only the down-spin interorbital elements
        missing[50, 8] = np.nan
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "dimer.dat"
            for table in (rows, rows[50:]):
                np.savetxt(path, table)
                compare_table(path, self.data, SOLVER_ATOL)
            for bad in (rows[:, :9], rows[1:], rows[::-1], flipped, missing):
                np.savetxt(path, bad)
                with self.assertRaises(ValueError):
                    compare_table(path, self.data, SOLVER_ATOL)


class MatrixCutoff(unittest.TestCase):
    def test_absolute_coefficient_before_combining_equal_poles(self):
        w = np.array([[[1, -2e-8], [-2e-8, 4e-16]], [[1e-8, 1e-8], [1e-8, 1e-8]]])
        omega = np.array([-1, 1])
        data = {"green/omega": omega, "spectral/up/weight": w, "spectral/up/omega": np.ones(2)}
        cut = np.array([[1, -2e-8], [-2e-8, 0]]) / (1j * omega[:, None, None] - 1)
        result = triqs._cutoff_diagnostic(data, "up", cut)
        self.assertEqual(result["retained"], [[1, 1], [1, 0]])
        self.assertEqual(result["omitted_weight"][1][0], 1e-8)
