"""Parity crossing, phase conventions and thermal weights of the superconducting atom."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
from mpmath import mp

from packe import junction
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify

CASE = load_problem(PROBLEMS / "sc-001")


class JunctionLimits(unittest.TestCase):
    def test_free_nambu_resolvent(self):
        data = junction.solve(replace(CASE.model, U="0", n_iw=3), 40)
        z = 1j * np.asarray(data["green/omega"], float)
        for phi, g in zip(np.linspace(0, np.pi, 7), data["green/nambu"]):
            eta = 0.32 + 0.24 * np.exp(1j * phi)
            bdg = np.array([[-0.2, -eta], [-eta.conjugate(), 0.2]])
            expected = np.linalg.inv(z[:, None, None] * np.eye(2) - bdg)
            np.testing.assert_allclose(np.asarray(g, complex), expected, atol=3e-15, rtol=0)

    def test_destructive_interference_at_particle_hole_symmetry(self):
        # R=0: both even states are degenerate and the dot is a Hubbard atom.
        model = replace(CASE.model, epsilon_d="-0.5", Gamma_L="0.24", n_iw=3)
        data = junction.solve(model, 40)
        z = 1j * np.asarray(data["green/omega"], float)
        self.assertEqual(data["local/pair"][-1], 0)
        self.assertEqual(data["local/current"][-1], 0)
        expected = (z / (z**2 - 0.25))[:, None, None] * np.eye(2)
        actual = np.asarray(data["green/nambu"][-1], complex)
        np.testing.assert_allclose(actual, expected, atol=3e-16, rtol=0)
        ed = junction.diagonalize(model)
        weights = np.asarray(data["spectral/weight"][-1], complex)
        np.testing.assert_allclose(ed["spectral/weight"][-1], weights, atol=1e-15, rtol=0)


class JunctionReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_archive_and_independent_diagonalization(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["nrg"]["runs"], 7)
        self.assertLessEqual(max(report["nrg"]["max_abs_error"].values()), SOLVER_ATOL)
        ed = junction.diagonalize(CASE.model)
        self.assertEqual(set(ed), set(report["ed_max_abs_error"]))
        for k, value in ed.items():
            np.testing.assert_allclose(value, self.data[k], atol=SOLVER_ATOL, rtol=0, err_msg=k)

    def test_threefold_crossing_and_zero_energy_weight(self):
        np.testing.assert_array_equal(np.sign(self.data["levels/gap"]), [1, 1, 1, 0, -1, -1, -1])
        np.testing.assert_array_equal(self.data["levels/energy"][3], [-0.2, -0.2, -0.2, 0.8])
        np.testing.assert_array_equal(self.data["spectral/omega"][3], [0, 0, 1, -1])
        p = 1 / (3 + np.exp(-20))
        zero = self.data["spectral/weight"][3, :2].sum(axis=0)
        np.testing.assert_allclose(zero, 2 * p * np.eye(2), atol=2e-16, rtol=0)
        self.assertAlmostEqual(self.data["thermo/S"][3], -np.log(p) + 20 * p * np.exp(-20), places=15)

    def test_thermodynamic_derivatives(self):
        # Independent trace: two odd states and the trace of the even 2x2 exponential.
        def log_z(phi, beta):
            R = mp.sqrt(mp.mpf("0.25") + mp.mpf("0.1536") * mp.cos(phi))
            return mp.log(2 * mp.exp(beta / 5) + 2 * mp.exp(-3 * beta / 10) * mp.cosh(beta * R))

        with mp.workdps(40):
            beta = mp.mpf(20)
            for j in range(7):
                phi = j * mp.pi / 6
                E = -mp.diff(log_z, (phi, beta), (0, 1))
                C = beta**2 * mp.diff(log_z, (phi, beta), (0, 2))
                F = -log_z(phi, beta) / beta
                current = -2 * mp.diff(log_z, (phi, beta), (1, 0)) / beta
                for key, value in (
                    ("thermo/E", E),
                    ("thermo/F", F),
                    ("thermo/C", C),
                    ("local/current", current),
                ):
                    self.assertLess(abs(self.data[key][j] - value), 1e-16, (key, j))

    def test_nambu_sum_rules(self):
        x, w = self.data["spectral/omega"], self.data["spectral/weight"]
        np.testing.assert_array_equal(w, w.conj().swapaxes(-1, -2))
        self.assertGreaterEqual(np.linalg.eigvalsh(w).min(), -2e-16)
        np.testing.assert_allclose(w.sum(axis=1) - np.eye(2), 0, atol=3e-16)
        n = self.data["local/n_d"] / 2
        pair = self.data["local/pair"]
        density = np.array([[n, pair], [pair.conj(), 1 - n]]).transpose(2, 0, 1)
        occupied = (w / (1 + np.exp(20 * x))[:, :, None, None]).sum(axis=1)
        np.testing.assert_allclose(occupied, density, atol=3e-16, rtol=0)
        a = -0.2 + n
        b = -self.data["phase/eta"] + pair
        moment = np.array([[a, b], [b.conj(), -a]]).transpose(2, 0, 1)
        np.testing.assert_allclose((x[:, :, None, None] * w).sum(axis=1), moment, atol=3e-16, rtol=0)
        g = self.data["green/nambu"]
        np.testing.assert_array_equal(g, g[:, ::-1].conj().swapaxes(-1, -2))

    def test_comparison_requires_signed_gap_and_ordered_nambu_matrix(self):
        phi, omega = self.data["phase/phi"], self.data["green/omega"]
        pair, current = self.data["local/pair"], self.data["local/current"]
        static = np.column_stack((phi, self.data["levels/gap"], pair.real, pair.imag, current))
        g = self.data["green/nambu"].reshape(-1, 4)
        grid = np.repeat(phi, len(omega)), np.tile(omega, len(phi))
        rows = np.column_stack((*grid, np.stack((g.real, g.imag), axis=2).reshape(-1, 8)))
        unsigned = static.copy()
        unsigned[:, 1] = abs(unsigned[:, 1])
        transposed = rows[:, [0, 1, 2, 3, 6, 7, 4, 5, 8, 9]]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "junction.dat"
            for table in (static, rows, rows[rows[:, 1] > 0]):
                np.savetxt(path, table)
                compare_table(path, self.data, SOLVER_ATOL)
            for bad in (unsigned, static[::-1], transposed, rows[1:], rows[::-1]):
                np.savetxt(path, bad)
                with self.assertRaises(ValueError):
                    compare_table(path, self.data, SOLVER_ATOL)
