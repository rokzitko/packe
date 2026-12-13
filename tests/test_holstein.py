"""Vibrational sidebands, the conserved charge mode and bare oscillator convergence."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
from mpmath import mp

from packe import holstein
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify

CASE = load_problem(PROBLEMS / "holstein-001")


class AtomicLimits(unittest.TestCase):
    def test_decoupled_hubbard_atom_and_oscillator(self):
        data = holstein.solve(replace(CASE.model, g="0", max_sideband=0, n_iw=3), 40)
        p = np.exp(-12 * np.array([0, -0.33, -0.33, -0.06]))
        opposite = (p[2] + p[3]) / p.sum()
        z = 1j * np.asarray(data["green/omega"], float)
        exact = (1 - opposite) / (z + 0.33) + opposite / (z - 0.27)
        np.testing.assert_allclose(np.asarray(data["green/up"], complex), exact, atol=1e-15, rtol=0)
        self.assertEqual(data["spectral/factor"], [1])
        self.assertEqual(data["spectral/tail_bound"], 0)
        self.assertEqual(data["local/Xq"], 0)
        self.assertEqual(data["phonon/chi"][0], 8)
        self.assertAlmostEqual(float(data["local/n_ph"]), 1 / np.expm1(3), places=15)

    def test_zero_effective_interaction_and_coincident_poles(self):
        model = replace(CASE.model, U="0.72", epsilon_d="-0.36", n_iw=2)
        for digits in (40, 80):
            data = holstein.solve(model, digits)
            self.assertEqual(data["levels/probability"], [0.25] * 4)
            self.assertEqual(data["local/X"], 0)
            self.assertEqual(data["spectral/omega"][0], data["spectral/omega"][1])
            self.assertEqual(data["spectral/omega"][0][40], 0)
            self.assertEqual(data["green/up"][2].real, 0)

    def test_insufficient_sideband_range(self):
        with self.assertRaisesRegex(ValueError, "sideband range"):
            holstein.solve(replace(CASE.model, max_sideband=8), 40)

    def test_imaginary_time_transform_and_tail_bound(self):
        # Fourier transform the unsummed oscillator exponential directly.
        with mp.workdps(60):
            data = holstein.solve(replace(CASE.model, n_iw=3), 60)
            bound = data["spectral/tail_bound"]
            missing = 1 - mp.fsum(w for row in data["spectral/weight"] for w in row)
            self.assertTrue(0 < missing < bound < mp.mpf("1.18e-42"))
            bose = 1 / mp.expm1(3)
            p0, p1 = data["levels/probability"][:2]

            def green(t):
                cloud = (1 + bose) * mp.expm1(-t / 4) + bose * mp.expm1(t / 4)
                bare = p0 * mp.exp(-3 * t / 100) + p1 * mp.exp(9 * t / 100)
                return -bare * mp.exp(mp.mpf("1.44") * cloud)

            for i in (3, 5):
                w = data["green/omega"][i]
                exact = mp.quad(lambda t, w=w: mp.expj(w * t) * green(t), [0, 12])
                self.assertLess(abs(data["green/up"][i] - exact), bound / w)


class HolsteinReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_archive_and_native_convergence(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        runs = report["nrg"]["convergence"]
        self.assertEqual(tuple(r["max_phonon"] for r in runs), holstein.CUTOFFS)
        for run in runs:
            self.assertEqual(run["states"], 64 * (run["max_phonon"] + 1))
            self.assertLessEqual(run["matched_spectrum_max_abs_error"], SOLVER_ATOL)
            self.assertLessEqual(run["matched_observables_max_abs_error"], SOLVER_ATOL)
        self.assertLessEqual(max(runs[-1]["max_abs_error"].values()), SOLVER_ATOL)
        self.assertGreater(runs[0]["max_abs_error"]["phonon/chi"], 0.1)

    def test_bare_basis_lehmann_sums(self):
        _, values = holstein.diagonalize(CASE.model, holstein.CUTOFFS[-1])
        for key, actual in values.items():
            np.testing.assert_allclose(actual, self.data[key], rtol=0, atol=SOLVER_ATOL, err_msg=key)
        # A reversal of g reflects X but preserves electronic observables.
        _, reflected = holstein.diagonalize(replace(CASE.model, g="-0.3"), holstein.CUTOFFS[-1])
        for key, actual in reflected.items():
            sign = -1 if key in ("local/X", "local/Xq") else 1
            np.testing.assert_allclose(
                actual, sign * self.data[key], rtol=0, atol=SOLVER_ATOL, err_msg=key
            )

    def test_sideband_balance_and_occupation(self):
        c = self.data["spectral/factor"]
        np.testing.assert_allclose(c[39::-1], c[41:] * np.exp(-3 * np.arange(1, 41)), rtol=5e-16, atol=0)
        x, w = (self.data[f"spectral/{k}"].ravel() for k in ("omega", "weight"))
        self.assertTrue(np.all(w > 0))
        self.assertAlmostEqual(w.sum(), 1, places=15)
        self.assertAlmostEqual((w / (1 + np.exp(12 * x))).sum(), self.data["local/n_d"] / 2, places=15)
        z = 1j * self.data["green/omega"]
        reconstructed = (w / (z[:, None] - x)).sum(axis=1)
        np.testing.assert_allclose(reconstructed, self.data["green/up"], rtol=0, atol=1e-15)

    def test_connected_static_response_to_force(self):
        # Complete the square in K - h X before taking the thermal derivatives.
        def log_z(h):
            def energy(n):
                force = mp.mpf("0.3") * (n - 1) - h
                return -mp.mpf("0.33") * n + mp.mpf("0.6") * (n == 2) - 4 * force**2

            return mp.log(mp.fsum(mp.exp(-12 * energy(n)) for n in (0, 1, 1, 2))) - mp.log1p(-mp.exp(-3))

        with mp.workdps(40):
            self.assertEqual(self.data["local/X"], float(mp.diff(log_z, 0) / 12))
            self.assertEqual(self.data["phonon/chi"][0], float(mp.diff(log_z, 0, 2) / 12))
        nu = np.arange(1, 50) * np.pi / 6
        expected = 0.5 / (0.25**2 + nu**2)
        np.testing.assert_allclose(self.data["phonon/chi"][1:], expected, rtol=1e-15, atol=0)

    def test_comparison_requires_connected_zero_mode(self):
        chi = self.data["phonon/chi"]
        table = np.column_stack((self.data["phonon/omega"], chi, np.zeros_like(chi)))
        disconnected, dynamic, nonfinite = table.copy(), table.copy(), table.copy()
        disconnected[0, 1] += 12 * self.data["local/X"] ** 2
        dynamic[0, 1] = 8
        nonfinite[-1, 2] = np.nan
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "chi.dat"
            np.savetxt(path, table)
            compare_table(path, self.data, SOLVER_ATOL)
            for bad in (disconnected, dynamic, nonfinite, table[1:], table[::-1]):
                np.savetxt(path, bad)
                with self.assertRaises(ValueError):
                    compare_table(path, self.data, SOLVER_ATOL)
