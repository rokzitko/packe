"""Continuum line shapes, causal resolution and two-channel electron scattering."""

import json
import shutil
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np
import yaml
from mpmath import mp

from packe import flat, spectra
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, Dynamics, load_problem, verify

FREE, SIAM, KONDO = (load_problem(PROBLEMS / name) for name in ("rlm-001", "siam-003", "kondo-002"))


class PhysicalLimits(unittest.TestCase):
    def test_retarded_log_gaussian_principal_value(self):
        # At the geometric center x=w the t and -t integrands sum to 1/w.
        alpha = 0.2
        w = np.exp(alpha**2 / 4)
        even, odd = spectra._rim_kernel((w,), alpha)
        branch = ((even + odd) / 2)[0, -spectra.LOG_MIN]
        self.assertAlmostEqual(w * branch.real, 0.5, places=12)
        self.assertAlmostEqual(w * branch.imag, -np.sqrt(np.pi) / alpha, places=12)

    def test_matched_hamiltonians(self):
        si = load_problem(PROBLEMS / "siam-002").model
        self.assertEqual((SIAM.model.band.Gamma, SIAM.model.band.U), (si.Gamma, si.U))
        self.assertEqual(FREE.model.band.Gamma, si.Gamma)
        self.assertEqual(KONDO.model.band.J, load_problem(PROBLEMS / "kondo-001").model.J)
        self.assertEqual(FREE.model.spectral_grid[2:], SIAM.model.spectral_grid)
        self.assertEqual(FREE.model.eta_over_omega, SIAM.model.eta_over_omega)

    def test_invalid_models_and_grids(self):
        for problem, changes in (
            (FREE, [{"U": "0.1"}, {"T": "0"}, {"spectral_grid": []}, {"spectral_grid": ["0"]}]),
            (SIAM, [{"epsilon_d": "0"}, {"eta_over_omega": "0"}, {"spectral_grid": ["0.1", "0.1"]}]),
            (KONDO, [{"channels": "1"}, {"potential": "1"}, {"temperature_indices": ["1"]}]),
        ):
            spec = yaml.load(problem.specification, Loader=yaml.BaseLoader)
            for change in changes:
                with self.subTest(change=change), self.assertRaises(ValueError):
                    Dynamics.from_parameters(spec["model"], spec["parameters"] | change)

    def test_kernel_area_and_constant_density(self):
        # Integrate in log energy: both the d(omega) and d(epsilon) sums are one.
        x = np.linspace(-6, 6, 2001)
        de = np.exp(x) * (x[1] - x[0])
        for width in (0.14, 0.2, 0.4):
            area = de @ spectra.kernel(np.exp(x), np.array([0.75]), width)[:, 0]
            flat_density = spectra.kernel(np.array([0.75]), np.exp(x), width)[0] @ de
            self.assertAlmostEqual(area, 1, places=12)
            self.assertAlmostEqual(flat_density, 1, places=12)

    def test_hubbard_atom_self_energy(self):
        # An isolated symmetric atom with U=0.2 has two exact lines at +/-0.1.
        model = replace(SIAM.model, band=replace(SIAM.model.band, U="0.2"))
        mass = np.zeros((1, 2, len(spectra.ENERGY)))
        mass[:, :, np.argmin(abs(spectra.ENERGY - 0.1))] = 0.5
        rows = {
            "dd": mass,
            "BB": mass / 4,
            "Bd": mass * np.array([0.5, -0.5])[None, :, None],
            "mats_spin": np.zeros((1, 2)),
        }
        w = np.array([0.001, 0.1, 0.25])
        z = w * (1 + 0.3j)
        result = spectra._resolved(model, rows, w)
        np.testing.assert_allclose(result["resolved/G"][0], z / (z**2 - 0.01), rtol=1e-12)
        np.testing.assert_allclose(result["resolved/Sigma"][0], 0.1 + 0.01 / z, rtol=1e-12)

    def test_exchange_vertex_normalization(self):
        # At infinite T, 4 T times the transport integral is the anticommutator.
        T = 1e10
        J = 0.4
        np.testing.assert_allclose(4 * T * spectra.kondo_seed(J, T), [1, 3 * J**2 / 16], rtol=1e-10)
        for t in (0.1, 1):
            np.testing.assert_allclose(spectra.kondo_seed(0, t), [1 / (4 * t), 0], atol=1e-15)


class ResonantLevel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = verify(FREE, FREE.directory / "reference.h5")

    def test_thermal_bubble_and_bath_integral(self):
        for key, value in flat.quadrature(FREE.model).items():
            np.testing.assert_allclose(value, self.data[key], rtol=0, atol=SOLVER_ATOL)
        w = self.data["spectral/omega"]
        g = self.data["spectral/G_ret"]
        np.testing.assert_allclose(-g.imag / np.pi, self.data["spectral/A"], rtol=5e-16)
        # At omega,T << Gamma the positive-frequency spin density is omega A(0)^2/2.
        limit = 0.5 / (np.pi * 0.01) ** 2
        self.assertLess(abs(self.data["spin/B"][0] / (w[0] * limit) - 1), 1e-8)

    def test_finite_band_moments_and_edge_pole(self):
        with mp.workdps(180):
            delta, residue = flat._edge(mp.mpf("0.01"))
            pole = 1 + delta
            self.assertLess(abs(pole - mp.log((pole + 1) / (pole - 1)) / (100 * mp.pi)), 1e-40)
            self.assertEqual(float(residue), self.data["poles/residue"])
            self.assertEqual(float(delta), self.data["poles/offset"])
            self.assertGreater(float(delta), 0)
        # x=tanh(u) resolves the integrable logarithmic edge without evaluating at x=1.
        with mp.workdps(30):
            g = mp.mpf("0.01")

            def moment(u, n):
                x = mp.tanh(u)
                return 2 * x**n * g / (mp.pi * ((x - 2 * g * u / mp.pi) ** 2 + g**2) * mp.cosh(u) ** 2)

            for n, expected in ((0, 1), (2, 2 * g / mp.pi)):
                value = mp.quad(lambda u, n=n: moment(u, n), [0, g, 1, 10, 40]) + 2 * residue * pole**n
                self.assertLess(abs(value - expected), mp.mpf("1e-25"))

    def test_calibration_identifies_low_frequency_bias(self):
        report = json.loads((FREE.directory / "validation.json").read_text())
        self.assertEqual(
            report["reference_sha256"],
            sha256((FREE.directory / "reference.h5").read_bytes()).hexdigest(),
        )
        curves = report["nrg"]["calibration"]
        self.assertGreater(curves["spin/B"]["relative_error"][0], 0.5)
        self.assertLess(max(curves["spin/B"]["relative_error"][2:]), 0.05)
        for key in ("spectral/A", "spin/B"):
            self.assertTrue(curves[key]["outside_unscaled_estimate"])
            self.assertEqual(curves[key]["outside_estimate"], [])


class InteractingSpectra(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.siam, cls.anderson, _ = spectra.verify(SIAM, SIAM.directory / "reference.h5")
        cls.kondo, cls.scattering, _ = spectra.verify(KONDO, KONDO.directory / "reference.h5")

    def test_independent_spin_and_single_particle_limits(self):
        a = self.siam
        self.assertLess(abs(np.pi * 0.01 * a["spectral/A"][0] - 1), 0.03)
        self.assertTrue(np.all(a["resolved/Sigma"].imag < 0))
        self.assertTrue(np.all(a["resolved/G"].imag < 0))
        self.assertTrue(450 < a["spin/chi_static"] < 550)
        self.assertTrue(np.all(a["spin/B"] > 0))

    def test_real_axis_dyson_reconstruction(self):
        a = self.siam
        self.assertTrue(np.all(a["spectral/Sigma"].imag < 0))
        w = a["spectral/omega"]
        bath = 0.01 * (np.log((1 + w) / (1 - w)) / np.pi - 1j)
        g = 1 / (w + 0.05 - bath - a["spectral/Sigma"])
        np.testing.assert_allclose(-g.imag / np.pi, a["diagnostics/A_from_mean_Sigma"], rtol=1e-13)
        i = np.searchsorted(w, 0.05)
        self.assertLess(a["uncertainty/spectral/A_dyson"][i], a["uncertainty/spectral/A"][i] / 2)

    def test_half_unitary_scattering_and_leading_correction(self):
        d = self.kondo
        x, y = d["transport/X"], d["transport/Y"]
        self.assertEqual(d["limits/S_one"], 0)
        self.assertEqual(d["limits/Y"], 0.5)
        self.assertLess(abs(1 - 2 * y[-1]), 0.001)
        self.assertLess(abs(x[-1] + y[-1] - 1), 0.001)
        # Differences remove a constant numerical offset. A decade in T gives sqrt(10).
        ratio = (y[-5] - y[-7]) / (y[-3] - y[-5])
        self.assertLess(abs(ratio / np.sqrt(10) - 1), 0.05)

    def test_provenance_and_corruption(self):
        for case, study in ((SIAM, self.anderson), (KONDO, self.scattering)):
            report = json.loads((case.directory / "validation.json").read_text())
            digest = sha256((case.directory / "reference.h5").read_bytes()).hexdigest()
            self.assertEqual(report["reference_sha256"], digest)
            self.assertEqual(report["problem_sha256"], case.digest)
            self.assertEqual(report["study"]["runs"], study["runs"])
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "modified.h5"
            for key, index in (
                ("native/primary/vertex", (0, 0, 100)),
                ("transport/T", -1),
                ("uncertainty/spectral/Y", 0),
            ):
                with self.subTest(key=key):
                    shutil.copyfile(KONDO.directory / "reference.h5", path)
                    with h5py.File(path, "r+") as archive:
                        archive[key][index] += 1e-5
                    with self.assertRaises(ValueError):
                        spectra.verify(KONDO, path)

    def test_solver_tables_require_matching_resolution_and_grid(self):
        a, k = self.siam, self.kondo
        w, eta = a["spectral/omega"], a["resolved/eta"]
        g, sigma = a["resolved/G"], a["resolved/Sigma"]
        rim = a["spectral/Sigma"]
        tables = [
            (a, [w, a["spectral/A"]]),
            (a, [w, a["spectral/A"], a["spin/B"]]),
            (a, [w, a["spectral/A"], a["spectral/A_dyson"], rim.real, rim.imag]),
            (a, [w, eta, g.real, g.imag]),
            (a, [w, eta, g.real, g.imag, sigma.real, sigma.imag]),
            (k, [k["spectral/omega"], k["spectral/X"], k["spectral/Y"]]),
            (k, [k["transport/T"], k["transport/X"], k["transport/Y"]]),
        ]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "solver.dat"
            for data, columns in tables:
                rows = np.column_stack(columns)
                np.savetxt(path, rows)
                compare_table(path, data, SOLVER_ATOL)
                for axis in (0, 1) if len(columns) in (4, 6) else (0,):
                    changed = rows.copy()
                    changed[0, axis] *= 1 + 1e-8
                    np.savetxt(path, changed)
                    with self.assertRaises(ValueError):
                        compare_table(path, data, 1)
