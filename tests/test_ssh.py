"""Edge-state counting, local Kubo response and open-chain checks."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np
import yaml
from mpmath import mp

from packe import nrg, ssh
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify

CASE = load_problem(PROBLEMS / "ssh-001")


class SSHLimits(unittest.TestCase):
    def test_subgap_regime_and_grids(self):
        parameters = yaml.load(CASE.specification, Loader=yaml.BaseLoader)["parameters"]
        for change in (
            {"weak": "0.5", "strong": "0.5"},
            {"weak": "0.1"},
            {"V": "0"},
            {"V": "0.5"},
            {"U": "1"},
            {"spectral_grid": ["0.5"]},
            {"spectral_grid": ["0.6", "0.6"]},
            {"temperatures": ["0.05", "1"]},
            {"temperatures": ["1", "0.1"]},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                ssh.SSH.from_parameters(parameters | change)

    def test_thermal_limits(self):
        model = replace(CASE.model, temperatures=("1e6", "0.05", "1e-12"), n_iw=1)
        with mp.workdps(45):
            d = ssh.solve(model, 45)
            high = mp.mpf(model.temperatures[0])
            # The leading high-T corrections follow from the two bonds
            # in Tr H^2 (one hopping and its adjoint) and the local bubble.
            for name, limit, divisor in zip(ssh.THERMAL, (mp.log(4), 1 / 8, 1 / 8), (2, 16, 48)):
                for i, row in enumerate(d[f"thermo/{name}"]):
                    coefficient = (limit - row[0]) * high**2
                    self.assertLess(abs(coefficient - mp.mpf(model.V) ** 2 / divisor), 1e-14)
                    self.assertLess(abs(row[-1] - d[f"limits/{name}"][i]), 1e-12)
            self.assertEqual(d["limits/S_imp"], [-mp.log(4), mp.log(4)])
            self.assertEqual(d["limits/Tchi_imp"], [-1 / 8, 1 / 8])
            self.assertEqual(d["limits/Tchi_loc"][0], 0)
            self.assertLess(abs(d["limits/Tchi_loc"][1] - mp.mpf(8) / 81), 1e-43)

    def test_far_end_and_zero_mode(self):
        # With V equal to the weak bond, adding the dot at the strong
        # end makes exactly the other host with one more site.
        for m in (1, 2, 3, 10):
            count = 2 * m
            weak = ssh.open_chain(CASE.model, 0, count + 1)
            strong = ssh.open_chain(CASE.model, 1, count)
            z = (1 - 1 / 9) / (1 - (1 / 9) ** (m + 1))
            self.assertAlmostEqual(weak["bath/edge_weight"], z, places=14)
            self.assertAlmostEqual(strong["poles/weight"][0], z, places=14)
        for i in (0, 1):
            with self.assertRaisesRegex(ValueError, "distant end"):
                ssh.open_chain(CASE.model, i, 4 + i)


class SSHReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_host_subtraction_and_long_chains(self):
        d = self.data
        for lengths in ((49, 50), ssh.LONG_CHAINS):
            for key, actual in ssh.diagonalize(CASE.model, lengths).items():
                np.testing.assert_allclose(actual, d[key], rtol=0, atol=SOLVER_ATOL, err_msg=key)
        j = CASE.model.thermal_index
        self.assertLess(d["thermo/S_imp"][0, j], -1)
        self.assertLess(d["thermo/Tchi_imp"][0, j], 0)
        self.assertGreater(d["thermo/S_imp"][1, j], 1)
        self.assertTrue(np.all(d["thermo/Tchi_loc"] > 0))
        np.testing.assert_allclose(d["spin/chi"][:, 0], d["thermo/Tchi_loc"][:, j] * 20, rtol=1e-15)

    def test_boundary_spectral_measure(self):
        d = self.data
        np.testing.assert_array_equal(d["bath/edge_weight"], [8 / 9, 0])
        np.testing.assert_array_equal(d["poles/termination"], [0, 0, 1])
        np.testing.assert_array_equal(d["poles/omega"], np.sqrt(14) / 16 * np.array([-1, 1, 0]))
        np.testing.assert_array_equal(d["poles/weight"], [55 / 112, 55 / 112, 8 / 9])
        np.testing.assert_array_equal(d["green/up"][1] / 16, d["green/Delta"][0])
        x = d["spectral/omega"]
        for i, (a, b) in enumerate(((0.25, 0.75), (0.75, 0.25))):
            k = np.arccos((a * a + b * b - x * x) / (2 * a * b))
            surface = (1 - (a / b) * np.exp(1j * k)) / x
            green = 1 / (x - surface / 16)
            np.testing.assert_allclose(-surface.imag / 16, d["spectral/Gamma"][i], rtol=0, atol=1e-14)
            np.testing.assert_allclose(green, d["spectral/G_ret"][i], rtol=0, atol=1e-14)
            np.testing.assert_allclose(-green.imag / np.pi, d["spectral/A"][i], rtol=0, atol=1e-14)
        # The strong-first dot spectrum equals the weak-first bath surface density.
        np.testing.assert_allclose(d["spectral/A"][1], 16 * d["spectral/Gamma"][0] / np.pi, rtol=1e-15)

    def test_matsubara_bubble_including_elastic_response(self):
        # Sum the fermionic loop directly. Subtract the isolated dimer
        # with the same V: the remaining summand decays as omega^-6.
        beta, v, n = 20, 0.25, 2048
        nu = self.data["spin/omega"]
        w = (2 * np.arange(-n, n + len(nu)) + 1) * np.pi / beta
        dimer = w / (w**2 + v**2)
        for i, (a, b) in enumerate(((0.25, 0.75), (0.75, 0.25))):
            end = 2 * w / (w**2 + a**2 - b**2 + np.sqrt((w**2 + 1) * (w**2 + 0.25)))
            g = 1 / (w + v**2 * end)
            chi = v / 2 * np.tanh(beta * v / 2) / (4 * v**2 + nu**2)
            chi[0] += beta / 16 / np.cosh(beta * v / 2) ** 2
            for j in range(len(nu)):
                diff = g[: 2 * n] * g[j : j + 2 * n] - dimer[: 2 * n] * dimer[j : j + 2 * n]
                chi[j] += diff.sum() / (2 * beta)
            np.testing.assert_allclose(chi, self.data["spin/chi"][i], rtol=0, atol=1e-13)
            self.assertGreater(chi[0] - self.data["spin/elastic"][i], chi[1])
        self.assertAlmostEqual(self.data["spin/elastic"][1], beta * 8 / 81, places=14)

    def test_native_convergence(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        with h5py.File(self.path) as archive:
            self.assertEqual(archive["spin/chi"].attrs["unit"], "1/D")
            self.assertEqual(archive["thermo/Tchi_loc"].attrs["unit"], "1")
        info = report["nrg"]
        self.assertEqual(info["runs"], 8)
        self.assertLessEqual(info["max_ground_splitting"], SOLVER_ATOL)
        digest = sha256()
        for i, end in enumerate(ssh.ENDS):
            short, long = info["convergence"][end]
            for length, row in ((3 + i, short), (5 + i, long)):
                self.assertEqual(row["bath_sites"], length)
                self.assertLessEqual(max(row["max_shell_error"].values()), SOLVER_ATOL)
                self.assertLessEqual(max(row["matched_max_abs_error"].values()), SOLVER_ATOL)
                for system in ("SIAM", "CLEAN"):
                    files = nrg._ssh_inputs(CASE.model, i, length, system)
                    for _, text in sorted(files.items()):
                        digest.update(sha256(text.encode()).hexdigest().encode())
                for name, value in row["thermo"].items():
                    key = f"thermo/{name}"
                    actual = abs(value - self.data[key][i, CASE.model.thermal_index])
                    self.assertEqual(actual, row["continuum_max_abs_error"][key])
            for key, error in long["continuum_max_abs_error"].items():
                self.assertLessEqual(error, short["continuum_max_abs_error"][key])
        self.assertEqual(digest.hexdigest(), info["inputs_sha256"])

    def test_comparisons_require_both_ends_and_zero_modes(self):
        d = self.data

        def table(grid, *values):
            labels = np.repeat([0, 1], len(grid))
            return np.column_stack((labels, np.tile(grid, 2), *(x.ravel() for x in values)))

        delta, g = d["green/Delta"], d["green/up"]
        green = table(d["green/omega"], delta.real, delta.imag, g.real, g.imag)
        chi = table(d["spin/omega"], d["spin/chi"])
        thermo = table(d["thermo/T"], *(d[f"thermo/{k}"] for k in ssh.THERMAL))
        poles = np.column_stack((d["poles/omega"], d["poles/weight"]))
        spectrum = table(d["spectral/omega"], d["spectral/Gamma"], d["spectral/A"])
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "table"
            for valid in (thermo, poles, spectrum, green, green[green[:, 1] > 0], chi):
                np.savetxt(path, valid)
                compare_table(path, d, SOLVER_ATOL)
                wrong = valid.copy()
                if valid is chi:
                    wrong[wrong[:, 1] == 0, 2] -= d["spin/elastic"]
                else:
                    wrong[-1, -1] *= 2
                for bad in (wrong, valid[:-1], valid[::-1]):
                    np.savetxt(path, bad)
                    with self.assertRaises(ValueError):
                        compare_table(path, d, SOLVER_ATOL)
