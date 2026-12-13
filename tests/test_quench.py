"""Coherent dynamics and two-measurement work statistics of an Anderson gate quench."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np

from packe import nrg, quench, reference
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, load_problem, verify

CASE = load_problem(PROBLEMS / "quench-001")


class QuenchLimits(unittest.TestCase):
    def test_no_quench(self):
        model = replace(CASE.model, epsilon_d=("-2", "-2"), points_per_decade=2)
        d, _ = reference._evaluate(model)
        np.testing.assert_array_equal(d["work/omega"], [[0], [0]])
        np.testing.assert_array_equal(d["work/weight"], [[1], [1]])
        np.testing.assert_array_equal(d["dynamics/amplitude"], 1)
        for key in quench.LOCAL:
            np.testing.assert_array_equal(np.diff(d[f"dynamics/{key}"]), 0)

    def test_isolated_dot_work_measures_charge(self):
        # All bath configurations with the same dot charge must give a
        # single line, even with nonintegral spin splitting and spectator energies.
        model = replace(CASE.model, V=("0", "0"), points_per_decade=2)
        d, _ = reference._evaluate(model)
        for i, ed in enumerate((-2, 2)):
            p = np.exp(-5 * np.array([0, ed - 0.2, ed + 0.2, 2 * ed + 5]))
            p /= p.sum()
            w = -2 * ed * np.arange(3)
            mass = np.array([p[0], p[1] + p[2], p[3]])
            order = np.argsort(w)
            np.testing.assert_array_equal(d["work/omega"][i], w[order])
            np.testing.assert_allclose(d["work/weight"][i], mass[order], atol=0, rtol=1e-14)
            expected = np.exp(-1j * np.outer(d["dynamics/time"], w)) @ mass
            np.testing.assert_allclose(d["dynamics/amplitude"][i], expected, atol=1e-14, rtol=0)
            np.testing.assert_allclose(d["dynamics/double"][i], p[3], atol=0, rtol=1e-14)

    def test_free_fermion_determinant(self):
        # At U=0 the grand-canonical amplitude factors into two 3x3 determinants.
        model = replace(CASE.model, U="0", points_per_decade=3)
        d = quench.solve(model, 45)
        for i, gates in enumerate(((-2, 2), (2, -2))):
            expected = np.ones(len(d["dynamics/time"]), complex)
            for h in (0.2, -0.2):
                (ei, vi), (ef, vf) = [
                    np.linalg.eigh([[ed - h, 2, 5], [2, 0, 0], [5, 0, 4]]) for ed in gates
                ]
                f = (vi / (1 + np.exp(5 * ei))) @ vi.T
                for j, t in enumerate(map(float, d["dynamics/time"])):
                    left = (vi * np.exp(1j * ei * t)) @ vi.T
                    right = (vf * np.exp(-1j * ef * t)) @ vf.T
                    expected[j] *= np.linalg.det(np.eye(3) - f + f @ left @ right)
            actual = np.asarray(d["dynamics/amplitude"][i], complex)
            np.testing.assert_allclose(actual, expected, atol=SOLVER_ATOL, rtol=0)


class QuenchReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_initial_state_is_siam_001(self):
        with h5py.File(PROBLEMS / "siam-001" / "reference.h5") as initial:
            for key in ("levels/N_up", "levels/N_down"):
                np.testing.assert_array_equal(self.data[key], initial[key][:])
            for key in ("levels/energy", "thermo/E", "thermo/F", "thermo/S", "thermo/C"):
                np.testing.assert_array_equal(self.data[key][0], initial[key][()])
            for key in (*quench.LOCAL, "n_d"):
                self.assertEqual(self.data[f"dynamics/{key}"][0, 0], initial[f"local/{key}"][()])

    def test_direct_evolution_and_cosine_sums(self):
        t = self.data["dynamics/time"]
        for key, actual in quench.propagate(CASE.model, t).items():
            np.testing.assert_allclose(actual, self.data[key], atol=SOLVER_ATOL, rtol=0, err_msg=key)
        for i, omega in enumerate(self.data["cosine/omega"]):
            self.assertEqual(omega[0], 0)
            self.assertTrue(np.all(omega[1:] > 0))
            for name in quench.LOCAL:
                weights = self.data[f"cosine/{name}"][i]
                curve = np.cos(np.outer(t, omega)) @ weights
                np.testing.assert_allclose(curve, self.data[f"dynamics/{name}"][i], atol=1e-14, rtol=0)
            # Dephasing in the finite bath does not give the new thermal state.
            static = self.data["cosine/n_up"][i, 0] + self.data["cosine/n_down"][i, 0]
            self.assertGreater(abs(static - self.data["dynamics/n_d"][1 - i, 0]), 0.005)

    def test_work_and_rare_events(self):
        d = self.data
        w, p = d["work/omega"], d["work/weight"]
        self.assertEqual(w.shape, (2, 399))
        self.assertTrue(np.all(p > 0) and np.all(np.diff(w) > 0))
        np.testing.assert_array_equal(w[0], -w[1, ::-1])
        delta = d["work/delta_F"]
        for i, shift in enumerate((4, -4)):
            n = d["dynamics/n_d"][i, 0]
            double = d["dynamics/double"][i, 0]
            self.assertAlmostEqual(w[i] @ p[i], shift * n, places=13)
            self.assertAlmostEqual(w[i] ** 2 @ p[i], shift**2 * (n + 2 * double), places=13)
            self.assertGreater(d["work/dissipated"][i], 0)
            amp = np.exp(-1j * np.outer(d["dynamics/time"], w[i])) @ p[i]
            np.testing.assert_allclose(amp, d["dynamics/amplitude"][i], atol=1e-14, rtol=0)
            tilted = p[i] * np.exp(-5 * (w[i] - delta[i]))
            np.testing.assert_allclose(tilted, p[1 - i, ::-1], atol=0, rtol=1e-13)
            self.assertAlmostEqual(tilted.sum(), 1, places=13)
            self.assertGreater(tilted[p[i] < 1e-12].sum(), 0.03)

    def test_native_report(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        info = report["nrg"]
        self.assertEqual((info["runs"], info["states_per_run"]), (4, 64))
        self.assertLessEqual(info["max_crooks_error"], SOLVER_ATOL)
        for i, name in enumerate(quench.DIRECTIONS):
            for role, gate in (("initial", i), ("final", 1 - i)):
                for key, text in nrg._quench_inputs(CASE.model, gate, role == "initial").items():
                    path = f"{name}/{role}/param" if key == "param" else key
                    self.assertEqual(info["input_sha256"][path], sha256(text.encode()).hexdigest())
            checks = info["directions"][name]
            self.assertEqual(checks["lines"], len(self.data["work/weight"][i]))
            self.assertLessEqual(max(checks["max_abs_error"].values()), SOLVER_ATOL)
            self.assertLessEqual(checks["jarzynski_error"], SOLVER_ATOL)
            self.assertLessEqual(checks["max_log_weight_error"], info["log_weight_atol"])

    def test_comparisons_require_both_protocols_and_full_tails(self):
        d = self.data
        t = d["dynamics/time"]
        g = d["dynamics/amplitude"].ravel()
        dynamics = np.column_stack(
            (
                np.repeat([0, 1], len(t)),
                np.tile(t, 2),
                *(d[f"dynamics/{key}"].ravel() for key in quench.LOCAL),
                g.real,
                g.imag,
                d["dynamics/echo"].ravel(),
            )
        )
        w = d["work/omega"]
        work = np.column_stack((np.repeat([0, 1], w.shape[1]), w.ravel(), d["work/weight"].ravel()))
        with tempfile.TemporaryDirectory() as workdir:
            path = Path(workdir) / "table"
            for table in (dynamics, work):
                np.savetxt(path, table)
                compare_table(path, d, SOLVER_ATOL)
                wrong = table.copy()
                if table is work:
                    wrong[np.argmin(wrong[:, 2]), 2] *= 2
                else:
                    wrong[:, 6] *= -1
                for bad in (wrong, table[: len(table) // 2], table[::-1]):
                    np.savetxt(path, bad)
                    with self.assertRaises(ValueError):
                        compare_table(path, d, SOLVER_ATOL)
