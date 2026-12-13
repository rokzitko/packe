"""Spin mixing, complex orbital residues and the matrix equation of motion."""

import json
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from math import comb
from pathlib import Path

import h5py
import numpy as np
import yaml

from packe import nrg, soc
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, WEIGHT_REL_ERROR, load_problem, verify

CASE = load_problem(PROBLEMS / "soc-001")
# One-particle matrices in the original TRIQS order, including the impurity-only shift.
IMPURITY = np.array(
    [
        [-0.25, -1 - 1j, 0, -1j],
        [-1 + 1j, -0.15, 1j, 0],
        [0, -1j, -0.25, -1 - 1j],
        [1j, 0, -1 + 1j, -0.15],
    ]
)
BATH = np.kron(np.eye(2), [[0.2, -0.1], [-0.1, 0.15]])


class SpinOrbitLimits(unittest.TestCase):
    def test_free_spin_mixing_resolvent(self):
        data = soc.solve(replace(CASE.model, U="0", U_parallel="0", n_iw=2), 40)
        h = np.block([[IMPURITY, np.eye(4)], [np.eye(4), BATH]])
        z = 1j * np.asarray(data["green/omega"], float)
        g = np.linalg.inv(z[:, None, None] * np.eye(8) - h)[:, :4, :4]
        np.testing.assert_allclose(np.asarray(data["green/matrix"], complex), g, atol=1e-15, rtol=0)
        for key in ("matrix", "static", "moment", "mixed"):
            self.assertLess(np.max(abs(np.asarray(data[f"self_energy/{key}"], complex))), 1e-30)
        F = -np.logaddexp(0, -5 * np.linalg.eigvalsh(h)).sum() / 5
        self.assertAlmostEqual(float(data["thermo/F"]), F, places=13)

    def test_isolated_density_interaction(self):
        model = replace(
            CASE.model,
            epsilon=("0.25", "0.25"),
            E=("0", "0"),
            t="0",
            alpha="0",
            V="0",
            t_bath="0",
            n_iw=1,
        )
        data = soc.solve(model, 40)
        # Two parallel pairs at 0.3, four antiparallel pairs at 1; four free bath modes.
        levels = np.repeat([0, 0.3, 1, 2.3, 4.6], [5, 2, 4, 4, 1])
        Z = np.exp(-5 * levels).sum()
        self.assertAlmostEqual(float(data["thermo/F"]), -np.log(16 * Z) / 5, places=14)
        # Add an up electron with k other up and m down electrons present.
        g = 0j
        for k in range(2):
            for m in range(3):
                energy = k * m + 0.3 * (m == 2)
                pole = m + 0.3 * k
                weight = comb(2, m) * np.exp(-5 * energy) * (1 + np.exp(-5 * pole)) / Z
                g += weight / (1j * np.pi / 5 - pole)
        actual = np.asarray(data["green/matrix"][1], complex)
        np.testing.assert_allclose(actual, g * np.eye(4), atol=1e-15, rtol=0)
        self.assertEqual(data["local/particle_current"], 0)


class SpinOrbitReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_independent_spin_z_diagonalization(self):
        ed = soc.diagonalize(CASE.model)
        self.assertEqual(ed.keys(), self.data.keys())
        for key, actual in ed.items():
            np.testing.assert_allclose(actual, self.data[key], atol=SOLVER_ATOL, rtol=0, err_msg=key)

    def test_charge_parity_and_transition_labels(self):
        e, n, p = (self.data[f"levels/{k}"] for k in ("energy", "N", "parity"))
        np.testing.assert_array_equal(np.lexsort((e, -p, n)), np.arange(256))
        for charge in range(9):
            for parity in (1, -1):
                dim = sum(
                    comb(4, k) * comb(4, charge - k) for k in range(charge + 1) if (-1) ** k == parity
                )
                self.assertEqual(np.count_nonzero((n == charge) & (p == parity)), dim)
        self.assertEqual((n[e.argmin()], p[e.argmin()]), (4, 1))
        np.testing.assert_array_equal(e[[0, -1]], [0, 4.5])
        a, b = self.data["spectral/states"].T
        channel = self.data["spectral/channel"]
        np.testing.assert_array_equal(channel, np.repeat([1, -1], 5720))
        np.testing.assert_array_equal(channel, p[a] * p[b])
        pairs = np.argwhere(n[None, :] - n[:, None] == 1)
        np.testing.assert_array_equal(self.data["spectral/states"][np.lexsort((b, a))], pairs)
        np.testing.assert_allclose(e[b] - e[a], self.data["spectral/omega"], atol=2e-15, rtol=0)

    def test_residues_and_matrix_moments(self):
        d = self.data
        w = d["spectral/weight"]
        np.testing.assert_array_equal(w, w.conj().transpose(0, 2, 1))
        self.assertEqual(np.count_nonzero(w[:, 0, 1].imag == 0), 104)
        self.assertTrue(np.all(w.diagonal(axis1=1, axis2=2).real > 0))
        self.assertLess(abs(w).min(), 1e-30)
        np.testing.assert_allclose(w[:, 0, 0] * w[:, 1, 1], abs(w[:, 0, 1]) ** 2, atol=0, rtol=1e-15)
        for s in (1, -1):
            mask = d["spectral/channel"] == s
            x = d["spectral/omega"][mask]
            weight = w[mask].transpose(1, 2, 0).copy()
            u = np.vstack((np.eye(2), s * np.eye(2)))
            m1 = u.T @ (IMPURITY + d["self_energy/static"]) @ u / 2
            m2 = m1 @ m1 + np.eye(2) + u.T @ d["self_energy/moment"] @ u / 2
            rho = u.T @ d["local/rho"] @ u / 2
            for factor, expected in (
                (1, np.eye(2)),
                (x, m1),
                (x**2, m2),
                (1 / (1 + np.exp(5 * x)), rho),
            ):
                np.testing.assert_allclose((weight * factor).sum(axis=-1), expected, atol=3e-15, rtol=0)
            g = [(weight / (1j * omega - x)).sum(axis=-1) for omega in d["green/omega"]]
            np.testing.assert_allclose(g, u.T @ d["green/matrix"] @ u / 2, atol=1e-15, rtol=0)

    def test_dyson_equation_and_mixed_correlator(self):
        d = self.data
        g, sigma, mixed = (d[k] for k in ("green/matrix", "self_energy/matrix", "self_energy/mixed"))
        z = 1j * d["green/omega"][:, None, None] * np.eye(4)
        delta = np.linalg.inv(z - BATH)
        np.testing.assert_allclose(delta, d["green/Delta"], atol=1e-15, rtol=0)
        residual = (z - IMPURITY - delta - sigma) @ g - np.eye(4)
        self.assertLess(np.max(abs(residual)), 1e-15)
        for matrix in (g, sigma):
            adjoint = matrix.conj().transpose(0, 2, 1)
            np.testing.assert_array_equal(matrix[::-1], adjoint)
            self.assertGreater(np.linalg.eigvalsh((adjoint - matrix)[50:] / (2j)).min(), 0)
        # The largest directional asymmetry is in a spin-flip component.
        self.assertGreater(abs(g[:, 0, 3] - g[:, 3, 0]).max(), 0.25)
        self.assertGreater(g[50, 0, 1].imag, 0)
        self.assertLess(g[50, 1, 0].imag, 0)
        np.testing.assert_allclose(mixed, sigma @ g, atol=2e-16, rtol=0)
        # Reflecting the mixed correlator reverses the order of the operators.
        np.testing.assert_allclose(mixed[::-1].conj().transpose(0, 2, 1), g @ sigma, atol=2e-16, rtol=0)
        self.assertGreater(abs(np.linalg.inv(g) @ mixed - sigma).max(), 0.09)

    def test_current_from_free_energy(self):
        def free(phi):
            energies = np.linalg.eigvalsh(soc._fock_space(CASE.model, phi)[0])
            return -np.log(np.exp(-5 * energies).sum()) / 5

        h = 0.001
        derivative = (free(-2 * h) - 8 * free(-h) + 8 * free(h) - free(2 * h)) / (12 * h)
        self.assertAlmostEqual(derivative, self.data["local/particle_current"], delta=1e-10)

    def test_provenance_and_external_comparisons(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        self.assertEqual(report["ed_max_abs_error"].keys(), self.data.keys())
        self.assertLessEqual(max(report["ed_max_abs_error"].values()), SOLVER_ATOL)
        with h5py.File(self.path) as f:
            self.assertEqual(f["spectral/weight"].attrs["estimated_rel_error"], WEIGHT_REL_ERROR)
            self.assertEqual(f["local/particle_current"].attrs["unit"], "E_star/hbar")
            self.assertEqual(f["self_energy/moment"].attrs["unit"], "E_star^2")
        info = report["nrg"]
        self.assertEqual((info["states"], info["charge_sectors"], info["frequencies"]), (256, 9, 50))
        inputs = {k: sha256(v.encode()).hexdigest() for k, v in nrg._inputs(CASE.model).items()}
        self.assertEqual(info["input_sha256"], inputs)
        self.assertLessEqual(max(info["max_abs_error"].values()), SOLVER_ATOL)
        for key in ("green/matrix", "self_energy/matrix", "self_energy/mixed", "local/rho"):
            self.assertIn(key, info["max_abs_error"])
        triqs = report["triqs"]
        self.assertEqual(triqs["commit"], yaml.safe_load(CASE.specification)["source"]["commit"])
        self.assertEqual(triqs["frequencies"], 100)
        self.assertEqual(set(triqs["solvers"]), {"atomdiag", "pyed"})
        for result in triqs["solvers"].values():
            self.assertLessEqual(result["max_abs_error"]["green/matrix"], SOLVER_ATOL)

    def test_complete_comparison_tables(self):
        d = self.data
        matrices = np.stack(
            [d[k] for k in ("green/matrix", "self_energy/matrix", "self_energy/mixed")], 1
        )
        pairs = np.stack((matrices.real, matrices.imag), axis=-1).reshape(len(matrices), -1)
        rows = np.column_stack((d["green/omega"], pairs))
        transposed, flipped, missing = rows.copy(), rows.copy(), rows.copy()
        transposed[:, [3, 4, 9, 10]] = rows[:, [9, 10, 3, 4]]
        flipped[50, 37] *= -1
        missing[0, -1] = np.nan
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "matrix.dat"
            for start in (0, 50):
                for width in (33, 65, 97):
                    np.savetxt(path, rows[start:, :width])
                    compare_table(path, d, SOLVER_ATOL)
            for bad in (rows[:, :17], rows[:, :-2], rows[1:], rows[::-1], transposed, flipped, missing):
                np.savetxt(path, bad)
                with self.assertRaises(ValueError):
                    compare_table(path, d, SOLVER_ATOL)
