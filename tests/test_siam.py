"""Physics checks independent of the reference diagonalization and solver archives."""

import unittest
from dataclasses import replace

import h5py
import numpy as np

from packe.nrg import chain
from packe.reference import PROBLEMS, load_problem
from packe.siam import solve

CASE = load_problem(PROBLEMS / "siam-001")


class PhysicalLimits(unittest.TestCase):
    def test_free_resolvent_and_partition_function(self):
        model = replace(CASE.model, U="0", n_iw=5)
        values = solve(model, 40)
        z = 1j * np.asarray(values["green/omega"], float)
        delta = 4 / z + 25 / (z - 4)
        free_energy = 0.0
        for spin, eps in (("up", -2.2), ("down", -1.8)):
            exact = 1 / (z - eps - delta)
            np.testing.assert_allclose(values_as_complex(values, spin), exact, atol=1e-15, rtol=0)
            levels = np.linalg.eigvalsh([[eps, 2, 5], [2, 0, 0], [5, 0, 4]])
            free_energy -= np.logaddexp(0, -5 * levels).sum() / 5
        self.assertAlmostEqual(float(values["thermo/F"]), free_energy, places=13)

    def test_hubbard_atom_in_field(self):
        # The two spectator bath orbitals factor out of the impurity averages.
        values = solve(replace(CASE.model, V=("0", "0"), n_iw=4), 40)
        p = np.exp(-5 * np.array([0, -2.2, -1.8, 1]))
        p /= p.sum()
        self.assertAlmostEqual(float(values["local/double"]), p[3], places=15)
        for spin, eps, opposite in (("up", -2.2, p[2] + p[3]), ("down", -1.8, p[1] + p[3])):
            z = 1j * np.asarray(values["green/omega"], float)
            exact = (1 - opposite) / (z - eps) + opposite / (z - eps - 5)
            np.testing.assert_allclose(values_as_complex(values, spin), exact, atol=1e-15, rtol=0)

    def test_star_to_chain_preserves_hybridization(self):
        theta, (a, b), t = chain(CASE.model)
        z = np.array([0.3j, 1.2 - 0.7j, 4 + 0.4j, -7, 100j])
        transformed = (theta / np.pi) / (z - a - t**2 / (z - b))
        np.testing.assert_allclose(transformed, 4 / z + 25 / (z - 4), atol=1e-14, rtol=2e-15)

    def test_finite_temperature_spectral_representation(self):
        with h5py.File(CASE.directory / "reference.h5", "r") as f:
            omega = f["green/omega"][:]
            np.testing.assert_allclose(omega, (2 * np.arange(-50, 50) + 1) * np.pi / 5, rtol=3e-16)
            for spin in ("up", "down"):
                x = f[f"spectral/{spin}/omega"][:]
                w = f[f"spectral/{spin}/weight"][:]
                g = f[f"green/{spin}"][:]
                self.assertTrue(np.all(w > 0) and np.all(g.imag * omega < 0))
                self.assertAlmostEqual(w.sum(), 1, places=14)
                n = np.sum(w / (1 + np.exp(5 * x)))
                self.assertAlmostEqual(n, f[f"local/n_{spin}"][()], places=14)
                reconstructed = np.sum(w / (1j * omega[:, None] - x), axis=1)
                np.testing.assert_allclose(g, reconstructed, atol=2e-16, rtol=0)
                np.testing.assert_array_equal(g, g[::-1].conj())


def values_as_complex(values, spin):
    return np.asarray(values[f"green/{spin}"], complex)
