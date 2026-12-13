import unittest

import numpy as np

from packe import atom, reference


class WilsonBath(unittest.TestCase):
    def test_chain_resolvent(self):
        p = reference.load_problem(reference.PROBLEMS / "siam-007")
        d = reference.verify(p, p.directory / "reference.h5")
        v, t = d["bath/hopping"]
        self.assertAlmostEqual(t**2, 9 / 28)
        bath = np.array([[0, t], [t, 0]])
        z = 1j * d["green/omega"]
        actual = np.linalg.inv(z[:, None, None] * np.eye(2) - bath)[:, 0, 0] * v**2
        np.testing.assert_allclose(actual, d["green/Delta"], rtol=1e-14, atol=0)


class AtomicLimits(unittest.TestCase):
    def test_self_energy_and_thermal_weights(self):
        for i in range(1, 4):
            problem = reference.load_problem(reference.PROBLEMS / f"atom-00{i}")
            data = reference.verify(problem, problem.directory / "reference.h5")
            model = problem.model
            z = 1j * data["green/omega"]
            for spin, sign in (("up", 1), ("down", -1)):
                eps = float(model.epsilon_d) - sign * float(model.h)
                poles = data[f"spectral/{spin}/omega"]
                weights = data[f"spectral/{spin}/weight"]
                self.assertAlmostEqual(weights @ (1 / (1 + np.exp(10 * poles))), data[f"local/n_{spin}"])
                dyson = 1 / (z - eps - data[f"self_energy/{spin}"])
                np.testing.assert_allclose(dyson, data[f"green/{spin}"], rtol=0, atol=1e-15)
            if i == 1:
                np.testing.assert_allclose(data["self_energy/up"], 0.5 + 0.25 / z, rtol=0, atol=1e-15)
            if i == 3:
                self.assertAlmostEqual(data["local/n_d"], 1)
                self.assertGreater(data["local/Sz"], 0.4)

    def test_zero_hamiltonian(self):
        data, _ = reference._evaluate(atom.Hubbard("0", "0", "0", "4", 2))
        self.assertAlmostEqual(data["thermo/S"], np.log(4))
        self.assertEqual(data["spin/chi_static"], 0.5)
        self.assertEqual(data["charge/chi_static"], 2)
        np.testing.assert_array_equal(data["self_energy/up"], np.zeros(4))
