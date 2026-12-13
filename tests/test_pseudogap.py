"""Local spectral weight, displaced bath states and square-root Wilson chains."""

import json
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path

import numpy as np
import yaml
from mpmath import mp

from packe import continuum, pseudogap, thermo
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, SOLVER_ATOL, Pseudogap, load_problem, verify

CASE = load_problem(PROBLEMS / "pseudogap-001")


class PseudogapPhysics(unittest.TestCase):
    def test_fixed_model_and_open_band(self):
        parameters = yaml.load(CASE.specification, Loader=yaml.BaseLoader)["parameters"]
        for change in (
            {"r": "1/3"},
            {"U": "0.1"},
            {"Gamma_0": "0"},
            {"spectral_grid": ["0"]},
            {"spectral_grid": ["1"]},
            {"spectral_grid": ["0.5", "0.5"]},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                Pseudogap.from_parameters(parameters | change)

    def test_thermal_limits(self):
        with mp.workdps(45):
            gamma = mp.mpf(CASE.model.Gamma_0)
            pole, _ = pseudogap._bound_state(gamma)
            s, c = pseudogap._thermodynamics(mp.mpf("1e-24"), gamma, pole)
            self.assertLess(abs(s - mp.log(2)), mp.mpf("1e-12"))
            self.assertLess(abs(c - 1 / 16), mp.mpf("1e-13"))
            # At high T the leading correction depends only on the change
            # in Tr H^2 per spin, twice the integrated hybridization / pi.
            T = mp.mpf("1e6")
            v2 = 4 * gamma / (3 * mp.pi)
            s, c = pseudogap._thermodynamics(T, gamma, pole)
            self.assertLess(abs((mp.log(4) - s) * T**2 - v2 / 2), mp.mpf("2e-14"))
            self.assertLess(abs((1 / 8 - c) * T**2 - v2 / 16), mp.mpf("3e-15"))

    def test_unshifted_star_moments(self):
        # At z=1 both the positive energies and their weights form geometric
        # series, giving closed moments of the f0 spectral measure.
        for case in continuum.PSEUDOGAP.series:
            L = case.Lambda
            first = ((1 - L**-1.5) / (1.5 * np.log(L))) ** (2 / 3)
            h = thermo.hoppings(L, 1, case.nmax(CASE.model), exponent=0.5)
            chain = np.diag(h, 1)
            e, u = np.linalg.eigh(chain + chain.T)
            for k in range(2, 24, 2):
                moment = first**k * (1 - L**-1.5) / (1 - L ** (-1.5 - k))
                self.assertAlmostEqual(e**k @ u[0] ** 2, moment, places=14)


class PseudogapReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data = verify(CASE, cls.path)

    def test_bath_quadrature(self):
        for order in (12, 16):
            values = pseudogap.star(CASE.model, order)
            for key, actual in values.items():
                np.testing.assert_allclose(actual, self.data[key], rtol=0, atol=SOLVER_ATOL, err_msg=key)
        self.assertEqual(self.data["limits/S_imp"], np.log(2))
        self.assertEqual(self.data["limits/Tchi_imp"], 1 / 16)
        self.assertTrue(np.all(np.diff(self.data["thermo/S_imp"]) < 0))
        self.assertTrue(np.all(np.diff(self.data["thermo/Tchi_imp"]) < 0))

    def test_retarded_boundary_values(self):
        # Direct principal value: subtract sqrt(x) at the pole in the positive
        # band. Keep the negative band and the logarithmic endpoint term.
        with mp.workdps(45):
            g = mp.mpf(CASE.model.Gamma_0)
            for i in (0, 3, 11, -1):
                x = mp.mpf(CASE.model.spectral_grid[i])
                y = mp.sqrt(x)
                regular = mp.quad(
                    lambda u, x=x, y=y: mp.sqrt(u) / (x + u) - 1 / (mp.sqrt(u) + y), [0, x, 1]
                )
                real = g / mp.pi * (regular + y * mp.log(x / (1 - x)))
                inv = x - real + mp.j * g * y
                self.assertEqual(self.data["spectral/G_ret"][i], complex(1 / inv))
                self.assertEqual(self.data["spectral/A"][i], float(-mp.im(1 / inv) / mp.pi))
                count = 1 - 2 * mp.arg(inv) / mp.pi
                self.assertEqual(self.data["spectral/excess"][i], float(count))
        self.assertTrue(np.all(self.data["spectral/A"] > 0))
        self.assertLess(self.data["spectral/excess"][-1], 0)

    def test_local_spectrum_includes_exterior_poles(self):
        # Fourier transform the entire local spectral measure at the first
        # Matsubara point; omitting the two poles leaves a resolvable error.
        with mp.workdps(45):
            gamma = mp.mpf(CASE.model.Gamma_0)
            w = mp.pi / mp.mpf(CASE.model.beta)

            def integrand(y):
                density = 4 / (mp.pi * gamma * (1 + pseudogap._ratio(y, gamma) ** 2))
                return -mp.j * w * density / (w**2 + y**4)

            band = complex(mp.quad(integrand, [0, 1]))
        poles = (self.data["poles/weight"] / (1j * float(w) - self.data["poles/omega"])).sum()
        expected = self.data["green/up"][CASE.model.n_iw]
        self.assertGreater(abs(expected - band), 1e-4)
        self.assertLess(abs(expected - band - poles), 2e-15)

    def test_native_convergence(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["datasets_reproduced"], len(self.data))
        nrg = report["nrg"]
        self.assertEqual(nrg["runs"], 32)
        np.testing.assert_array_equal(nrg["T"], self.data["thermo/T"])
        for name in ("coarse", "fine"):
            result = nrg["series"][name]
            for system in ("SIAM", "CLEAN"):
                for key, error in result["max_shell_error"][system].items():
                    self.assertLessEqual(error, nrg["shell_atol"][key])
            for key in continuum.OBSERVABLES:
                values = np.asarray(result["nrg"][key])
                err = max(abs(values - self.data[f"thermo/{key}"]))
                self.assertEqual(err, result["max_abs_error"][key])
                self.assertLessEqual(err, result["continuum_atol"][key])
                shift = max(abs(values - result["untruncated"][key]))
                self.assertEqual(shift, result["max_truncation_shift"][key])

    def test_manual_chains_reproduce_untruncated_curves(self):
        # Exercise the native comparison offline, using direct diagonalization
        # of the manual chains in place of many-body NRG shell traces.
        model = CASE.model
        evidence = {}
        for case in continuum.PSEUDOGAP.series:
            root = f"shells/{case.name}"
            tables = {"SIAM": [], "CLEAN": [], "xi": []}
            L = case.Lambda
            for z in continuum.TWISTS:
                files = continuum._chain_inputs(model, case, z)
                xi = np.fromstring(files["xi.dat"], sep=" ")
                tables["xi"].append(xi)
                v = np.sqrt(float(files["theta.dat"]) / np.pi)
                _, beta = case.schedule(model, z)
                n = np.arange(case.nmax(model) + 1)
                grid = (1 - 1 / L) / np.log(L) * L ** ((3 - n) / 2 - z) / beta
                for name, prefix in (("SIAM", [v]), ("CLEAN", [])):
                    rows = [[t, *thermo.host(np.r_[prefix, xi[:i]], t)] for i, t in enumerate(grid)]
                    tables[name].append(rows)
            for name, table in tables.items():
                evidence[f"{root}/{name}"] = np.asarray(table)

        checks = continuum.compare_pseudogap(model, self.data, evidence)
        saved = json.loads((CASE.directory / "validation.json").read_text())["nrg"]
        for name, result in checks["series"].items():
            for key, curve in result["untruncated"].items():
                expected = saved["series"][name]["untruncated"][key]
                np.testing.assert_allclose(curve, expected, atol=SOLVER_ATOL, rtol=0)

        # A common offset cancels in the subtraction but spoils both traces.
        for system in ("SIAM", "CLEAN"):
            evidence[f"shells/fine/{system}"][0, -1, 1] += 0.01
        with self.assertRaisesRegex(ValueError, "free-chain check failed"):
            continuum.compare_pseudogap(model, self.data, evidence)

    def test_three_comparison_grids(self):
        d = self.data
        thermo_table = np.column_stack([d[f"thermo/{k}"] for k in ("T", "S_imp", "Tchi_imp")])
        spectrum = np.column_stack((d["spectral/omega"], d["spectral/A"]))
        g = d["green/up"]
        green = np.column_stack((d["green/omega"], g.real, g.imag, g.real, g.imag))
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "results.dat"
            for valid in (thermo_table, spectrum, green, green[50:]):
                np.savetxt(path, valid)
                compare_table(path, d, SOLVER_ATOL)
                wrong = valid.copy()
                wrong[:, -1] *= 2
                for bad in (wrong, valid[1:], valid[::-1]):
                    np.savetxt(path, bad)
                    with self.assertRaises(ValueError):
                        compare_table(path, d, SOLVER_ATOL)
