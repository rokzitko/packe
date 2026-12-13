import json
import shutil
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from packe import cthyb, spectra, sweep
from packe.__main__ import compare_table
from packe.reference import PROBLEMS, load_problem


def data(name):
    p = load_problem(PROBLEMS / name)
    return sweep.verify(p, p.directory / "reference.h5")[0]


class CriticalFlows(unittest.TestCase):
    def test_signed_subgap_crossing(self):
        p = load_problem(PROBLEMS / "sc-002")
        x, report, _ = sweep.verify(p, p.directory / "reference.h5")
        self.assertEqual(report["crossing_bracket"], [0.000833, 0.000836])
        delta, gap = x["bath/Delta"], x["levels/gap"]
        np.testing.assert_array_equal(x["levels/excitation"], abs(gap))
        self.assertTrue(np.all(abs(gap) < delta))
        unresolved = abs(gap) <= x["uncertainty/levels/gap"]
        np.testing.assert_array_equal(delta[unresolved], [0.000834, 0.000835])
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "splittings"
            np.savetxt(path, np.column_stack((delta, gap)))
            compare_table(path, x, 0)
            np.savetxt(path, np.column_stack((delta, abs(gap))))
            with self.assertRaises(ValueError):
                compare_table(path, x, 1e-8)

    def test_pseudogap_basins_and_cooling_drift(self):
        x = data("pseudogap-002")
        chi = x["thermo/Tchi_imp"]
        self.assertAlmostEqual(chi[0, -1], 0.25, delta=0.002)
        self.assertAlmostEqual(chi[-1, -1], 1 / 32, delta=0.001)
        self.assertAlmostEqual(x["thermo/S_imp"][-1, -1], np.log(2) / 2, delta=0.003)
        i = np.searchsorted(x["bath/Gamma_0"], 0.0288)
        self.assertTrue(np.all(np.diff(chi[i, 11::4]) > 0))
        self.assertTrue(np.all(np.diff(chi[i + 1, 11::4]) < 0))


class Valence(unittest.TestCase):
    def test_hybridized_oscillator(self):
        x = data("holstein-002")
        n = x["local/n_ph"]
        self.assertTrue(np.all(x["local/charge_displacement"] < 0))
        self.assertGreater(n[-1], 0.02)
        self.assertLess(x["thermo/S_imp"][-1], 0.001)
        self.assertLess(np.max(abs(n - x["convergence/oscillator/local/n_ph"])), 2e-5)
        self.assertGreater(x["uncertainty/local/n_ph"][0], 0.08)

    def test_cthyb_independent_replicas(self):
        for i in (4, 5, 6):
            p = load_problem(PROBLEMS / f"siam-00{i}")
            path = p.directory / "cthyb.json"
            target = data(p.id)
            report = cthyb.compare(p, target, path)
            self.assertEqual(len(report["checks"]), 6)
        with tempfile.TemporaryDirectory() as work:
            copy = Path(work) / "replicas.json"
            record = json.loads(path.read_text())
            batch = record["batches"][0]["samples"]
            batch[1] = batch[0]
            copy.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "replicas"):
                cthyb.compare(p, target, copy)

    def test_cthyb_hund_alignment_and_spin_symmetry(self):
        p = load_problem(PROBLEMS / "hund-002")
        path = p.directory / "cthyb.json"
        target = data(p.id)
        checks = cthyb.compare(p, target, path)["checks"]
        self.assertEqual(len(checks), 4)
        for corr, symmetry in zip(checks[::2], checks[1::2]):
            self.assertGreater(corr["mean"], 0.13)
            self.assertEqual(symmetry["delta"], symmetry["mean"])
            self.assertEqual(symmetry["u"], 0)
        with tempfile.TemporaryDirectory() as work:
            copy = Path(work) / "anisotropic.json"
            record = json.loads(path.read_text())
            for sample in record["batches"][0]["samples"]:
                sample["values"][1] += 0.05
            copy.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "spin_anisotropy"):
                cthyb.compare(p, target, copy)

    def test_gate_and_polarization(self):
        a, b, field = (data(f"siam-00{i}") for i in (4, 5, 6))
        self.assertTrue(np.all(a["local/n_d"] > b["local/n_d"]))
        np.testing.assert_allclose(field["local/n_d"], 1, atol=1e-12, rtol=0)
        self.assertGreater(field["local/Sz"][-1], 0.3)
        self.assertLess(abs(field["thermo/Tchi_imp"][-1]), 0.001)
        self.assertLess(field["local/Sz"][-1], 0.5 - field["local/double"][-1])


class Screening(unittest.TestCase):
    def test_isolated_hund_multiplets(self):
        # With one electron on each orbital the charging terms vanish.
        # Each local multiplet has 16 spectator bath states.
        m = load_problem(PROBLEMS / "hund-002").model
        h, _, dot = m.seed_matrix
        sector = [i for i in range(256) if i & 3 in (1, 2) and (i >> 2) & 3 in (1, 2)]
        block = np.ix_(sector, sector)
        expected = np.repeat([-0.75, 0.25], [16, 48])
        np.testing.assert_allclose(np.linalg.eigvalsh(dot[block]), expected, atol=1e-15, rtol=0)
        np.testing.assert_array_equal(h[block], -0.035 * dot[block])

    def test_hund_screening_and_local_alignment(self):
        x = data("hund-002")
        # A spin-1/2 crossover precedes screening. Local alignment survives it.
        index = np.argmin(abs(x["thermo/T"] - 10**-4.5))
        for prefix in ("", "convergence/finer/", "convergence/fewer/", "convergence/window/"):
            entropy, response, dot = (
                x[prefix + k] for k in ("thermo/S_imp", "thermo/Tchi_imp", "local/spin_dot")
            )
            self.assertAlmostEqual(entropy[index], np.log(2), delta=0.05)
            self.assertAlmostEqual(response[index], 0.25, delta=0.03)
            self.assertLess(abs(entropy[-1]), 0.03)
            self.assertLess(abs(response[-1]), 0.005)
            self.assertTrue(0.14 < dot[-1] < 0.15)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "table"
            keys = ("thermo/T", "thermo/S_imp", "thermo/Tchi_imp", "local/spin_dot")
            rows = np.column_stack([x[k] for k in keys])
            np.savetxt(path, rows)
            compare_table(path, x, 0)
            rows[:, -1] *= -1
            np.savetxt(path, rows)
            with self.assertRaisesRegex(ValueError, "spin_dot"):
                compare_table(path, x, 1e-8)

    def test_two_channel_patching_and_fdm(self):
        fdm = load_problem(PROBLEMS / "kondo-005")
        x, report, _ = sweep.verify(fdm, fdm.directory / "reference.h5")
        p = load_problem(PROBLEMS / "kondo-002")
        patched = spectra.verify(p, p.directory / "reference.h5")[0]
        np.testing.assert_array_equal(x["spectral/omega"], patched["spectral/omega"])
        for key in ("spectral/X", "spectral/Y"):
            u = "uncertainty/" + key
            self.assertTrue(np.all(abs(x[key] - patched[key]) <= x[u] + patched[u]))
        self.assertTrue(np.all(x["resolved/T_matrix"].imag < 0))
        self.assertLess(x["uncertainty/spectral/Y"][-1], 0.01)
        self.assertGreater(x["uncertainty/spectral/Y"][0], patched["uncertainty/spectral/Y"][0])
        thermal = {k: np.asarray(v) for k, v in report["shell_transport"].items()}
        np.testing.assert_array_equal(thermal["transport/T"], patched["transport/T"])
        for key in ("transport/X", "transport/Y"):
            u = "uncertainty/" + key
            self.assertTrue(np.all(abs(thermal[key] - patched[key]) <= thermal[u] + patched[u]))
        # The integrated FDM sum alone cannot detect this low-energy weight loss.
        self.assertLess(thermal["transport/X"][-1] + thermal["transport/Y"][-1], 0.95)

    def test_seed_multiplets(self):
        for name, s in (("kondo-003", 0.5), ("kondo-004", 1)):
            m = load_problem(PROBLEMS / name).model
            H, _, _ = m.operators()
            levels = np.repeat([-(s + 1), 0, s], [int(2 * s), int(4 * s + 2), int(2 * s + 2)])
            np.testing.assert_allclose(np.linalg.eigvalsh(H), levels * 0.2, atol=1e-15, rtol=0)

    def test_distinct_low_temperature_flows(self):
        a, b = data("kondo-003"), data("kondo-004")
        for result in (a, b):
            self.assertLess(abs(result["transport/Y"][-1] + result["transport/X"][-1] - 1), 0.001)
            self.assertGreater(result["transport/Y"][-1], 0.99)
        self.assertAlmostEqual(a["thermo/S_imp"][-5] / a["thermo/S_imp"][-3], 10, delta=0.01)
        self.assertAlmostEqual(b["thermo/S_imp"][-1], np.log(2), delta=0.001)
        self.assertGreater(b["thermo/Tchi_imp"][-1], 0.25)
        self.assertLess(b["thermo/Tchi_imp"][-1], b["thermo/Tchi_imp"][-5])

    def test_combined_table_and_native_integrity(self):
        result = data("kondo-003")
        keys = ["thermo/T", "thermo/S_imp", "thermo/Tchi_imp", "transport/X", "transport/Y"]
        rows = np.column_stack([result[k] for k in keys])
        p = load_problem(PROBLEMS / "kondo-003")
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "table"
            np.savetxt(path, rows)
            compare_table(path, result, 0)
            np.savetxt(path, rows[:, [0, 1, 2, 4, 3]])
            with self.assertRaises(ValueError):
                compare_table(path, result, 1e-5)
            archive = shutil.copy(p.directory / "reference.h5", work)
            with h5py.File(archive, "r+") as f:
                f["native/fewer/0.125/vertex"][0, 0] += 1e-14
            with self.assertRaisesRegex(ValueError, "digest"):
                sweep.verify(p, archive)
