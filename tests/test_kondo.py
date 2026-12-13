"""Spin normalization, free chains and overscreening in the two-channel problem."""

import json
import shutil
import tempfile
import unittest
from hashlib import sha256
from pathlib import Path

import h5py
import numpy as np
import yaml

from packe import continuum, thermo
from packe.reference import PROBLEMS, TwoChannelKondo, load_problem

CASE = load_problem(PROBLEMS / "kondo-001")


class KondoPhysics(unittest.TestCase):
    def test_isotropic_antiferromagnetic_problem(self):
        parameters = yaml.load(CASE.specification, Loader=yaml.BaseLoader)["parameters"]
        for key, value in (
            ("spin", "1"),
            ("channels", "1"),
            ("potential", "0.1"),
            ("h", "0.001"),
            ("J", "-0.4"),
            ("J", "NaN"),
        ):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                TwoChannelKondo.from_parameters({**parameters, key: value})

    def test_local_spin_multiplets(self):
        # The finite seed has a ground doublet, unlike the continuum boundary entropy.
        for J, expected in ((0, (np.log(32), 1 / 2)), (0.4, (np.log(2), 1 / 4))):
            np.testing.assert_allclose(thermo.kondo_seed(J, 1e-5), expected, atol=1e-14, rtol=0)

    def test_first_extension_decoupling_limits(self):
        for T in (0.02, 0.2, 1.0):
            # J=0: two free bonds and a spin. t=0: the exchange seed and two free sites.
            free = 2 * np.array(thermo.host([0.6], T)) + [np.log(2), 1 / 4]
            local = np.array(thermo.kondo_seed(0.4, T)) + [np.log(16), 1 / 4]
            np.testing.assert_allclose(thermo.kondo_extension(0, 0.6, T), free, atol=1e-13, rtol=0)
            np.testing.assert_allclose(thermo.kondo_extension(0.4, 0, T), local, atol=1e-13, rtol=0)

    def test_host_pairs_and_zero_mode(self):
        for chain in ([], [0.7], [0.7, 0.5], [0.7, 0.5, 0.3]):
            paired = thermo.host(chain, 0.1, paired=True)
            np.testing.assert_allclose(paired, thermo.host(chain, 0.1), atol=1e-14, rtol=0)
        # Odd chain length leaves exactly one spin-degenerate zero mode.
        np.testing.assert_allclose(
            thermo.host([0.7, 0.5], 1e-9, paired=True), [np.log(4), 1 / 8], atol=1e-14, rtol=0
        )

    def test_native_spin_one_seed_is_rejected(self):
        # Older initializers accepted spin=1/2 but produced a 3 x 16 state seed.
        case = continuum.KONDO.series[0]
        records = [{"N": n, "nkept": 6} for n in range(case.nmax(CASE.model) + 1)]
        records[0].update(nkept_states=48, nlevels=6)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            (path / "instantiate.log").touch()
            (path / "nrg.log").touch()
            (path / "flow.jsonl").write_text("\n".join(map(json.dumps, records)))
            with self.assertRaisesRegex(ValueError, "seed dimension"):
                continuum._check_kondo_flow(path, CASE.model, case, "KONDO")


class KondoReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = CASE.directory / "reference.h5"
        cls.data, cls.study, cls.info = continuum.verify(CASE, cls.path)

    def test_archive_matches_report(self):
        report = json.loads((CASE.directory / "validation.json").read_text())
        self.assertEqual(report["problem_sha256"], CASE.digest)
        self.assertEqual(report["reference_sha256"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(report["nrg"], self.info)
        self.assertEqual(report["study"]["runs"], self.study["runs"])
        self.assertEqual(self.info["initializers"]["CLEAN"][-1], "--bath-only")
        self.assertNotIn("--bath-only", self.info["initializers"]["KONDO"])

    def test_boundary_entropy_and_logarithmic_susceptibility(self):
        S0 = np.log(np.sqrt(2))
        T = self.data["thermo/T"]
        self.assertTrue(np.all(self.data["thermo/S_imp"] > S0))
        self.assertLess(self.data["diagnostics/T"][0], T[-1])
        np.testing.assert_allclose(self.data["diagnostics/primary/S_imp"], S0, atol=1e-4, rtol=0)
        # A logarithm gives equal increments on successive decades; a Curie
        # term would instead give a ratio of ten.
        chi = self.data["thermo/Tchi_imp"] / T
        first, second = np.diff(chi[-5::2])
        self.assertGreater(first, 0)
        self.assertAlmostEqual(second / first, 1, delta=0.25)

    def test_sensitivity_covers_alternative_curves(self):
        for key in continuum.OBSERVABLES:
            central = self.data[f"thermo/{key}"]
            error = self.data[f"uncertainty/{key}"]
            for series in ("finer", "earlier", "fewer", "four_twists"):
                alternative = self.data[f"convergence/{series}/{key}"]
                self.assertTrue(np.all(abs(alternative - central) <= error))

    def test_rejects_misidentified_host_or_wrong_cutoff(self):
        with tempfile.TemporaryDirectory() as work:
            copy = Path(work) / "modified.h5"
            shutil.copyfile(self.path, copy)
            with h5py.File(copy, "r+") as f:
                info = json.loads(f.attrs["nrg_provenance"])
                info["initializers"]["CLEAN"].remove("--bath-only")
                f.attrs["nrg_provenance"] = json.dumps(info)
            with self.assertRaisesRegex(ValueError, "initializers"):
                continuum.verify(CASE, copy)
            shutil.copyfile(self.path, copy)
            with h5py.File(copy, "r+") as f:
                f["shells/primary"].attrs["keepenergy"] = 8
            with self.assertRaisesRegex(ValueError, "cutoff"):
                continuum.verify(CASE, copy)
