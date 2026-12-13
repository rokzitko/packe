import json
import unittest

import h5py
import numpy as np
from mpmath import mp

from packe import bethe, evaluation, sweep
from packe.reference import PROBLEMS, load_problem


class WideBand(unittest.TestCase):
    def test_exact_series(self):
        with mp.workdps(180):
            c = [1, 1]
            for n in range(2, 56):
                c.append((2 * n - 1) * c[-1] - (mp.pi / 2) ** 2 * c[-2])
            for ratio in (0, 1, 10):
                terms = [v * (ratio / mp.pi) ** n for n, v in enumerate(c)]
                chi, slope = bethe.exact(ratio, 80)
                self.assertLess(abs(2 * mp.pi * chi - mp.fsum(terms)), mp.mpf("1e-40"))
                self.assertLess(abs(3 * slope / (2 * mp.pi) - mp.fsum(terms[::2])), mp.mpf("1e-40"))

    def test_overlap_with_fixed_band_and_wilson_ratio(self):
        p = load_problem(PROBLEMS / "siam-008")
        d, study, _ = sweep.verify(p, p.directory / "reference.h5")
        saved = json.loads((p.directory / "validation.json").read_text())
        evaluation.check_report(p.id, saved["study"], study)
        ratio = 4 * np.pi**2 / 3 * d["bethe/Gamma_chi"] / d["bethe/Gamma_S_over_T"]
        self.assertTrue(1.99 < ratio < 2)
        with h5py.File(PROBLEMS / "siam-002" / "reference.h5") as h:
            for key, old in (("Gamma_chi", "Tchi_imp"), ("Gamma_S_over_T", "S_imp")):
                target = h[f"thermo/{old}"][-4:] / d["thermo/T_over_Gamma"]
                actual = d[f"thermo/{key}"][0]
                self.assertTrue(np.all(abs(actual - target) < d[f"uncertainty/thermo/{key}"][0]))
