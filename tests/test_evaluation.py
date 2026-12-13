import json
import shutil
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from packe.evaluation import check_report, evaluate
from packe.reference import PROBLEMS, load_problem


def observable(name, key):
    return evaluate(load_problem(PROBLEMS / name))["observables"][key]["ranges"]


class Assessment(unittest.TestCase):
    def test_summary_cannot_narrow_the_transition_bracket(self):
        path = PROBLEMS / "sc-002" / "validation.json"
        study = json.loads(path.read_text())["study"]
        altered = {**study, "crossing_bracket": [0.000834, 0.000835]}
        with self.assertRaisesRegex(ValueError, "crossing_bracket"):
            check_report("sc-002", altered, study)

    def test_entire_grid_and_width_order(self):
        key = "thermo/Tchi_imp"
        sections = observable("pseudogap-002", key)
        points = [p for r in sections for p in r["points"]]
        with h5py.File(PROBLEMS / "pseudogap-002" / "reference.h5") as h:
            np.testing.assert_array_equal([p["value"] for p in points], h[key][:].ravel())
            np.testing.assert_array_equal([p["u"] for p in points], h["uncertainty/" + key][:].ravel())
            np.testing.assert_array_equal([p["x"] for p in points], np.tile(h["thermo/T"][:], 8))
        critical = [r for r in sections if "flow reversal" in r["note"]]
        self.assertEqual(len(critical), 2)

    def test_real_and_complex_resolution(self):
        sections = observable("sc-002", "levels/gap")
        unresolved = [p["x"] for r in sections if r["use"] == "unresolved" for p in r["points"]]
        self.assertEqual(unresolved, [0.000834, 0.000835])
        s = observable("siam-003", "spectral/Sigma")[0]
        self.assertEqual(s["use"], "estimate")
        self.assertIn("Im consistent with zero", s["note"])
        self.assertEqual(s["points"][-1]["x"], 1e-4)

    def test_independent_comparisons_have_limited_scope(self):
        sections = observable("siam-005", "local/n_d")
        checked = [p["x"] for r in sections if r["checks"] for p in r["points"]]
        np.testing.assert_allclose(checked, [0.01, 10**-2.5])
        self.assertFalse(any(r["checks"] for r in observable("siam-005", "thermo/S_imp")))
        green = observable("hund-001", "green/up")[0]
        self.assertIn("TRIQS/atomdiag", green["checks"])
        self.assertNotIn("TRIQS/pomerol", green["checks"])

    def test_stale_report_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "atom-001"
            shutil.copytree(PROBLEMS / path.name, path)
            report = path / "validation.json"
            record = json.loads(report.read_text())
            record["reference_sha256"] = "0" * 64
            report.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "digest"):
                evaluate(load_problem(path))
