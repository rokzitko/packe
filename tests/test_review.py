import json
import tempfile
import unittest
from datetime import date
from pathlib import Path

from packe import review
from packe.reference import PROBLEMS, load_problem


class Review(unittest.TestCase):
    def test_partial_review_and_stale_evidence(self):
        p = load_problem(PROBLEMS / "sc-002")
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "review.json"
            review.prepare(p, path)
            with self.assertRaisesRegex(ValueError, "independent"):
                review.assess(p, path)
            doc = json.loads(path.read_text())
            doc.update(
                reviewer="Test fixture",
                date=date.today().isoformat(),
                independent=True,
                checks_performed="Fixture only",
            )
            key = next(iter(doc["findings"]))
            doc["findings"] = {key: {"decision": "accept", "reason": "Fixture only"}}
            path.write_text(json.dumps(doc))
            record = review.assess(p, path)
            self.assertFalse(record["review_complete"])
            self.assertEqual(next(review.sections(record))["review"], "accept")
            unresolved = next(s for s in review.sections(record) if s["use"] == "unresolved")
            doc["findings"][unresolved["scope"]] = doc["findings"][key]
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "unresolved"):
                review.assess(p, path)
            doc["evidence"]["sc-002/reference.h5"] = "0" * 64
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "does not match"):
                review.assess(p, path)
