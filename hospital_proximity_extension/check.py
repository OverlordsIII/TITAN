"""Run with python hospital_proximity_extension/check.py from the repository root."""

import csv
from pathlib import Path
import unittest

from run import run_one, study
from access import access_score


class HospitalChecks(unittest.TestCase):
    def test_access(self):
        self.assertEqual(access_score(0, 1), 1.0)
        self.assertEqual(access_score(0, 0), 0.25)
        self.assertLess(access_score(40, 0.5), access_score(10, 0.5))
        self.assertLess(access_score(20, 0.2), access_score(20, 0.8))

    def test_matched_networks_and_isolated_scenarios(self):
        study._quiet()
        source = Path(__file__).resolve().parents[1] / "reproduction/output/runs.csv"
        with source.open(newline="") as stream:
            archived = next(csv.DictReader(stream))
        before = study.TITAN.step
        baseline, months, bins = run_one(archived, "baseline")
        hospital, hm, hb = run_one(archived, "hospital")
        after, _, _ = run_one(archived, "baseline")
        self.assertIs(study.TITAN.step, before)
        self.assertEqual(baseline, after)
        self.assertEqual(
            baseline["cases_including_initial"],
            int(archived["cases_including_initial"]),
        )
        self.assertEqual(baseline["ii_id"], hospital["ii_id"])
        self.assertEqual(
            [m["active_edges"] for m in months], [m["active_edges"] for m in hm]
        )
        self.assertEqual([b["access_sum"] for b in bins], [b["access_sum"] for b in hb])
        self.assertEqual(sum(b["people"] for b in hb), study.net.POPULATION)
        self.assertEqual(len(hm), study.MONTHS)
        self.assertEqual(baseline["art_dropouts"], 0)
        self.assertGreater(hospital["art_dropouts"], 0)
        for key, value in hospital.items():
            if key.endswith("_t60"):
                self.assertAlmostEqual(value, float(hospital[key[:-4]]))


if __name__ == "__main__":
    unittest.main()
