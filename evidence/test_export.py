"""Small offline tests of the two export checks. No scans or compiler required."""
from contextlib import redirect_stdout
import csv
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from export_check import ROOT, check_scores, compare_release, local_readback, records
from compare_runs import indexed, measurement
from sampling import Case
from solver import Guide, estimate


class ExportChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        y, x = np.mgrid[:15, :15]
        xyz = np.stack([x + 20, y + 20, 50 + (x + y) * .05], axis=-1).astype(np.float32)
        missing = np.zeros(x.shape, dtype=bool)
        missing[4:-4, 4:-4] = True
        cls.case = Case("PHerc0139", 26, 0, "small", 0, 0, 1, 1., xyz, missing)
        cls.guides = [Guide(xyz + np.array([0., 0., z], np.float32), 1.) for z in (-1., 1.)]
        pred, cls.report = estimate(cls.case.source, missing, 1., cls.guides)
        cls.saved = pred["guided"]

    def test_frozen_selection(self):
        offers = records("crossings.csv")
        self.assertEqual(offers.keys(), records("holdout.csv").keys())
        self.assertEqual(len(offers), 540)
        self.assertEqual(sum(r["offer"] == "True" for r in offers.values()), 233)

    def test_paired_rows_and_invalid_values(self):
        with TemporaryDirectory() as directory:
            table = Path(directory)/"table.csv"
            table.write_text("case,method,n\na,guided,1\na,half,1\n")
            self.assertEqual(set(indexed(table, 2)), {("a", "guided"), ("a", "half")})
            table.write_text("case,method,n\na,guided,1\na,guided,1\n")
            with self.assertRaises(ValueError):
                indexed(table, 2)
        for value in ("nan", "inf", "-1"):
            with self.assertRaises(ValueError):
                measurement({"case": "a", "mean_normal_um": value}, "mean_normal_um")

    def test_strict_threshold_and_nonfinite(self):
        values = dict(mean_normal_um=10., mean_xyz_um=11., over100=0, flips_ref=0)
        check_scores(self.case, values, dict(values, mean_normal_um=10.0000001))
        for k in values:
            for delta in (0.000002, np.nan, np.inf):
                with self.subTest(field=k, delta=delta), self.assertRaises(ValueError):
                    check_scores(self.case, {**values, k: values[k]+delta}, values)

    def test_reference_only_changes_score(self):
        from dataclasses import replace
        baseline = local_readback(self.case, self.guides, self.saved, self.report)
        altered = self.case.xyz.copy()
        altered[self.case.missing, 2] += 1.
        case = replace(self.case, xyz=altered)
        # The comparison against the saved bits must still pass.
        result = local_readback(case, self.guides, self.saved, self.report)
        self.assertGreater(result["local_mean_normal_um"], baseline["local_mean_normal_um"] + 1.)

    def test_one_bit_change_in_patch_or_anchor(self):
        for y, x in ((7, 7), (1, 2)):
            altered = self.saved.copy()
            altered.view("u4")[y, x, 0] ^= 1
            with self.subTest(y=y, x=x), self.assertRaises(AssertionError):
                local_readback(self.case, self.guides, altered, self.report)

    def test_precision_shape_and_optimizer(self):
        for data in (self.saved.astype(float), self.saved[:-1]):
            with self.assertRaises(ValueError):
                local_readback(self.case, self.guides, data, self.report)
        with self.assertRaises(ValueError):
            local_readback(self.case, self.guides, self.saved,
                           dict(self.report, guided_nit=self.report["guided_nit"]+1))

    def test_changed_decisions_and_missing_trials(self):
        with (ROOT/"evidence/exports.csv").open(newline="") as f:
            rows = [dict(r, local_mean_normal_um=float(r["prior_mean_normal_um"])) for r in csv.DictReader(f)]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(compare_release(rows), [])
            held = next(r for r in rows if r["decision"] == "HOLD")
            held["decision"] = "REVIEW"
            self.assertEqual(compare_release(rows), [held["case"]])
            with self.assertRaises(ValueError):
                compare_release(rows[:-1])
            with self.assertRaises(ValueError):
                compare_release(rows[:-1]+[rows[0]])


if __name__ == "__main__":
    unittest.main()
