"""Regression tests for scientific table matching and portable example inputs."""

import csv
import gzip
from pathlib import Path
import tempfile
import unittest

from compare import compare
from prepare_inputs import demo


class StatisticalComparisons(unittest.TestCase):
    def test_row_keys_and_missingness_are_checked(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            expected = root / "r.tsv"
            actual = root / "cli.tsv"
            expected.write_text("gene\tstat\nA\t2\nB\tNA\n")
            actual.write_text("gene\tstat\nB\tNaN\nA\t2.00000000001\n")
            result = compare(expected, actual, ["gene"])
            self.assertEqual(result["matching_missing_values"], 1)
            self.assertEqual(result["numeric_values"], 1)
            self.assertGreater(result["max_abs"]["stat"], 0)
            actual.write_text("gene\tstat\nA\t2\nB\t0\n")
            with self.assertRaisesRegex(ValueError, "Missingness"):
                compare(expected, actual, ["gene"])

    def test_duplicate_keys_and_switched_axis_positions_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            expected = root / "r.tsv"
            actual = root / "cli.tsv"
            expected.write_text("position\tid\n1\tA\n2\tB\n")
            actual.write_text("position\tid\n1\tA\n1\tB\n")
            with self.assertRaisesRegex(ValueError, "Non-unique"):
                compare(expected, actual, ["position"], [], ["id"])
            actual.write_text("position\tid\n1\tB\n2\tA\n")
            with self.assertRaisesRegex(ValueError, "Label"):
                compare(expected, actual, ["position"], [], ["id"])

    def test_example_preserves_cell_identity_and_has_zero_and_positive_expression(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            demo(root)
            with (root / "cells.tsv").open() as f:
                ids = [row["cell"] for row in csv.DictReader(f, delimiter="\t")]
            with gzip.open(root / "logcounts.tsv.gz", "rt") as f:
                rows = csv.reader(f, delimiter="\t")
                self.assertEqual(next(rows)[1:], ids)
                first = list(map(float, next(rows)[1:]))
                self.assertIn(0, first)
                self.assertGreater(max(first), 0)


if __name__ == "__main__":
    unittest.main()
