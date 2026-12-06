"""Regression coverage for the public current-coverage lookup."""
import copy
import unittest

from catalog_current_coverage import reconcile_named_coverage


class CurrentCoverageTest(unittest.TestCase):
    def setUp(self):
        self.definition = dict(id="aligner", current_coverage="missing", existing_source=None,
                               coverage_note="Original source review", pattern="aligner")
        self.extra = dict(id="unobserved", current_coverage="missing", existing_source=None,
                          coverage_note="Unchanged", pattern="unobserved")
        self.item = dict(self.definition, implementation_status="upstream-adapter-validated",
                         implementation_source="Alignment.java", implementation_scope="Index and align",
                         coverage_note="Earlier paper-specific evidence", papers=["P001"])

    def test_only_observed_tools_change_and_previous_evidence_is_preserved(self):
        extra_before = copy.deepcopy(self.extra)
        reg = [self.extra, self.definition]
        result = reconcile_named_coverage([self.item], reg)
        self.assertEqual({"current_coverage": 1, "existing_source": 1, "coverage_note": 1},
                         result["provider_fields_corrected"])
        self.assertEqual(1, result["additional_provider_definitions_preserved"])
        self.assertEqual(extra_before, self.extra)
        for view in (self.item, self.definition):
            self.assertEqual(("upstream-adapter-validated", "Alignment.java", "Index and align"),
                             (view["current_coverage"], view["existing_source"], view["coverage_note"]))
        self.assertEqual(["Original source review"], self.definition["superseded_coverage_notes"])
        self.assertEqual(["Earlier paper-specific evidence"], self.item["superseded_coverage_notes"])
        snapshot = copy.deepcopy((reg, self.item))
        rerun = reconcile_named_coverage([self.item], reg)
        self.assertFalse(any(rerun["provider_fields_corrected"].values()))
        self.assertEqual(snapshot, (reg, self.item))

    def test_missing_or_ambiguous_keys_fail_before_modification(self):
        for items, definitions in (([self.item], [self.extra]),
                                   ([self.item, self.item], [self.definition]),
                                   ([self.item], [self.definition, self.definition])):
            original = copy.deepcopy((items, definitions))
            with self.subTest(), self.assertRaises(ValueError):
                reconcile_named_coverage(items, definitions)
            self.assertEqual(original, (items, definitions))


if __name__ == "__main__":
    unittest.main()
