# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline checks for the denominator and label handling in Supplementary Fig. 1b."""
import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stderr

from sensitivity import check_figure, verify_rejection


class FigureTest(unittest.TestCase):
    def setUp(self):
        self.actual, self.reference = [], {}
        self.counts = dict(SampleTypeGland=1,TissueAdenoma=23,EscapeWeak=6,EscapeYes=8)
        n = 0
        for i in range(1,51):
            boundary = i not in {4,6,8,11,13,20,24,41}
            n += int(boundary)
            for term,count in self.counts.items():
                # Set the threshold exactly. Also make every interior result
                # significant so including any of them changes the count.
                p = .05 if not boundary or n<=count else .1
                row = dict(replicate=i,term=term,p=p,distribution='xbetax' if boundary else 'beta')
                self.actual.append(row)
                self.reference[i,term] = dict(zeros='0',ones=str(int(boundary)),p=str(p),
                    component='mu' if boundary else 'mean',named_lookup_p=str(p) if boundary else 'NA')

    def compare(self):
        stream = io.StringIO()
        with redirect_stderr(stream):
            result = check_figure(self.actual,self.reference)
        self.assertIn('eight classical beta fits',stream.getvalue())
        return result,stream.getvalue()

    def test_threshold_and_denominator(self):
        result,_ = self.compare()
        self.assertEqual(result['replicates'],42)
        self.assertEqual(result['significant'],self.counts)
        self.assertTrue(result['matches_figure'])
        self.assertEqual(len(self.actual),200)

    def test_visible_discrepancy(self):
        self.actual[0]['p'] = .3
        self.reference[1,'SampleTypeGland'].update(p='.3',named_lookup_p='.3')
        result,warning = self.compare()
        self.assertFalse(result['matches_figure'])
        self.assertIn('differ',warning)
        self.assertEqual(result['significant']['SampleTypeGland'],0)

    def test_no_silent_loss(self):
        self.reference[2,'EscapeWeak']['named_lookup_p'] = 'NA'
        with self.assertRaisesRegex(ValueError,'Missing mu'):
            self.compare()

    def test_component_and_endpoint_checks(self):
        ref = self.reference[4,'TissueAdenoma']
        ref['ones'] = '1'
        with self.assertRaisesRegex(ValueError,'Endpoint disagreement'):
            self.compare()
        ref.update(ones='0',component='mu')
        with self.assertRaisesRegex(ValueError,'Unexpected reference component'):
            self.compare()

    def test_lookup_must_match_full_coefficient_table(self):
        self.reference[1,'EscapeYes']['named_lookup_p'] = '.8'
        with self.assertRaisesRegex(ValueError,'Lookup disagreement'):
            self.compare()


class RejectionTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        (self.folder/'analysis-status.json').write_text('{"status":"failed","exit_code":2}',encoding='utf8')
        (self.folder/'WARNINGS.md').write_text('Undefined standard error for (phi)',encoding='utf8')

    def test_undefined_precision_is_flagged(self):
        warning = io.StringIO()
        with redirect_stderr(warning):
            verify_rejection(self.folder)
        self.assertIn('Do not interpret',warning.getvalue())

    def test_unrelated_failure_cannot_pass(self):
        (self.folder/'WARNINGS.md').write_text('Missing package',encoding='utf8')
        with self.assertRaisesRegex(ValueError,'Unexpected failure'):
            verify_rejection(self.folder)

    def test_retained_model_file_cannot_pass(self):
        (self.folder/'coefficients.tsv').touch()
        with self.assertRaisesRegex(ValueError,'Unexpected failure'):
            verify_rejection(self.folder)


if __name__=='__main__':
    unittest.main()
