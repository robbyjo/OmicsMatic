import unittest
from celltypist_review_source_audit import PATTERN,reported_version_pattern
from celltypist_review_roles import ROLES,BACKGROUND
class CellTypistPrimarySourceTests(unittest.TestCase):
 def test_exact_names_and_editions(self):
  for t in ['Celltypist 1.6.0','CellTypist (v1.6.0)','CellTypist (1.6.0)']:self.assertIsNotNone(reported_version_pattern('1.6.0').search(t))
  for t in ['notCellTypist','CellTypists','Celltypist (1.6.01)','Celltypist with Stereopy1.6.0']:self.assertIsNone(reported_version_pattern('1.6.0').search(t))
 def test_training_and_unreported_editions_are_preserved(self):
  self.assertIsNone(ROLES['P008']['reported_version']);self.assertIn('top 200',ROLES['P008']['usage']);self.assertEqual(ROLES['P094']['reported_version'],'1.6.3')
 def test_popv_caller_confidence_and_population_discrepancy_remains_visible(self):
  c=ROLES['P093']['caution'];self.assertIn('maximum original sigmoid',c);self.assertIn('reference subsample',c);self.assertIn('n_jobs=10',c);self.assertIn('n_jobs=1',c)
 def test_background_does_not_create_an_original_use(self):
  self.assertEqual(BACKGROUND,{'P083':[2]});self.assertEqual(set(ROLES),{'P008','P093','P094'})
if __name__=='__main__':unittest.main()
