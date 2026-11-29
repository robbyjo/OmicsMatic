import re,unittest
from milo_review_source_audit import PATTERN,FORWARD_PATTERN,reported_version_pattern
from milo_review_roles import ROLES
class MiloPrimarySourceTests(unittest.TestCase):
 def test_recovered_spelling_is_explicit(self):
  old=r'(?-i:(?<![A-Za-z0-9_])(?:miloR|Milo)(?![A-Za-z0-9_]))'
  self.assertIsNone(re.search(old,'MiloR1.8.1'));self.assertIsNotNone(re.search(FORWARD_PATTERN,'MiloR 1.8.1'))
  self.assertIsNone(re.search(FORWARD_PATTERN,'NotMilo'));self.assertIsNone(PATTERN.search('MiloRs'))
 def test_versions_cannot_be_borrowed_from_other_tools(self):
  for t in ['miloR 1.8.1','MiloR (v1.8.1)','Milo (1.8.1)']:self.assertIsNotNone(reported_version_pattern('1.8.1').search(t))
  for t in ['Milo with Seurat1.8.1','MiloR1.8.1','Milo1.8.10']:self.assertIsNone(reported_version_pattern('1.8.1').search(t))
 def test_complete_positive_memberships_and_unknown_edition(self):
  self.assertEqual(set(ROLES),{'P008','P085','P087','P100'});self.assertIsNone(ROLES['P008']['reported_version']);self.assertEqual(ROLES['P100']['reported_version'],'2.0.0')
 def test_external_matching_and_sampling_discrepancies_remain_visible(self):
  self.assertIn('precomputed',ROLES['P008']['caution']);self.assertIn('positive logFC>1',ROLES['P008']['caution']);self.assertIn('candidate centres',ROLES['P100']['caution']);self.assertIn('~Centrifugation+disease_status',ROLES['P100']['caution'])
if __name__=='__main__':unittest.main()
