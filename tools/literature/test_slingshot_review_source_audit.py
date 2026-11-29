import re,unittest
from slingshot_review_roles import ROLES,BACKGROUND,NOT_SOFTWARE,PROPOSED_AZIMUTH_PATTERN
from slingshot_review_source_audit import version_pattern
class SlingshotAndAzimuthSourceTests(unittest.TestCase):
 def test_only_the_primary_reported_slingshot_edition_is_attributed(self):
  self.assertEqual(ROLES['slingshot']['P073']['reported_version'],'2.10.0')
  self.assertTrue(all(v['reported_version']is None for p,v in ROLES['slingshot'].items()if p!='P073'));self.assertTrue(all(v['reported_version']is None for v in ROLES['azimuth'].values()))
 def test_package_version_cannot_be_borrowed_from_adjacent_tools(self):
  for t in ['slingshot v.2.10.0','Slingshot (v2.10.0)','SlingShot 2.10.0']:self.assertIsNotNone(version_pattern('2.10.0').search(t))
  for t in ['Slingshot with lme4 v.2.10.0','Slingshot v2.10.01','notSlingshot 2.10.0']:self.assertIsNone(version_pattern('2.10.0').search(t))
 def test_all_seven_positive_roles_are_explicit(self):
  self.assertEqual(set(ROLES['slingshot']),{'P008','P015','P073','P165'});self.assertEqual(set(ROLES['azimuth']),{'P123','P187','P213'})
 def test_angular_and_background_mentions_are_not_software_use_credit(self):
  self.assertEqual(NOT_SOFTWARE['azimuth'],{'P018':[108]});self.assertEqual(BACKGROUND['azimuth'],{'P083':[2]});self.assertNotIn('P018',ROLES['azimuth'])
 def test_finite_corpus_name_rule_preserves_software_spelling(self):
  self.assertIsNone(re.search(PROPOSED_AZIMUTH_PATTERN,'113 degrees in azimuth and60 in elevation',re.I));self.assertIsNotNone(re.search(PROPOSED_AZIMUTH_PATTERN,'Azimuth-based annotation',re.I));self.assertIsNone(re.search(PROPOSED_AZIMUTH_PATTERN,'NotAzimuth',re.I))
 def test_preprocessing_and_quantile_rules_are_not_silently_inferred(self):
  self.assertIn('not assigned to Slingshot',ROLES['slingshot']['P015']['caution']);self.assertIn('tie/boundary',ROLES['slingshot']['P073']['caution']);self.assertIn('not an established Azimuth version',ROLES['azimuth']['P213']['caution'])
 def test_spatial_neighbourhoods_and_separate_algorithms_remain_distinct(self):
  self.assertIn('neighbourhood',ROLES['slingshot']['P165']['usage']);self.assertIn('SpaceFlow',ROLES['slingshot']['P165']['caution']);self.assertIn('three-lineage',ROLES['slingshot']['P008']['usage'])
if __name__=='__main__':unittest.main()
