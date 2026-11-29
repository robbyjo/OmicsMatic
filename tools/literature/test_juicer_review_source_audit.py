import unittest
from juicer_review_source_audit import PATTERN,reported_version_pattern
from juicer_review_roles import ROLES

class JuicerPrimarySourceTests(unittest.TestCase):
 def test_exact_name_boundaries_preserve_tools_contexts(self):
  for text in ['Juicer (v.1.6)','Juicer Tools dump','CPU Juicer']:self.assertIsNotNone(PATTERN.search(text),text)
  for text in ['notJuicer','Juicers','juicebox','JuicerTools']:self.assertIsNone(PATTERN.search(text),text)
 def test_original_pipeline_version_typographies_are_supported(self):
  for text in ['Juicer (v.1.6)','Juicer (v1.6, CPU)']:self.assertIsNotNone(reported_version_pattern('1.6').search(text),text)
 def test_tools_or_nearby_versions_do_not_establish_pipeline_edition(self):
  for text in ['Juicer Tools (v1.19.02)','Juicer (v1.60)','Juicer (v1.6.1)','Juicer with BWA1.6']:self.assertIsNone(reported_version_pattern('1.6').search(text),text)
 def test_historical_and_unreported_pipeline_editions_stay_distinct(self):
  self.assertIsNone(ROLES['P102']['reported_version']);self.assertEqual(ROLES['P109']['reported_version'],'1.5');self.assertEqual(ROLES['P195']['reported_version'],'1.6');self.assertEqual(ROLES['P195']['tools_version'],'1.19.02')
 def test_all_downstream_contexts_and_fixed_genome_discrepancy_are_retained(self):
  self.assertEqual(ROLES['P195']['paragraphs'],[10,11,12,13,14]);self.assertIn('hg19',ROLES['P195']['caution']);self.assertIn('GRCh38',ROLES['P195']['caution']);self.assertIn('<15kb',ROLES['P195']['caution']);self.assertIn('>10%',ROLES['P195']['caution'])

if __name__=='__main__':unittest.main()
