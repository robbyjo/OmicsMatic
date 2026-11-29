import unittest
from hicpro_review_source_audit import PATTERN,reported_version_pattern
from hicpro_review_roles import ROLES
class HicProPrimarySourceTests(unittest.TestCase):
 def test_generic_processing_and_protein_prefix_are_not_named_tool_mentions(self):
  for text in ['Hi-C processing','Hi-C products','HiCProtein','notHiC-Pro']:self.assertIsNone(PATTERN.search(text),text)
 def test_original_reported_edition_supports_both_actual_paper_typographies(self):
  pattern=reported_version_pattern('3.1.0')
  for text in ['HiC-Pro_v3.1.0','HiC-Pro 3.1.0','Hi-C-Pro (v. 3.1.0)']:self.assertIsNotNone(pattern.search(text),text)
 def test_nearby_or_different_numbers_do_not_establish_the_reported_edition(self):
  pattern=reported_version_pattern('3.1.0')
  for text in ['HiC-Pro 3.1.01','HiC-Pro 3.1.0.1','Hi-C processing 3.1.0','HiC-Pro with Bowtie2 3.1.0']:self.assertIsNone(pattern.search(text),text)
 def test_unreported_editions_and_embedded_source_ambiguity_stay_explicit(self):
  self.assertIsNone(ROLES['P155']['reported_version']);self.assertIsNone(ROLES['P248']['reported_version']);self.assertIn('embedded-source correspondence remains unresolved',ROLES['P228']['caution'])
if __name__=='__main__':unittest.main()
