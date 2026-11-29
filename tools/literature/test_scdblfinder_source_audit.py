# SPDX-License-Identifier: GPL-3.0-or-later
from pathlib import Path
import copy,gzip,json,os,tempfile,unittest
from unittest.mock import patch
import scdblfinder_source_audit as m
ROOT=Path(__file__).resolve().parents[2]
CACHE=Path('D:/projects/JLinAlg/build/literature-review/xml')if os.name=='nt'else Path('/mnt/d/projects/JLinAlg/build/literature-review/xml')
class PrimarySourceTests(unittest.TestCase):
 def test_complete250_census_has_three_distinct_primary_roles(self):
  x=m.collect(ROOT,CACHE);self.assertEqual(250,len(x['sources']));self.assertEqual(3,len(x['contexts']));self.assertEqual(3,len(x['prepared_reviews']));self.assertEqual(3,x['new_primary_reviews_ready']);self.assertEqual(0,x['new_review_credit']);self.assertFalse(x['catalog_changed'])
 def test_versions_cutoffs_and_population_boundaries_stay_distinct(self):
  self.assertEqual('1.23.4',m.ROLES['P046']['reported_package_version']);self.assertIsNone(m.ROLES['P049']['reported_package_version']);self.assertIsNone(m.ROLES['P228']['reported_package_version']);self.assertIn('below 0.3',m.ROLES['P046']['use_summary']);self.assertIn('above 0.5',m.ROLES['P049']['use_summary']);self.assertIn('pooled',m.ROLES['P049']['implementation_scope_note']);self.assertIn('unreported',m.ROLES['P228']['implementation_scope_note'])
 def test_missing_named_context_is_refused(self):
  roles=copy.deepcopy(m.ROLES);roles['P046']['paragraphs']=[]
  with patch.object(m,'ROLES',roles),self.assertRaisesRegex(ValueError,'Unreviewed or missing'):m.collect(ROOT,CACHE)
 def test_any_changed_original_xml_is_refused(self):
  with tempfile.TemporaryDirectory()as d:
   first=json.loads(m.basis(ROOT,m.DATA+'/papers.json'))[0];Path(d,first['pmcid']+'.xml.gz').write_bytes(gzip.compress(b'<article/>'))
   with self.assertRaisesRegex(ValueError,'Original whole XML differs'):m.collect(ROOT,Path(d))
 def test_public_audit_contains_no_original_paragraph_text(self):
  def visit(x):
   if isinstance(x,dict):
    self.assertFalse(set(x)&{'text','evidence_text','evidence_sentence','private_original_text'})
    for v in x.values():visit(v)
   elif isinstance(x,list):
    for v in x:visit(v)
  visit(m.collect(ROOT,CACHE))
if __name__=='__main__':unittest.main()
