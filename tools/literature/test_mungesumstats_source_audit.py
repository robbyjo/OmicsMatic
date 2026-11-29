# SPDX-License-Identifier: GPL-3.0-or-later
from pathlib import Path
import copy,json,tempfile,unittest
from unittest.mock import patch
import mungesumstats_source_audit as m
ROOT=Path(__file__).resolve().parents[2]
CACHE=Path('D:/projects/JLinAlg/build/literature-review/xml')if __import__('os').name=='nt'else Path('/mnt/d/projects/JLinAlg/build/literature-review/xml')
class PrimarySourceTests(unittest.TestCase):
 def test_complete250_source_census_and_actual_roles(self):
  value=m.collect(ROOT,CACHE);self.assertEqual(250,len(value['sources']));self.assertEqual(4,len(value['contexts']));self.assertEqual(3,len(value['roles']));self.assertEqual(2,len(value['prior_reviews_unchanged']));self.assertEqual(1,value['new_primary_reviews_ready']);self.assertEqual(0,value['new_family_credit']);self.assertFalse(value['catalog_changed'])
 def test_p019_retains_two_distinct_contexts(self):
  self.assertEqual([45,47],m.ROLES['P019']['paragraphs']);self.assertIn('identifiers',m.ROLES['P019']['use_summary']);self.assertIn('GRCh37',m.ROLES['P019']['use_summary'])
 def test_unreviewed_named_context_is_refused(self):
  changed=copy.deepcopy(m.ROLES);changed['P019']['paragraphs']=[47]
  with patch.object(m,'ROLES',changed),self.assertRaisesRegex(ValueError,'Unreviewed or missing'):m.collect(ROOT,CACHE)
 def test_original_xml_changes_are_refused(self):
  with tempfile.TemporaryDirectory()as d:
   first=json.loads(m.basis(ROOT,m.DATA+'/papers.json'))[0];Path(d,first['pmcid']+'.xml.gz').write_bytes(__import__('gzip').compress(b'<article/>'))
   with self.assertRaisesRegex(ValueError,'Original whole XML differs'):m.collect(ROOT,Path(d))
 def test_no_journal_paragraph_fields_in_public_output(self):
  value=m.collect(ROOT,CACHE)
  def visit(x):
   if isinstance(x,dict):
    self.assertFalse(set(x)&{'text','evidence_text','evidence_sentence','private_original_text'})
    for v in x.values():visit(v)
   elif isinstance(x,list):
    for v in x:visit(v)
  visit(value)
if __name__=='__main__':unittest.main()
