"""Cumulative scientific-review preservation and scope/refusal tests; no runtime credit."""
from pathlib import Path
import copy,json,re,unittest,zipfile
from unittest.mock import patch
import mutect2_workflow_catalog as c

def synthetic_qualification():
 value=dict(schema_version=1,status='PASS_SCOPED_COMPLETE_ORIGINAL_MUTECT2_WORKFLOWS',editions=['4.7.0.0'],java_tests=48,primary_XMLs_checked=250,source_roles=3,new_primary_reviews=2,expanded_existing_roles=1,valid_original_workflows=sorted(c.VALID_CASES),expected_refusal_controls=sorted(c.REFUSAL_CASES))
 value.update({k:True for k in c.QUALIFIED_FLAGS});value.update({k:False for k in c.UNSUPPORTED_FLAGS});return value

class CatalogPreservation(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.root=Path(__file__).resolve().parents[2];archive=cls.root/c.FOLDER/'metadata-before.zip'
  if archive.exists():
   with zipfile.ZipFile(archive)as z:cls.before={n:z.read(n)for n in c.META}
  else:cls.before={n:(cls.root/n).read_bytes()for n in c.META}
  cls.registry=json.loads((cls.root/c.prior.FOLDER/'REGISTRY.json').read_bytes());cls.audit=json.loads((cls.root/c.SOURCE_REVIEW).read_bytes())
 def result(self,audit=None,proof=None):
  with patch.object(c,'read',return_value=copy.deepcopy(self.audit if audit is None else audit)):
   return c.transition(self.root,self.before,self.registry,synthetic_qualification()if proof is None else proof)
 def test_whole_arithmetic_and_embedded_report(self):
  after,registry,coverage=self.result();papers,tools,summary,ledger=[json.loads(after[c.META[i]])for i in[0,1,2,7]]
  self.assertEqual(c.totals(),c.validate(papers,tools,summary,ledger,registry));self.assertEqual(1,coverage['new_family_credit']);self.assertEqual(0,coverage['new_native_family_credit'])
  page=after[c.META[8]].decode();match=re.search(r'<script id="review-data" type="application/json">(.*?)</script>',page,re.S)
  self.assertEqual(dict(papers=papers,tools=tools,summary=summary),json.loads(match[1]));self.assertEqual(250,len(papers));self.assertEqual(2744,sum(len(p['tools'])for p in papers))
 def test_all2063_preceding_reviews_and_p042_observation_remain_exact(self):
  after,_,_=self.result();old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(2063,len(old));self.assertEqual(old,new[:-2]);self.assertEqual(2065,len(new))
  original={p['paper_id']:p for p in json.loads(self.before[c.META[0]])};current={p['paper_id']:p for p in json.loads(after[c.META[0]])};self.assertEqual(original['P042'],current['P042'])
  for pid,paper in original.items():
   old_uses=[x for x in paper['tools']if x['tool_id']!='mutect2'];new_uses=[x for x in current[pid]['tools']if x['tool_id']!='mutect2'];self.assertEqual(old_uses,new_uses,pid)
 def test_unrelated_tool_and_provider_definitions_are_preserved(self):
  after,registry,_=self.result();old={x['id']:x for x in json.loads(self.before[c.META[1]])};new={x['id']:x for x in json.loads(after[c.META[1]])}
  self.assertEqual(set(old),set(new));self.assertEqual(453,len(old))
  for key,value in old.items():
   if key!='mutect2':self.assertEqual(value,new[key],key)
  previous={x['id']:x for x in self.registry};current={x['id']:x for x in registry};self.assertEqual(492,len(current));self.assertEqual(set(previous),set(current))
  for key,value in previous.items():
   if key!='mutect2':self.assertEqual(value,current[key],key)
 def test_partial_or_overclaimed_qualification_is_refused(self):
  for field in ['independent_caller_or_filter_model_refit','historical_author_editions_qualified','whole_paper_reproduced','whole_goal_complete']:
   q=synthetic_qualification();q[field]=True
   with self.assertRaises(ValueError):self.result(proof=q)
  q=synthetic_qualification();q['valid_original_workflows'].remove('whole-original-mito')
  with self.assertRaises(ValueError):self.result(proof=q)
  q=synthetic_qualification();q['expected_refusal_controls'].remove('unqualified-cram')
  with self.assertRaises(ValueError):self.result(proof=q)
 def test_new_review_must_use_original_doi_and_primary_anchor(self):
  for field in ['doi','evidence_paragraph_sha256']:
   audit=copy.deepcopy(self.audit);audit['prepared_reviews'][0][field]='not-the-original-source'
   with self.assertRaises(ValueError):self.result(audit=audit)
 def test_previously_reviewed_role_cannot_be_rewritten(self):
  audit=copy.deepcopy(self.audit);audit['prior_reviews_unchanged'][0]['use_summary']='unapproved rewritten source claim'
  with self.assertRaises(ValueError):self.result(audit=audit)
 def test_only_literal_dispatch_and_help_insertions_are_admitted(self):
  before=(self.root/c.OLD_CLI).read_bytes();after=(self.root/c.CLI).read_bytes();c.dispatch_bytes(before,after)
  with self.assertRaises(ValueError):c.dispatch_bytes(before,after+b'\n// unrelated scientific source edit\n')

if __name__=='__main__':unittest.main()
