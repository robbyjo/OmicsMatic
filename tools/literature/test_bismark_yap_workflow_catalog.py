"""Whole catalog preservation/refusal tests; synthetic proof exercises metadata only."""
from pathlib import Path
import copy,json,re,unittest,zipfile
from unittest.mock import patch
import bismark_yap_workflow_catalog as c

def synthetic_qualification():
 jar=dict(bytes=1,sha256='0'*64)
 wgbs=dict(status='PACKAGED_BISMARK_ORIGINAL_MAPPING_COMPARISONS_PASS',bismark='0.16.2',aligner='bowtie2-2.4.1',whole_original_read_pairs=10000,contexts=['ALL_CX','CG_ONLY'],complete_bam_populations_compared=True,every_original_report_row_compared=True,per_sample_deduplication_before_replicate_merging=True,deliberate_whole_input_reuse_is_software_control_only=True,negative_controls=dict(missing_runtime=3,invalid_final_sample=2,late_report_capacity=2,runtime_integrity=2),YAP_qualified=False,biological_data_or_whole_paper_reproduced=False,producing_jar=jar)
 yap=dict(status='WHOLE_ORIGINAL_AND_PACKAGED_YAP_COHORTS_MATCH',mode='SNM3C_TWO_PASS',engine_basis='DEPOSITED_TEMPLATE',bismark='0.20.1',aligner='bowtie-1.3.1',whole_cells=2,comparisons=[{},{}],negative_cohorts=['late_allc_capacity_FAIL2','original_confirmed_late_invalid_fastq_FAIL2','missing_runtime_SKIP3'],biological_replication=False,catalog_credit=0,jar=jar)
 return dict(schema_version=1,status='PASS_SCOPED_ORIGINAL_BISMARK_YAP_AND_PUBLIC_DISPATCH',primary_XMLs_checked=250,source_roles=5,new_primary_reviews=3,preserved_prior_reviews=2,windows_tests=dict(tests=130,failures=0,errors=0,skipped=1),linux_tests=dict(tests=130,failures=0,errors=0,skipped=1),public_dispatch_run=dict(status='completed',conclusion='success',head_sha='0'*40,jobs=[dict(conclusion='success')for _ in range(3)]),public_dispatch_contexts=['WGBS_BISMARK0162_BOWTIE2241','YAP_TWO_PASS_BISMARK0201_BOWTIE131'],public_dispatch_controls=dict(wgbs=wgbs,yap_two_pass=yap),actual_linux_jar=jar,public_dispatch_invocations=dict(wgbs=6,yap_two_pass=4),preceding_mapping_profiles=5,preceding_yap_contexts=6,all_original_whole_populations_equal=True,all_negative_cohorts_refused=True,demultiplexing_qualified=False,automatic_biological_QC_imposed=False,whole_paper_reproduced=False,whole_goal_complete=False,independent_methylation_model_refit=False,native_helper_extra_family_credit=False)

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
 def test_complete_arithmetic_and_embedded_report(self):
  after,registry,coverage=self.result();papers,tools,summary,ledger=[json.loads(after[c.META[i]])for i in[0,1,2,7]]
  self.assertEqual(c.totals(),c.validate(papers,tools,summary,ledger,registry));self.assertEqual(2,coverage['new_family_credit']);self.assertEqual(0,coverage['new_native_family_credit']);self.assertEqual(3,coverage['new_source_review_credit'])
  match=re.search(r'<script id="review-data" type="application/json">(.*?)</script>',after[c.META[8]].decode(),re.S);self.assertEqual(dict(papers=papers,tools=tools,summary=summary),json.loads(match[1]))
 def test_all2067_reviews_and_entire_p061_are_unchanged(self):
  after,_,_=self.result();old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(2067,len(old));self.assertEqual(old,new[:-3]);self.assertEqual(2070,len(new))
  original={p['paper_id']:p for p in json.loads(self.before[c.META[0]])};current={p['paper_id']:p for p in json.loads(after[c.META[0]])};self.assertEqual(original['P061'],current['P061'])
  changed={('P046','bismark'),('P053','bismark'),('P053','cemba-data')}
  for pid,paper in original.items():
   self.assertEqual({k:v for k,v in paper.items()if k!='tools'},{k:v for k,v in current[pid].items()if k!='tools'})
   self.assertEqual([u for u in paper['tools']if(pid,u['tool_id'])not in changed],[u for u in current[pid]['tools']if(pid,u['tool_id'])not in changed])
 def test_unrelated_labels_and_provider_definitions_remain_exact(self):
  after,registry,_=self.result();old={x['id']:x for x in json.loads(self.before[c.META[1]])};new={x['id']:x for x in json.loads(after[c.META[1]])};self.assertEqual(453,len(new));self.assertEqual(set(old),set(new))
  for key,value in old.items():
   if key not in c.NOTES:self.assertEqual(value,new[key],key)
  previous={x['id']:x for x in self.registry};current={x['id']:x for x in registry};self.assertEqual(492,len(current));self.assertEqual(set(previous),set(current))
  for key,value in previous.items():
   if key not in c.NOTES:self.assertEqual(value,current[key],key)
 def test_partial_or_overclaimed_qualification_is_refused(self):
  for field in ['demultiplexing_qualified','automatic_biological_QC_imposed','whole_paper_reproduced','whole_goal_complete','independent_methylation_model_refit','native_helper_extra_family_credit']:
   q=synthetic_qualification();q[field]=True
   with self.assertRaises(ValueError):self.result(proof=q)
  for field in ['preceding_mapping_profiles','preceding_yap_contexts']:
   q=synthetic_qualification();q[field]-=1
   with self.assertRaises(ValueError):self.result(proof=q)
  q=synthetic_qualification();q['public_dispatch_contexts'].pop()
  with self.assertRaises(ValueError):self.result(proof=q)
  q=synthetic_qualification();q['public_dispatch_run']['jobs'][1]['conclusion']='skipped'
  with self.assertRaises(ValueError):self.result(proof=q)
  for tool,field in [('wgbs','whole_original_read_pairs'),('yap_two_pass','whole_cells')]:
   q=synthetic_qualification();q['public_dispatch_controls'][tool][field]-=1
   with self.assertRaises(ValueError):self.result(proof=q)
  q=synthetic_qualification();q['public_dispatch_invocations']['yap_two_pass']-=1
  with self.assertRaises(ValueError):self.result(proof=q)
 def test_original_primary_doi_anchor_and_role_are_required(self):
  for field in ['doi','evidence_paragraph_sha256','use_summary','implementation_scope_note']:
   audit=copy.deepcopy(self.audit);audit['prepared_reviews'][0][field]='not-the-original-source'
   with self.assertRaises(ValueError):self.result(audit=audit)
 def test_both_previously_reviewed_roles_cannot_be_rewritten(self):
  for index in range(2):
   audit=copy.deepcopy(self.audit);audit['prior_reviews_unchanged'][index]['use_summary']='unapproved source rewrite'
   with self.assertRaises(ValueError):self.result(audit=audit)
 def test_biology_and_nonparagraph_alias_population_cannot_gain_credit(self):
  for field in ['excluded_biology_alias_contexts','other_structures','additional_XML_text_contexts']:
   audit=copy.deepcopy(self.audit);audit[field].pop()
   with self.assertRaises(ValueError):self.result(audit=audit)
  audit=copy.deepcopy(self.audit);audit['other_structures'][0]['classification']='YAP mapping software'
  with self.assertRaises(ValueError):self.result(audit=audit)
 def test_only_exact_literal_interface_changes_are_admitted(self):
  self.assertEqual(c.read(self.root/c.MAPPING_QUAL)['committed_source_identities'][c.SOURCES['bismark']],c.identity(c.preceding_mapping_cli(self.root)))
  for name,saved in c.SAVED.items():
   before=(self.root/c.BEFORE/saved).read_bytes();after=(self.root/name).read_bytes();c.source_bytes(name,before,after)
   with self.assertRaises(ValueError):c.source_bytes(name,before,after+b'\n# unrelated scientific change\n')

if __name__=='__main__':unittest.main()
