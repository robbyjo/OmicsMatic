import copy,json,unittest,zipfile
from unittest.mock import patch
import mungesumstats_workflow_catalog as c
class MungeCatalogTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.q=c.read(c.ROOT/c.Q);folder=c.ROOT/c.FOLDER
  if folder.exists():
   with zipfile.ZipFile(folder/'metadata-before.zip')as z:cls.before={n:z.read(n)for n in c.META}
  else:cls.before={n:(c.ROOT/n).read_bytes()for n in c.META}
  cls.registry=c.read(c.ROOT/c.prior.FOLDER/'REGISTRY.json')
 def test_literal_dispatch_inverse_retains_exact_predecessor(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();c.dispatch_bytes(before,after);self.assertEqual(c.reverse_delta(after,c.compatibility(c.ROOT)['paths'][0]),before);self.assertEqual(c.pin(c.ROOT/c.OLD_CLI),c.read(c.ROOT/c.prior.FOLDER/'BASELINE.json')['sources'][c.CLI])
 def test_unrelated_shared_scientific_source_change_is_refused(self):
  with self.assertRaises(Exception):c.dispatch_bytes((c.ROOT/c.OLD_CLI).read_bytes(),(c.ROOT/c.CLI).read_bytes()+b'\n// unrelated scientific source change\n')
 def test_existing_reviews_are_preserved_except_explicit_p019_expansion(self):
  after,registry,coverage=c.transition(c.ROOT,self.before,self.registry,self.q);old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(len(new),len(old)+1)
  pmc=next(x['pmcid']for x in json.loads(self.before[c.META[0]])if x['paper_id']=='P019')
  for a,b in zip(old,new,strict=False):
   if(a['tool_id'],a['pmcid'])==('mungesumstats',pmc):self.assertEqual(a['evidence_paragraph_sha256'],b['evidence_paragraph_sha256']);self.assertEqual(b['supporting_evidence'][0]['paragraph_index'],45)
   else:self.assertEqual(a,b)
  self.assertEqual(coverage['new_source_review_credit'],1);self.assertEqual(coverage['expanded_existing_reviews'],1);self.assertEqual(coverage['new_family_credit'],1);self.assertEqual(coverage['new_native_family_credit'],0)
 def test_other_paper_fields_observations_labels_and_providers_are_exact(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q);mutable={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'}
  a,b=[json.loads(v)for v in [self.before[c.META[0]],after[c.META[0]]]]
  for old,new in zip(a,b,strict=True):
   self.assertEqual({k:v for k,v in old.items()if k!='tools'},{k:v for k,v in new.items()if k!='tools'});self.assertEqual(len(old['tools']),len(new['tools']))
   for x,y in zip(old['tools'],new['tools'],strict=True):
    if old['paper_id']in ['P019','P189']and x['tool_id']=='mungesumstats':self.assertEqual({k:v for k,v in x.items()if k not in mutable},{k:v for k,v in y.items()if k not in mutable})
    else:self.assertEqual(x,y)
  a,b=[json.loads(v)for v in [self.before[c.META[1]],after[c.META[1]]]]
  for x,y in zip(a,b,strict=True):
   if x['id']!='mungesumstats':self.assertEqual(x,y)
  for x,y in zip(self.registry,registry,strict=True):
   if x['id']!='mungesumstats':self.assertEqual(x,y)
  self.assertEqual(len(registry),492)
 def test_incomplete_qualification_and_overclaims_are_refused(self):
  for field,value in [('both_genome_builds_and_dbSNP144_155_qualified',False),('all_original129_functions_match',False),('all_actual_scientific_JARs_and_driver_classes_retained',False),('all_successful_saved_native_Windows_Linux_checks_passed',False),('independent_full_QC_or_reference_allele_reconstruction',True),('known_premature_original_parser_reads_FAIL2',False),('earlier_finite_IEU_capture_retained_unreportable',False),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):c.qualification(bad)
 def test_duplicate_family_or_review_admission_is_refused(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
 def test_source_only_credit_and_forged_supporting_anchors_are_refused(self):
  path=c.ROOT/c.SOURCE_REVIEW;real=c.read
  for change in ['credit','anchor']:
   bad=copy.deepcopy(real(path))
   if change=='credit':bad['new_family_credit']=1
   else:bad['prepared_reviews'][0]['supporting_evidence'][0]['paragraph_sha256']='0'*64
   with patch.object(c,'read',side_effect=lambda p:bad if p==path else real(p)),self.assertRaises(Exception):c.transition(c.ROOT,self.before,self.registry,self.q)
if __name__=='__main__':unittest.main()
