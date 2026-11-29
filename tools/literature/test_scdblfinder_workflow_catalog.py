import copy,json,unittest,zipfile
from unittest.mock import patch
import scdblfinder_workflow_catalog as c
class ScDblFinderCatalogTests(unittest.TestCase):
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
 def test_all_prior_reviews_remain_exact_and_only_three_are_added(self):
  after,_,coverage=c.transition(c.ROOT,self.before,self.registry,self.q);old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(len(old)+3,len(new));self.assertEqual(old,new[:len(old)]);self.assertEqual({'scdblfinder'},{x['tool_id']for x in new[len(old):]});self.assertEqual(3,coverage['new_source_review_credit']);self.assertEqual(1,coverage['new_family_credit']);self.assertEqual(0,coverage['new_native_family_credit']);self.assertEqual(0,coverage['expanded_existing_reviews'])
 def test_other_fields_observations_labels_and_providers_are_exact(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q);mutable={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'}
  a,b=[json.loads(x)for x in [self.before[c.META[0]],after[c.META[0]]]]
  for old,new in zip(a,b,strict=True):
   self.assertEqual({k:v for k,v in old.items()if k!='tools'},{k:v for k,v in new.items()if k!='tools'});self.assertEqual(len(old['tools']),len(new['tools']))
   for x,y in zip(old['tools'],new['tools'],strict=True):
    if x['tool_id']=='scdblfinder':self.assertEqual({k:v for k,v in x.items()if k not in mutable},{k:v for k,v in y.items()if k not in mutable})
    else:self.assertEqual(x,y)
  a,b=[json.loads(x)for x in [self.before[c.META[1]],after[c.META[1]]]]
  for x,y in zip(a,b,strict=True):
   if x['id']!='scdblfinder':self.assertEqual(x,y)
  for x,y in zip(self.registry,registry,strict=True):
   if x['id']!='scdblfinder':self.assertEqual(x,y)
  self.assertEqual(492,len(registry));self.assertEqual(453,len(a))
 def test_incomplete_qualification_and_broad_claims_are_refused(self):
  for field,value in [('whole_default_direct_original_result_byte_identical',False),('whole_original_multisample_split_controls_passed',False),('all_original81_definitions_match_before_and_after',False),('all_actual_scientific_JARs_and_driver_classes_retained',False),('all_successful_saved_native_Windows_Linux_checks_passed',False),('literal_paper_cutoff_equality_preserved',False),('original_artificial_names_preserved_with_sample_row_identity',False),('exact_rate_option_names_verified',False),('both_prior_failed_raw_models_replayed_byte_identical',False),('unqualified_Windows_source_execution_SKIPPED3',False),('independent_classifier_or_threshold_optimizer_reconstruction',True),('biological_error_rates_established',True),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):c.qualification(bad)
  bad=copy.deepcopy(self.q);bad['valid_original_workflows']=list(c.VALID_CASES-{next(iter(c.VALID_CASES))})
  with self.assertRaises(Exception):c.qualification(bad)
  for field in ['expected_counts_preserved_without_rounding_and_negative_counts_refused','whole_integer_input_workflow_compatibility_proven']:
   bad=copy.deepcopy(self.q);bad[field]=False
   with self.subTest(field=field),self.assertRaises(Exception):c.qualification(bad)
 def test_duplicate_family_or_review_admission_is_refused(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
 def test_source_only_credit_and_forged_primary_anchors_are_refused(self):
  path=c.ROOT/c.SOURCE_REVIEW;real=c.read
  for change in ['credit','anchor']:
   bad=copy.deepcopy(real(path))
   if change=='credit':bad['new_family_credit']=1
   else:bad['prepared_reviews'][0]['evidence_paragraph_sha256']='0'*64
   with patch.object(c,'read',side_effect=lambda p:bad if p==path else real(p)),self.assertRaises(Exception):c.transition(c.ROOT,self.before,self.registry,self.q)
if __name__=='__main__':unittest.main()
