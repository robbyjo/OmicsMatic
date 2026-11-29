import copy,json,unittest,zipfile
from unittest.mock import patch
import slingshot_workflow_catalog as c

class SlingshotCatalogTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.q=c.read(c.ROOT/c.Q);folder=c.ROOT/c.FOLDER
  if folder.exists():
   with zipfile.ZipFile(folder/'metadata-before.zip')as z:cls.before={n:z.read(n)for n in c.META}
  else:cls.before={n:(c.ROOT/n).read_bytes()for n in c.META}
  cls.registry=c.read(c.ROOT/c.prior.FOLDER/'REGISTRY.json')
 def test_literal_dispatch_and_help_inverse_preserves_actual_predecessor(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();c.dispatch_bytes(before,after);self.assertEqual(c.reverse_delta(after,c.compatibility(c.ROOT)['paths'][0]),before);self.assertEqual(c.pin(c.ROOT/c.OLD_CLI),c.read(c.ROOT/c.prior.FOLDER/'BASELINE.json')['sources'][c.CLI])
 def test_unrelated_shared_source_change_is_rejected(self):
  with self.assertRaises(Exception):c.dispatch_bytes((c.ROOT/c.OLD_CLI).read_bytes(),(c.ROOT/c.CLI).read_bytes()+b'\n// not an allowed literal insertion\n')
 def test_all_prior_reviews_and_other_labels_and_providers_are_exactly_preserved(self):
  after,registry,coverage=c.transition(c.ROOT,self.before,self.registry,self.q)
  old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(new[:-7],old)
  a,b=[json.loads(v)for v in [self.before[c.META[1]],after[c.META[1]]]]
  for old,new in zip(a,b,strict=True):
   if old['id']not in ['slingshot','azimuth']:self.assertEqual(old,new)
   elif old['id']=='azimuth':self.assertEqual(new['implementation_status'],'missing');self.assertIsNone(new['existing_source']);self.assertEqual(new['papers'],['P123','P187','P213'])
  for old,new in zip(self.registry,registry,strict=True):
   if old['id']not in ['slingshot','azimuth']:self.assertEqual(old,new)
  self.assertEqual(len(registry),492);self.assertEqual(coverage['new_family_credit'],1);self.assertEqual(coverage['new_native_family_credit'],0);self.assertEqual(coverage['Azimuth_runtime_credit'],0)
  recovered=c.read(c.ROOT/c.RECOVERY)['use'];self.assertNotIn('evidence_text',recovered);self.assertNotIn('evidence_sentence',recovered);self.assertIn('evidence_paragraph_sha256',recovered)
 def test_every_other_paper_field_and_observation_is_preserved_with_explicit_retraction(self):
  after,_,_=c.transition(c.ROOT,self.before,self.registry,self.q);a,b=[json.loads(v)for v in [self.before[c.META[0]],after[c.META[0]]]];mutable={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'};negative=c.read(c.ROOT/c.source.FOLDER/'CORRECTIONS.json')['retired'][0]['original_observation']
  for old,new in zip(a,b,strict=True):
   self.assertEqual({k:v for k,v in old.items()if k!='tools'},{k:v for k,v in new.items()if k!='tools'});by={x['tool_id']:x for x in new['tools']}
   for x in old['tools']:
    if old['paper_id']=='P018'and x['tool_id']=='azimuth':self.assertEqual(x,negative);self.assertNotIn('azimuth',by);continue
    y=by[x['tool_id']]
    if x['tool_id']not in ['slingshot','azimuth']:self.assertEqual(x,y)
    else:self.assertEqual({k:v for k,v in x.items()if k not in mutable},{k:v for k,v in y.items()if k not in mutable})
   self.assertEqual(len(new['tools'])-len(old['tools']),int(old['paper_id']=='P165')-int(old['paper_id']=='P018'))
 def test_missing_convergence_retention_or_portable_proofs_and_overclaims_are_rejected(self):
  for field,value in [('exact_original_convergence_and_default_spline_witnesses_passed',False),('all_actual_scientific_JARs_and_driver_classes_retained',False),('all_successful_complete_native_Windows_Linux_checks_passed',False),('independent_graph_or_spline_refit',True),('tradeSeq_or_Azimuth_runtime_qualified',True),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[field]=value
   with self.subTest(field=field):
    with self.assertRaises(Exception):c.qualification(bad)
 def test_duplicate_recovery_or_admission_is_rejected(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
 def test_angular_false_hit_can_never_receive_review_credit(self):
  path=c.ROOT/c.source.FOLDER/'CORRECTIONS.json';bad=copy.deepcopy(c.read(path));bad['retired'][0]['review_credit']=1;real=c.read
  with patch.object(c,'read',side_effect=lambda p:bad if p==path else real(p)):
   with self.assertRaises(Exception):c.transition(c.ROOT,self.before,self.registry,self.q)

if __name__=='__main__':unittest.main()
