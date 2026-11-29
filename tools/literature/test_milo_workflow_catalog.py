import copy,json,unittest,zipfile
import milo_workflow_catalog as c
class MiloCatalogTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.q=c.read(c.ROOT/c.Q);folder=c.ROOT/c.FOLDER
  if folder.exists():
   with zipfile.ZipFile(folder/'metadata-before.zip')as z:cls.before={n:z.read(n)for n in c.META}
  else:cls.before={n:(c.ROOT/n).read_bytes()for n in c.META}
  cls.registry=c.read(c.ROOT/c.prior.FOLDER/'REGISTRY.json')
 def test_exact_dispatcher_inverse(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();c.dispatch_bytes(before,after);self.assertEqual(c.reverse_delta(after,c.compatibility(c.ROOT)['paths'][0]),before);self.assertEqual(c.pin(c.ROOT/c.OLD_CLI),c.read(c.ROOT/c.prior.FOLDER/'BASELINE.json')['sources'][c.CLI])
 def test_unrelated_source_edit_is_rejected(self):
  with self.assertRaises(Exception):c.dispatch_bytes((c.ROOT/c.OLD_CLI).read_bytes(),(c.ROOT/c.CLI).read_bytes()+b'\n// unrelated\n')
 def test_one_upstream_family_four_reviews_one_recovery(self):
  a,b=c.prior.totals(),c.totals();self.assertEqual(b['scoped_families'],a['scoped_families']+1);self.assertEqual(b['upstream'],a['upstream']+1);self.assertEqual(b['native'],a['native']);self.assertEqual(b['observations'],a['observations']+1);self.assertEqual(b['reviewed_uses'],a['reviewed_uses']+4);self.assertEqual(b['pending_uses'],a['pending_uses']-3);self.assertFalse(b['whole_goal_complete'])
 def test_every_other_label_provider_and_prior_review_remains_unchanged(self):
  after,registry,coverage=c.transition(c.ROOT,self.before,self.registry,self.q)
  a,b=[json.loads(v)for v in [self.before[c.META[1]],after[c.META[1]]]]
  for old,new in zip(a,b,strict=True):
   if old['id']!='milo':self.assertEqual(old,new)
  for old,new in zip(self.registry,registry,strict=True):
   if old['id']!='milo':self.assertEqual(old,new)
  old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(new[:-4],old);self.assertEqual(len(registry),492);self.assertEqual(coverage['new_native_family_credit'],0)
 def test_every_original_observation_and_all_other_paper_fields_remain_unchanged(self):
  after,_,_=c.transition(c.ROOT,self.before,self.registry,self.q);a,b=[json.loads(v)for v in [self.before[c.META[0]],after[c.META[0]]]]
  mutable={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'}
  for old,new in zip(a,b,strict=True):
   self.assertEqual({k:v for k,v in old.items()if k!='tools'},{k:v for k,v in new.items()if k!='tools'})
   by={x['tool_id']:x for x in new['tools']}
   for x in old['tools']:
    y=by[x['tool_id']]
    if x['tool_id']!='milo':self.assertEqual(x,y)
    else:self.assertEqual({k:v for k,v in x.items()if k not in mutable},{k:v for k,v in y.items()if k not in mutable})
   self.assertEqual(len(new['tools'])-len(old['tools']),int(old['paper_id']=='P087'))
 def test_missing_native_marker_and_refusal_proofs_are_rejected(self):
  for field in ['all_complete_native_Windows_Linux_checks_passed','raw_original_marker_leaves_checked_without_NA_Inf_assignments','dense_original_marker_rank_failures_preserved_FAIL2','tampered_bundle_and_wrong_producer_FAIL2']:
   bad=copy.deepcopy(self.q);bad[field]=False
   with self.subTest(field=field):
    with self.assertRaises(Exception):c.qualification(bad)
 def test_whole_input_and_scoped_claims_are_mandatory(self):
  for field,value in [('whole_input_shapes',{'sim_trajectory':[500,499]}),('native_PCA_UMAP_NB_QL_or_marker_refit',True),('GLMM_or_cross_species_matching_qualified',True),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[field]=value
   with self.subTest(field=field):
    with self.assertRaises(Exception):c.qualification(bad)
 def test_duplicate_recovery_or_admission_is_rejected(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
if __name__=='__main__':unittest.main()
