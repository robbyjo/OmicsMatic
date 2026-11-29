import copy,json,unittest,zipfile
import celltypist_workflow_catalog as c
class CellTypistCatalogTests(unittest.TestCase):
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
  with self.assertRaises(Exception):c.dispatch_bytes((c.ROOT/c.OLD_CLI).read_bytes(),(c.ROOT/c.CLI).read_bytes()+b'\n// unrelated change\n')
 def test_one_family_three_reviews_no_native_double_credit(self):
  a,b=c.prior.totals(),c.totals();self.assertEqual(b['scoped_families'],a['scoped_families']+1);self.assertEqual(b['upstream'],a['upstream']+1);self.assertEqual(b['native'],a['native']);self.assertEqual(b['reviewed_uses'],a['reviewed_uses']+3);self.assertEqual(b['pending_uses'],a['pending_uses']-3);self.assertFalse(b['whole_goal_complete'])
 def test_unrelated_inventory_and_reviews_unchanged(self):
  after,registry,coverage=c.transition(c.ROOT,self.before,self.registry,self.q)
  a,b=[json.loads(v)for v in [self.before[c.META[1]],after[c.META[1]]]]
  for old,new in zip(a,b,strict=True):
   if old['id']!='celltypist':self.assertEqual(old,new)
  old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(new[:-3],old);self.assertEqual(len(registry),492);self.assertEqual(coverage['new_native_family_credit'],0)
 def test_original_observations_and_nonmembers_unchanged(self):
  after,_,_=c.transition(c.ROOT,self.before,self.registry,self.q);a,b=[json.loads(v)for v in [self.before[c.META[0]],after[c.META[0]]]]
  for old,new in zip(a,b,strict=True):
   if old['paper_id']not in ['P008','P093','P094']:self.assertEqual(old,new)
   else:
    for k in old:
     if k!='tools':self.assertEqual(old[k],new[k])
    for x,y in zip(old['tools'],new['tools'],strict=True):
     if x['tool_id']!='celltypist':self.assertEqual(x,y)
     else:
      for k in ['tool_id','evidence_paragraph_index','evidence_paragraph_sha256','version_reported_near_name']:self.assertEqual(x[k],y[k])
 def test_complete_training_and_negative_proofs_are_mandatory(self):
  for k in ['both_packaged_training_workflows_passed','original_convergence_warning_FAIL2','tampered_bundle_and_wrong_producer_FAIL2']:
   bad=copy.deepcopy(self.q);bad[k]=False
   with self.subTest(k=k):
    with self.assertRaises(Exception):c.qualification(bad)
 def test_no_subset_or_whole_paper_claim(self):
  for k,v in [('whole_training_shape',[1999,18950]),('native_optimizer_or_Leiden_refit',True),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[k]=v
   with self.subTest(k=k):
    with self.assertRaises(Exception):c.qualification(bad)
 def test_repeated_admission_is_rejected(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
if __name__=='__main__':unittest.main()
