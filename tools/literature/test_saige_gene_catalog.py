"""One bounded gene family; retained failures and exact source/dispatch lineage."""
import copy,json,unittest,zipfile
import saige_gene_catalog as catalog

class CatalogTest(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.root=catalog.ROOT;cls.q=catalog.read(cls.root/catalog.Q)
  with zipfile.ZipFile(cls.root/catalog.FOLDER/'metadata-before.zip')as archive:cls.before={n:archive.read(n)for n in catalog.META}
  cls.registry=catalog.predecessor(cls.root,cls.before)
 def test_complete_catalog_and_all949_checksums(self):self.assertEqual(catalog.check(self.root),catalog.totals())
 def test_every_source_review_and_unrelated_family_preserved(self):
  after,registry=catalog.transition(self.root,self.before,self.registry,self.q)
  self.assertEqual(after[catalog.META[0]],self.before[catalog.META[0]]);self.assertEqual(after[catalog.META[7]],self.before[catalog.META[7]])
  old={r['id']:r for r in json.loads(self.before[catalog.META[1]])};new={r['id']:r for r in json.loads(after[catalog.META[1]])}
  self.assertEqual({k:v for k,v in old.items()if k!='saige-gene'},{k:v for k,v in new.items()if k!='saige-gene'})
  self.assertEqual(new['saige-gene']['implementation_status'],'upstream-adapter-validated');self.assertEqual([r['paper_id']for r in catalog.coverage(json.loads(after[catalog.META[0]]))['roles']],['P106','P141'])
 def test_omitted_source_native_replay_or_refusal_profiles_cannot_receive_credit(self):
  for field in('source_profiles','source_rows','windows_native_profiles','fresh_whole_input_replays','original_format_cases','public_refusal_controls','semantic_controls_per_host'):
   changed=copy.deepcopy(self.q);changed[field]-=1
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,changed)
 def test_numerical_failures_and_invalidated_assumptions_cannot_be_hidden(self):
  for field,value in(('quantitative_sparse_original_PCG_failures',0),('quantitative_sparse_rows_withheld',0),('unreportable_rows_statistics_withheld',0),('signed_weight_original_source_failure_retained',False),('old_OS_runtime_mismatch_and_fresh_unmodified_runtime_both_retained',False),('invalidated_zero_unreportable_test_assumption_retained',False)):
   changed=copy.deepcopy(self.q);changed[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,changed)
 def test_helpers_or_partial_validation_cannot_inflate_credit(self):
  for field,value in(('new_native_family_credit',1),('new_source_review_credit',2),('new_family_credit',2),('whole_paper_reproduced',True),('whole_goal_complete',True),('all_parameter_combinations_qualified',True),('native_independent_estimator_refit',True)):
   changed=copy.deepcopy(self.q);changed[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,changed)
 def test_exact_dispatch_inverse_is_host_independent_and_cannot_hide_other_edits(self):
  before=(self.root/catalog.OLD_CLI).read_bytes();after=(self.root/catalog.CLI).read_bytes();catalog.dispatch_bytes(before,after)
  descriptor=catalog.compatibility(self.root)
  import gzip,base64
  self.assertTrue(all(gzip.decompress(base64.b64decode(e['before_gzip_base64']))==b''for e in descriptor['paths'][0]['edits']))
  self.assertTrue(all(base64.b64decode(e['before_gzip_base64'])[9]==255 for e in descriptor['paths'][0]['edits']))
  with self.assertRaises(Exception):catalog.dispatch_bytes(before,after+b'// unsupported source edit\n')
  with self.assertRaises(Exception):catalog.dispatch_bytes(before,after.replace(b'return SaigeToolsCli.run(',b'return SaigeGeneToolsCli.run(',1))

if __name__=='__main__':unittest.main()
