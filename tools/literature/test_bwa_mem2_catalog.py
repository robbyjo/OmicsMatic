"""Reject unsupported credit, source changes and omitted whole-input qualification."""
import copy,json,unittest,zipfile
import bwa_mem2_catalog as catalog

class CatalogTest(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.root=catalog.ROOT;cls.q=catalog.read(cls.root/catalog.Q)
  with zipfile.ZipFile(cls.root/catalog.FOLDER/'metadata-before.zip')as archive:cls.before={n:archive.read(n)for n in catalog.META}
  cls.registry=catalog.predecessor(cls.root,cls.before)

 def test_complete_catalog_and_all946_checksums(self):self.assertEqual(catalog.check(self.root),catalog.totals())

 def test_every_paper_review_and_unrelated_family_preserved(self):
  after,registry=catalog.transition(self.root,self.before,self.registry,self.q)
  self.assertEqual(after[catalog.META[0]],self.before[catalog.META[0]]);self.assertEqual(after[catalog.META[7]],self.before[catalog.META[7]])
  old={r['id']:r for r in json.loads(self.before[catalog.META[1]])};new={r['id']:r for r in json.loads(after[catalog.META[1]])}
  self.assertEqual({k:v for k,v in old.items()if k!='bwa-mem2'},{k:v for k,v in new.items()if k!='bwa-mem2'})
  self.assertEqual(new['bwa-mem2']['implementation_status'],'upstream-adapter-validated');self.assertEqual(len(catalog.coverage(json.loads(after[catalog.META[0]]))['roles']),3)

 def test_omitted_source_or_host_profiles_cannot_receive_credit(self):
  for field in('source_index_profiles','source_alignment_profiles','windows_native_profiles','fresh_whole_input_replays','public_refusal_controls'):
   value=copy.deepcopy(self.q);value[field]-=1
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,value)

 def test_original_banner_and_failed_attempts_cannot_be_repaired_or_erased(self):
  for field,value in(('official_2_3_original_banner_preserved','2.3'),('all_original_source_runtime_and_failed_attempts_retained',False)):
   changed=copy.deepcopy(self.q);changed[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,changed)

 def test_native_helper_or_whole_paper_credit_cannot_be_inflated(self):
  for field,value in(('new_native_family_credit',1),('new_source_review_credit',3),('new_family_credit',2),('whole_paper_reproduced',True),('whole_goal_complete',True),('all_parameter_combinations_qualified',True)):
   changed=copy.deepcopy(self.q);changed[field]=value
   with self.subTest(field=field),self.assertRaises(Exception):catalog.qualification(self.root,changed)

 def test_dispatch_inverse_does_not_hide_scientific_or_other_source_edits(self):
  before=(self.root/catalog.OLD_CLI).read_bytes();after=(self.root/catalog.CLI).read_bytes();catalog.dispatch_bytes(before,after)
  with self.assertRaises(Exception):catalog.dispatch_bytes(before,after+b'// unrelated unqualified edit\n')
  changed=after.replace(b'return StarSoloToolsCli.run(',b'return BwaMem2ToolsCli.run(',1)
  with self.assertRaises(Exception):catalog.dispatch_bytes(before,changed)

if __name__=='__main__':unittest.main()
