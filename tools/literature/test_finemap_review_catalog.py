"""Protect literal source pointers, original versions and zero runtime credit."""
import copy,json,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
import finemap_review_catalog as c

class ReviewCatalogTest(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.root=c.ROOT
  with zipfile.ZipFile(cls.root/c.FOLDER/'metadata-before.zip')as archive:cls.before={n:archive.read(n)for n in c.META}
  cls.registry=c.predecessor(cls.root,cls.before)
 def test_complete951_checksum_catalog_and_three_new_reviews(self):
  self.assertEqual(c.check(self.root),c.totals());self.assertEqual((c.totals()['reviewed_uses'],c.totals()['pending_uses']),(2037,706))
 def test_original_paper_tool_and_review_membership_are_preserved(self):
  after,registry,coverage=c.transition(self.root,self.before,self.registry)
  before=json.loads(self.before[c.META[0]]);current=json.loads(after[c.META[0]])
  for a,b in zip(before,current,strict=True):
   self.assertEqual({k:v for k,v in a.items()if k!='tools'},{k:v for k,v in b.items()if k!='tools'})
   self.assertEqual({x['tool_id']for x in a['tools']},{x['tool_id']for x in b['tools']})
   self.assertEqual([x for x in a['tools']if x['tool_id']!='finemap'],[x for x in b['tools']if x['tool_id']!='finemap'])
  old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(new[:len(old)],old);self.assertEqual(len(new)-len(old),3)
  self.assertEqual(coverage['new_source_reviews'],3);self.assertEqual(coverage['new_family_credit'],0)
 def test_source_review_does_not_admit_a_tool_or_change_other_tool_inventory(self):
  after,registry,coverage=c.transition(self.root,self.before,self.registry);old={x['id']:x for x in json.loads(self.before[c.META[1]])};new={x['id']:x for x in json.loads(after[c.META[1]])}
  self.assertEqual({k:v for k,v in old.items()if k!='finemap'},{k:v for k,v in new.items()if k!='finemap'})
  self.assertEqual(new['finemap']['implementation_status'],'missing');self.assertFalse(coverage['source_audit_admits_runtime'])
  self.assertEqual((c.totals()['scoped_families'],c.totals()['native'],c.totals()['upstream'],c.totals()['missing_labels']),(189,37,152,243))
 def test_changed_runtime_completion_or_reported_version_is_refused(self):
  path=self.root/c.source.FOLDER/'ROLES.json';original=c.read;data=original(path)
  for key,value in [('source_audit_admits_runtime',True),('paper_wide_completeness_review_open',False),('original_reported_version','1.4.2'),('version_verified_against_complete_primary_method_or_code_availability',False)]:
   changed=copy.deepcopy(data);changed['roles'][0][key]=value
   with self.subTest(key=key),patch.object(c,'read',side_effect=lambda p:changed if Path(p)==path else original(p)),self.assertRaises(Exception):c.transition(self.root,self.before,self.registry)
 def test_changed_primary_source_pointer_and_extra_family_credit_are_refused(self):
  before=dict(self.before);papers=json.loads(before[c.META[0]]);next(u for p in papers if p['paper_id']=='P136'for u in p['tools']if u['tool_id']=='finemap')['evidence_paragraph_sha256']='0'*64;before[c.META[0]]=c.encoded(papers)
  with self.assertRaises(Exception):c.transition(self.root,before,self.registry)
  before=dict(self.before);inventory=json.loads(before[c.META[1]]);next(t for t in inventory if t['id']=='finemap')['implementation_status']='upstream-adapter-validated';before[c.META[1]]=c.encoded(inventory)
  with self.assertRaises(Exception):c.transition(self.root,before,self.registry)

if __name__=='__main__':unittest.main()
