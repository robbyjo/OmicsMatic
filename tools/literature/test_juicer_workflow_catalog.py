# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
import copy,json,unittest
from pathlib import Path
import juicer_workflow_catalog as c

class ExactDispatcherTests(unittest.TestCase):
 def test_complete_literal_dispatcher_inverse_preserves_prior_source(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();c.dispatch_bytes(before,after)
  compatibility=c.compatibility(c.ROOT);self.assertEqual(len(compatibility['paths']),1)
  self.assertEqual(len(compatibility['paths'][0]['edits']),2)
  self.assertEqual(c.reverse_delta(after,compatibility['paths'][0]),before)
  baseline=c.read(c.ROOT/'docs/literature/hicpro-workflow-admission/BASELINE.json')
  self.assertEqual(c.pin(c.ROOT/c.OLD_CLI),baseline['sources'][c.CLI])
 def test_unrelated_source_edit_cannot_use_dispatcher_compatibility(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes()
  with self.assertRaises(Exception):c.dispatch_bytes(before,after+b'\n// unrelated source change\n')
 def test_counter_adds_only_one_upstream_family(self):
  old,new=c.prior.totals(),c.totals()
  self.assertEqual(new['scoped_families'],old['scoped_families']+1)
  self.assertEqual(new['upstream'],old['upstream']+1)
  self.assertEqual(new['missing_labels'],old['missing_labels']-1)
  for key in ['papers','named_labels','provider_definitions','observations','reviewed_uses','pending_uses','native']:
   self.assertEqual(new[key],old[key],key)
  self.assertFalse(new['whole_goal_complete'])

class CompleteCatalogTransitionTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.q=c.read(c.ROOT/c.Q)
  admission=c.ROOT/c.FOLDER
  if admission.exists():
   import zipfile
   with zipfile.ZipFile(admission/'metadata-before.zip')as archive:cls.before={n:archive.read(n)for n in c.META}
  else:cls.before={n:(c.ROOT/n).read_bytes()for n in c.META}
  cls.registry=c.read(c.ROOT/c.prior.FOLDER/'REGISTRY.json')
 def test_whole_transition_preserves_all_original_observations_and_reviews(self):
  after,registry,coverage=c.transition(c.ROOT,self.before,self.registry,self.q)
  self.assertEqual(after[c.META[0]],self.before[c.META[0]])
  self.assertEqual(after[c.META[7]],self.before[c.META[7]])
  old_inventory,new_inventory=[json.loads(value)for value in [self.before[c.META[1]],after[c.META[1]]]]
  for a,b in zip(old_inventory,new_inventory,strict=True):
   if a['id']!='juicer':self.assertEqual(a,b)
  self.assertEqual(len(registry),492)
  self.assertEqual(coverage['new_family_credit'],1)
  self.assertEqual(coverage['new_source_review_credit'],0)
  self.assertFalse(coverage['whole_goal_complete'])
 def test_missing_complete_normalized_failure_proof_withholds_admission(self):
  bad=copy.deepcopy(self.q);bad['complete_original_normalized_CLI_FAIL2']=False
  with self.assertRaises(Exception):c.transition(c.ROOT,self.before,self.registry,bad)
 def test_changed_whole_input_population_withholds_admission(self):
  bad=copy.deepcopy(self.q);bad['complete_original_pairs']=499999
  with self.assertRaises(Exception):c.transition(c.ROOT,self.before,self.registry,bad)
 def test_repeated_family_admission_cannot_double_count(self):
  after,registry,_=c.transition(c.ROOT,self.before,self.registry,self.q)
  with self.assertRaises(Exception):c.transition(c.ROOT,after,registry,self.q)
 def test_source_patch_or_native_refit_cannot_be_claimed(self):
  for key,value in [('no_upstream_source_patches',False),('native_normalization_refit',True),('whole_goal_complete',True)]:
   bad=copy.deepcopy(self.q);bad[key]=value
   with self.subTest(key=key):
    with self.assertRaises(Exception):c.qualification(bad)

if __name__=='__main__':unittest.main()
