import copy,unittest
import hicpro_catalog as c
def qualified():
 return dict(schema_version=1,status='PASS_SCOPED_ORIGINAL_HICPRO310_SOURCE_AND_NATIVE_WORKFLOW',original_version='3.1.0',original_source_commit='de77ff9cc9dd927989e661f74454aeac24a61791',original_dependency_packages=259,separate_build_helper_packages=4,original_tracked_source_entries=109,original_public_profiles=2,pairs_per_public_profile=500000,complete_public_reference_contigs=236,native_public_profiles_by_host={'Linux':2,'Windows':2},public_control_ICE_fits=4,public_control_nonconverged_ICE_fits=3,unconverged_normalizations_admitted=False,full_original_nonconvergence_CLI_FAIL2_controls=1,generated_samples=2,generated_technical_libraries=3,generated_whole_pairs=432,generated_converged_ICE_replays=4,portable_native_hosts=['Linux','Windows'],java_tests=115,primary_source_papers=250,primary_named_contexts=4,all_original_and_failed_artifacts_retained=True,old_runtime_reports_refreshed=False,independent_native_ICE_refit=False,author_whole_papers_reproduced=False,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=4)
class HicProCatalogTests(unittest.TestCase):
 def test_exact_literal_dispatch_inverse_preserves_all_prior_bytes(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();c.dispatch_bytes(before,after);record=c.compatibility(c.ROOT);self.assertEqual(len(record['paths'][0]['edits']),2);self.assertEqual(c.reverse_delta(after,record['paths'][0]),before)
 def test_unrelated_dispatch_change_cannot_use_the_inverse(self):
  before=(c.ROOT/c.OLD_CLI).read_bytes();after=(c.ROOT/c.CLI).read_bytes();self.assertIn(b'genomic-signal',after)
  with self.assertRaises(ValueError):c.dispatch_bytes(before,after.replace(b'genomic-signal',b'changed-other-command',1))
 def test_historical_view_maps_only_the_reviewed_shared_dispatcher(self):
  view=c.PriorRoot(c.ROOT);self.assertEqual(view/c.CLI,c.ROOT/c.OLD_CLI);self.assertEqual(view/'src/main/java/org/jlinalg/cli/SaigeGeneAudit.java',c.ROOT/'src/main/java/org/jlinalg/cli/SaigeGeneAudit.java')
 def test_complete_failure_aware_qualification_is_accepted(self):c.qualification(c.ROOT,qualified())
 def test_original_nonconvergence_cannot_be_hidden_or_admitted(self):
  for key,value in [('unconverged_normalizations_admitted',True),('public_control_nonconverged_ICE_fits',0),('full_original_nonconvergence_CLI_FAIL2_controls',0)]:
   q=qualified();q[key]=value
   with self.assertRaises(ValueError):c.qualification(c.ROOT,q)
 def test_no_extra_native_or_paper_credit_and_no_saved_identity_refresh(self):
  for key,value in [('new_native_family_credit',1),('author_whole_papers_reproduced',True),('old_runtime_reports_refreshed',True),('all_original_and_failed_artifacts_retained',False)]:
   q=qualified();q[key]=value
   with self.assertRaises(ValueError):c.qualification(c.ROOT,q)
 def test_catalog_totals_preserve_full_objective_and_exact_review_population(self):
  totals=c.totals();self.assertEqual((totals['papers'],totals['named_labels'],totals['provider_definitions'],totals['observations']),(250,453,492,2743));self.assertEqual(totals['reviewed_uses']+totals['pending_uses'],2743);self.assertEqual(totals['native']+totals['upstream'],190);self.assertFalse(totals['whole_goal_complete'])
if __name__=='__main__':unittest.main()
