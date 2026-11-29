import copy,unittest
import juicer_qc_catalog as c

def qualified():return copy.deepcopy(c.read(c.ROOT/c.Q))

class JuicerQcCatalogTests(unittest.TestCase):
 def test_complete_scoped_qualification_is_accepted(self):c.qualification(qualified())
 def test_component_does_not_inflate_native_or_upstream_family_credit(self):
  for key in ['new_family_credit','new_native_family_credit']:
   q=qualified();q[key]=1
   with self.assertRaises(ValueError):c.qualification(q)
 def test_source_failures_cannot_be_hidden_or_repaired_into_estimates(self):
  for key in ['sparse_original_numeric_test_errors_withheld','zero_threshold_withheld','whole_input_capacity_failure_withheld','immutable_saved_input_tampering_withheld']:
   q=qualified();q[key]=False
   with self.assertRaises(ValueError):c.qualification(q)
 def test_complete_source_populations_and_search_path_must_be_retained(self):
  for key,value in [('original_fixed_genome_size',300),('complete_generated_coverage_rows',100),('complete_fresh_contact_rows',100),('exact_original_search_evaluations',1),('original_resolution_bp',50)]:
   q=qualified();q[key]=value
   with self.assertRaises(ValueError):c.qualification(q)
 def test_native_extension_and_unimplemented_pipeline_claims_are_explicit(self):
  for key,value in [('reference_size_profile_explicitly_native_extension',False),('full_juicer_family_implemented',True),('downstream_juicer_tools_implemented',True),('author_qc_thresholds_certified',True),('saved_scientific_identities_refreshed',True)]:
   q=qualified();q[key]=value
   with self.assertRaises(ValueError):c.qualification(q)
 def test_full_objective_and_all_family_counts_remain_unchanged(self):
  a,b=c.prior.totals(),c.totals()
  self.assertEqual((b['papers'],b['named_labels'],b['provider_definitions'],b['observations']),(250,453,492,2743))
  self.assertEqual((b['reviewed_uses'],b['pending_uses']),(2045,698));self.assertEqual(b['native']+b['upstream'],190)
  for key in ['native','upstream','scoped_families','missing_labels']:self.assertEqual(a[key],b[key])
  self.assertFalse(b['whole_goal_complete'])

if __name__=='__main__':unittest.main()
