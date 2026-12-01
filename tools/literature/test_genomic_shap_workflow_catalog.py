"""Catalog preservation and qualification-admission mutation controls, not runtime tests."""
import argparse
import copy
import json
from pathlib import Path
import sys
import unittest

import genomic_shap_workflow_catalog as c


class GenomicShapCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before, cls.registry = c.predecessor(c.ROOT)
        cls.q = c.read(c.ROOT / c.Q)
        cls.after, cls.following_registry, cls.coverage = c.transition(c.ROOT,cls.before,cls.registry,cls.q)

    def test_complete_counts_and_every_review_byte_are_unchanged(self):
        self.assertEqual(self.before[c.META[7]],self.after[c.META[7]])
        self.assertEqual(2089,len(json.loads(self.after[c.META[7]])['reviews']))
        values = [json.loads(self.after[c.META[i]]) for i in [0,1,2,7]]
        self.assertEqual(c.totals(),c.prior.validate(*values,self.following_registry))
        self.assertEqual(0,self.coverage['new_family_credit'])
        self.assertEqual(0,self.coverage['new_native_family_credit'])
        self.assertEqual(0,self.coverage['new_primary_review_credit'])
        self.assertEqual(0,self.coverage['recovered_observations'])

    def test_all_unrelated_providers_labels_and_native_tree_entry_remain_exact(self):
        for old,new in [(self.registry,self.following_registry),(json.loads(self.before[c.META[1]]),json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old),len(new)); following={t['id']:t for t in new}
            for tool in old:
                if tool['id']!='shap':self.assertEqual(tool,following[tool['id']])
                else:
                    self.assertEqual(tool['existing_source'],following['shap']['existing_source'])
                    self.assertEqual('native-subset-validated',following['shap']['current_coverage'])
            operations=following['shap']['qualified_operations']
            self.assertEqual({'native_tree_path','original_genomic_dinuc100'},set(operations))
            self.assertEqual(c.prior.Q,operations['native_tree_path']['qualification'])
            self.assertEqual(c.Q,operations['original_genomic_dinuc100']['qualification'])

    def test_only_two_target_role_annotations_change_and_every_raw_field_remains(self):
        following={p['paper_id']:p for p in json.loads(self.after[c.META[0]])}
        for paper in json.loads(self.before[c.META[0]]):
            new=following[paper['paper_id']]
            self.assertEqual({k:v for k,v in paper.items() if k!='tools'},{k:v for k,v in new.items() if k!='tools'})
            for use in paper['tools']:
                current=next(u for u in new['tools'] if u['tool_id']==use['tool_id'])
                if paper['paper_id'] in c.MEMBERS and use['tool_id']=='shap':
                    self.assertEqual({k:v for k,v in use.items() if k!='source_role_qualification'},
                                     {k:v for k,v in current.items() if k!='source_role_qualification'})
                    self.assertIsNone(current['version_reported_near_name'])
                    role=current['source_role_qualification']
                    self.assertFalse(role['native_component_available'])
                    self.assertTrue(role['original_genomic_upstream_component_available'])
                    self.assertFalse(role['exact_author_recipe_qualified'])
                    self.assertEqual(c.MEMBERS[paper['paper_id']],role['complete_model_results'])
                else:self.assertEqual(use,current)

    def test_prior_metadata_reconstruction_reuses_existing_fixture_and_keeps_other_pages(self):
        reconstructed,registry=c.predecessor(c.ROOT)
        self.assertEqual(self.before,reconstructed);self.assertEqual(self.registry,registry)
        self.assertFalse((c.ROOT/c.FOLDER/'metadata-before.zip').exists())
        for name in c.META[3:7]:self.assertTrue(self.after[name].endswith(self.before[name]))
        for name in c.META[8:]:
            self.assertIn(b'id="shap-workflow-notice"',self.after[name])
            self.assertIn(b'id="genomic-shap-workflow-notice"',self.after[name])
            self.assertIn(b'<details id="genomic-shap-history">',self.after[name])
            self.assertLess(self.after[name].index(b'id="genomic-shap-history"'),self.after[name].index(b'id="shap-workflow-notice"'))
            marker=b'<site-header root="./"></site-header>'
            old=self.before[name].split(b'<body>',1)[1].split(marker,1)[0]
            self.assertIn(old,self.after[name])
        before=copy.deepcopy(self.before);summary=json.loads(before[c.META[2]]);summary['reviewed_tool_uses']+=1
        before[c.META[2]]=c.encoded(summary)
        with self.assertRaises(ValueError):c.transition(c.ROOT,before,self.registry,self.q)

    def refuse(self,change):
        q=copy.deepcopy(self.q);change(q)
        with self.assertRaises(ValueError):c.qualification(q)

    def test_extra_family_biological_whole_package_or_author_claim_is_refused(self):
        for field in ['original_fork_patched','biological_dataset_validated','author_recipe_reproduced','whole_shap_package_admitted','whole_goal_complete']:
            self.refuse(lambda q:q.__setitem__(field,True))
        self.refuse(lambda q:q.__setitem__('new_catalog_family_credit',1))

    def test_original_fork_and_runtime_are_not_replaceable(self):
        for field,value in [('fork_commit','other'),('fork_version','0.42.1'),('python_version','3.12.0'),('source_patched',True)]:
            self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls']['runtime'].__setitem__(field,value))
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls']['runtime']['expected_distributions'].__setitem__('tensorflow','2.15.0'))

    def test_missing_duplicated_or_failed_platforms_and_jobs_are_refused(self):
        self.refuse(lambda q:q['github_ci']['original_profiles'].pop())
        self.refuse(lambda q:q['github_ci']['original_profiles'].__setitem__(0,copy.deepcopy(q['github_ci']['original_profiles'][1])))
        self.refuse(lambda q:q['github_ci']['jobs'][0].__setitem__('conclusion','skipped'))
        self.refuse(lambda q:q['github_ci']['jobs'].pop())

    def test_rows_models_classes_sequence_length_and_complete_values_cannot_be_trimmed(self):
        for field in c.CASE_FIELDS:
            self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls']['cases'][2].__setitem__(
                field,q['github_ci']['original_profiles'][0]['complete_controls']['cases'][2][field]+1))
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls'].__setitem__('complete_original_values_compared',100))
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls']['tolerance'].__setitem__('absolute',1e-2))

    def test_reference_background_and_saved_or_fresh_replay_cannot_be_substituted(self):
        for field,value in [('reference_sequences_per_input',250),('native_saved_replay','FAIL'),('fresh_original_replay','NOT_RUN'),('all_original_rows_models_classes_bases_retained',False)]:
            self.refuse(lambda q:q['github_ci']['original_profiles'][0]['complete_controls']['cases'][0].__setitem__(field,value))
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'][0]['fresh_original_replay']['complete_numeric_files_compared'].pop())
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'][0]['fresh_original_replay'].__setitem__('source_reexecuted',False))

    def test_original_execution_dimensions_dtype_cpu_and_every_model_output_are_required(self):
        def model(q):return q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'][2]['original_execution']['all_models'][0]
        self.refuse(lambda q:model(q).__setitem__('input_dtype','float64'))
        self.refuse(lambda q:model(q)['session_devices'][0].__setitem__('device_type','GPU'))
        self.refuse(lambda q:model(q)['files']['hypothetical'].__setitem__('shape',[1,1,1,4]))
        self.refuse(lambda q:model(q)['files']['hypothetical']['pin'].__setitem__('bytes',8))
        self.refuse(lambda q:q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'][2]['original_execution']['all_models'].pop())

    def test_negative_control_prefix_live_worker_or_false_fresh_worker_claim_is_refused(self):
        def negative(q):return q['github_ci']['original_profiles'][0]['negative_controls']
        self.refuse(lambda q:negative(q)['cases'].pop())
        self.refuse(lambda q:negative(q)['cases'][0].__setitem__('complete_result_admitted',True))
        self.refuse(lambda q:negative(q)['cases'][0].__setitem__('actual_exit',0))
        self.refuse(lambda q:negative(q)['cases'][5]['observed_owned_processes'][0].__setitem__('same_identity_alive',True))
        self.refuse(lambda q:next(v for v in negative(q)['cases'] if v['saved_verification_refusal']).__setitem__('original_worker_started',True))

    def test_portable_native_verification_requires_both_directions_without_original_paths(self):
        def portable(q):return q['github_ci']['opposite_platform_saved_verification']
        self.refuse(lambda q:portable(q).pop())
        for field,value in [('exit_code',2),('source_reexecuted',True),('original_producer_paths_available',True)]:
            self.refuse(lambda q:portable(q)[0]['result'].__setitem__(field,value))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(GenomicShapCatalogTests))
    if not result.wasSuccessful():sys.exit(1)
    names=['tools/literature/genomic_shap_workflow_catalog.py','tools/literature/test_genomic_shap_workflow_catalog.py']
    record=dict(status='PASSED_GENOMIC_SHAP_METADATA_PRESERVATION_AND_ADMISSION_TESTS',tests=result.testsRun,
        failures=0,errors=0,skipped=0,source_sha256={n:c.pin(c.ROOT/n)['sha256'] for n in names},
        qualifies_original_runtime=False,original_runtime_execution_performed=False,catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))
