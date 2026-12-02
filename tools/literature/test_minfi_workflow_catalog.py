"""Preserve the whole catalog and refuse weakened BOLT workflow admission."""
import argparse
import copy
import json
from pathlib import Path
import re
import sys
import unittest
import minfi_workflow_catalog as c


class MinfiCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before, cls.registry = c.predecessor(c.ROOT); cls.q = c.read(c.ROOT / c.Q)
        cls.after, cls.following, cls.coverage = c.transition(c.ROOT, cls.before, cls.registry, cls.q)

    def test_complete_counts_and_every_prior_review(self):
        old, new = [json.loads(m[c.META[7]]) for m in [self.before, self.after]]
        self.assertEqual(2097, len(old['reviews'])); self.assertEqual(2100, len(new['reviews']))
        self.assertEqual(old['reviews'], new['reviews'][:-3])
        self.assertEqual(c.read(c.ROOT / c.SOURCE_REVIEW)['primary_review_candidates'], new['reviews'][-3:])
        self.assertEqual(c.totals(), c.validate(*[json.loads(self.after[c.META[i]]) for i in [0, 1, 2, 7]], self.following))
        self.assertEqual((1, 0, 3, 0), tuple(self.coverage[k] for k in ['new_family_credit', 'new_native_family_credit', 'new_primary_review_credit', 'recovered_observations']))

    def test_every_unrelated_provider_and_inventory_entry(self):
        for old, new in [(self.registry, self.following), (json.loads(self.before[c.META[1]]), json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old), len(new)); by_id = {t['id']: t for t in new}
            for tool in old:
                if tool['id'] != 'minfi': self.assertEqual(tool, by_id[tool['id']])
                else:
                    self.assertEqual('missing', tool['current_coverage'])
                    self.assertEqual('upstream-adapter-validated', by_id['minfi']['current_coverage'])
                    self.assertEqual(c.ENTRY, by_id['minfi']['existing_source'])

    def test_all_raw_anchors_null_versions_and_unrelated_uses(self):
        following = {p['paper_id']: p for p in json.loads(self.after[c.META[0]])}
        allowed = {'use_summary', 'implementation_scope_note', 'supporting_evidence', 'review_status', 'evidence_selection', 'source_role_qualification'}
        for paper in json.loads(self.before[c.META[0]]):
            new = following[paper['paper_id']]
            self.assertEqual({k: v for k, v in paper.items() if k != 'tools'}, {k: v for k, v in new.items() if k != 'tools'})
            self.assertEqual(len(paper['tools']), len(new['tools']))
            for use, current in zip(paper['tools'], new['tools']):
                if use['tool_id'] == 'minfi':
                    self.assertEqual({k: v for k, v in use.items() if k not in allowed}, {k: v for k, v in current.items() if k not in allowed})
                    self.assertEqual(c.source.ROLES[paper['paper_id']]['reported_version'],current['version_reported_near_name'])
                else: self.assertEqual(use, current)

    def test_reported_and_unreported_editions_and_qc_remain_distinct(self):
        roles=self.coverage['per_paper_roles'];self.assertEqual(c.MEMBERS,list(roles))
        self.assertEqual(['1.40.0',None,None],[roles[p]['reported_version'] for p in c.MEMBERS])
        self.assertEqual(['1.40.0',None,None],[roles[p]['raw_version_reported_near_name'] for p in c.MEMBERS])
        self.assertIn('function unreported',roles['P086']['reported_operations'][1])
        self.assertEqual([9],roles['P173']['supporting_indices'])
        self.assertIn('p<0.02',roles['P173']['reported_detection_rule'])
        self.assertEqual('Remove low detection p values (p<0.001).',roles['P185']['literal_detection_removal_rule'])
        for role in roles.values():
            self.assertFalse(role['historical_author_runtime_authenticated']);self.assertFalse(role['historical_author_build_flags_inferred'])
            self.assertFalse(role['exact_author_recipe_qualified']);self.assertFalse(role['whole_paper_reproduced'])
            self.assertTrue(role['new_analysis_profile_requires_explicit_choice'])

    def test_bibliographic_bumphunter_context_earns_no_minfi_use(self):
        papers={p['paper_id']:p for p in json.loads(self.after[c.META[0]])};reviews=json.loads(self.after[c.META[7]])['reviews']
        self.assertFalse(any(u['tool_id']=='minfi' for u in papers['P092']['tools']))
        self.assertFalse(any(r['tool_id']=='minfi' and r['pmcid']==papers['P092']['pmcid'] for r in reviews))
        audit=c.read(c.ROOT/c.SOURCE_REVIEW);self.assertEqual(4,len(audit['remaining_text_contexts']));self.assertEqual(2,len(audit['attribute_contexts']))
        self.assertIn('bumphunter1.36.0',audit['bibliographic_only_paper_disposition']['P092'])

    def test_exact_predecessor_and_intact_report_history(self):
        before, registry = c.predecessor(c.ROOT)
        self.assertEqual(self.before, before); self.assertEqual(self.registry, registry)
        self.assertFalse((c.ROOT / c.FOLDER / 'metadata-before.zip').exists())
        for name in c.META[3:7]: self.assertTrue(self.after[name].endswith(self.before[name]))
        for name in c.META[8:]:
            history = self.before[name].split(b'<body>', 1)[1].split(b'<site-header root="./"></site-header>', 1)[0]
            self.assertIn(history, self.after[name]); self.assertIn(b'<details id="minfi-history">', self.after[name])
            for text in [b'id="bolt-lmm-workflow-notice"', b'SKIP3/exit3', b'FAIL2/exit2', b'supported serial']:
                self.assertIn(text, self.after[name])
        match = re.search(rb'<script id="review-data" type="application/json">(.*?)</script>', self.after[c.META[8]], re.S)
        self.assertEqual(dict(papers=json.loads(self.after[c.META[0]]), tools=json.loads(self.after[c.META[1]]), summary=json.loads(self.after[c.META[2]])), json.loads(match[1]))

    def test_exact_review_inverse_and_refusal_of_old_or_extra_edits(self):
        before, after = self.before[c.META[7]], self.after[c.META[7]]
        compat = c.review_compatibility(before, after)
        self.assertEqual(before, c.prior.prior.prior.reverse_delta(after, compat['paths'][0]))
        for mutate in [lambda v: v['reviews'][0].__setitem__('use_summary', 'changed'),
            lambda v: v['reviews'].append(copy.deepcopy(v['reviews'][-1])), lambda v: v['reviews'].pop(), lambda v: v.__setitem__('extra', True)]:
            value = json.loads(after); mutate(value)
            with self.assertRaises(ValueError): c.review_compatibility(before, c.encoded(value))

    def refuse(self, mutate):
        q = copy.deepcopy(self.q); mutate(q)
        with self.assertRaises(ValueError): c.qualification(q)

    def test_no_source_patch_model_refit_biological_or_extra_credit(self):
        for key in ['local_wsl_created_or_enabled', 'original_source_patched', 'runtime_payload_or_participant_data_bundled',
            'entire_upstream_command_surface_qualified', 'native_reimplements_normalization_fit', 'author_recipe_reproduced',
            'biological_dataset_validated', 'historical_author_build_flags_inferred', 'whole_goal_complete']:
            self.refuse(lambda q, k=key: q.__setitem__(k, True))
        self.refuse(lambda q: q.__setitem__('new_catalog_family_credit', 1))
        self.refuse(lambda q: q.__setitem__('new_primary_reviews_admitted', 3))
        self.refuse(lambda q: q.__setitem__('qualification_is_not_execution_authentication', False))

    def test_exact_successful_ci_and_explicit_serial_provider(self):
        self.refuse(lambda q:q['github_ci'].__setitem__('conclusion','failure'))
        self.refuse(lambda q:q['github_ci'].__setitem__('source_commit','0'*40))
        self.refuse(lambda q:q['github_ci'].__setitem__('run',46807706471))
        self.refuse(lambda q:q['actual_runtime_setup'].__setitem__('provider_profile','original-threaded'))
        self.refuse(lambda q:q['actual_runtime_setup']['preprocessCore_serial_source'].__setitem__('configure_args',''))

    def test_every_full_cohort_profile_production_and_replay(self):
        self.refuse(lambda q:q['complete_control_results']['controls'].pop('EPIC-funnorm'))
        self.refuse(lambda q:q['complete_control_results']['controls']['450k-quantile']['repetitions'].pop())
        self.refuse(lambda q:q['complete_control_results']['controls']['EPIC-noob-quantile'].__setitem__('expected_samples',2))
        self.refuse(lambda q:q['complete_control_results']['controls']['450k-noob'].__setitem__('status','FAIL2'))
        self.refuse(lambda q:q['complete_control_results'].__setitem__('all_input_arrays_and_IDAT_addresses_selected',False))

    def test_all_original_cells_native_markers_and_populations(self):
        def r(q):return q['complete_control_results']['controls']['EPIC-raw']['repetitions'][0]
        self.refuse(lambda q:r(q)['native'].__setitem__('cells_scanned',1))
        self.refuse(lambda q:r(q)['native'].__setitem__('native_accessor_comparisons',1))
        self.refuse(lambda q:r(q)['native']['per_assay']['beta'].__setitem__('columns',2))
        self.refuse(lambda q:r(q)['native'].__setitem__('NaN',r(q)['native']['NaN']+1))
        self.refuse(lambda q:r(q)['original'].__setitem__('raw_probes',100))
        self.refuse(lambda q:q['totals'].__setitem__('complete_original_jobs',12))

    def test_stored_assay_precedence_and_original_defaults(self):
        for profile,wrong in [('funnorm',['M','CN']),('quantile',['Beta','CN']),('raw',['M','CN'])]:
            self.refuse(lambda q,p=profile,w=wrong:q['complete_control_results']['controls']['450k-'+p]['repetitions'][0]['original'].__setitem__('stored_assays',w))
        self.refuse(lambda q:q['complete_control_results']['controls']['EPIC-funnorm']['repetitions'][0]['original'].__setitem__('original_defaults',False))
        self.refuse(lambda q:q['complete_control_results']['controls']['EPIC-funnorm']['repetitions'][0]['original'].__setitem__('source_or_namespace_modified',True))

    def test_exact_replay_all_assays_and_actual_jars_commands(self):
        def mutate(q):
            x=q['complete_control_results']['controls']['450k-noob']['repetitions'][1]['complete_assay_files']
            x.pop(next(iter(x)))
        self.refuse(mutate)
        self.refuse(lambda q:q['producing_jar'].__setitem__('sha256','0'*64))
        self.refuse(lambda q:q['compiled_Minfi_classes'].pop(next(iter(q['compiled_Minfi_classes']))))
        self.refuse(lambda q:q.__setitem__('portable_actual_jar_verifications',0))
        self.refuse(lambda q:q.__setitem__('original_execution_and_replay_commands',12))

    def test_native_tests_and_failed_threaded_attempt_remain_explicit(self):
        self.refuse(lambda q:q['junit'].__setitem__('skipped',1))
        self.refuse(lambda q:q.__setitem__('native_matrix_contracts',1))
        self.refuse(lambda q:q.__setitem__('public_link_policy_contracts',1))
        self.refuse(lambda q:q.__setitem__('retained_failed_threaded_attempt',None))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--out', type=Path, required=True); args = parser.parse_args()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MinfiCatalogTests))
    if not result.wasSuccessful(): sys.exit(1)
    names = ['tools/literature/minfi_workflow_catalog.py', 'tools/literature/test_minfi_workflow_catalog.py']
    record = dict(status='PASSED_MINFI_METADATA_PRESERVATION_AND_ADMISSION_TESTS', tests=result.testsRun,
        failures=0, errors=0, skipped=0, source_sha256={n: c.pin(c.ROOT / n)['sha256'] for n in names},
        qualifies_original_runtime=False, original_runtime_execution_performed=False, catalog_credit=0, whole_goal_complete=False)
    with args.out.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))
