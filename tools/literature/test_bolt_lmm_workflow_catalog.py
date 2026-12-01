"""Preserve the whole catalog and refuse weakened BOLT workflow admission."""
import argparse
import copy
import json
from pathlib import Path
import re
import sys
import unittest
import bolt_lmm_workflow_catalog as c


class BoltLmmCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before, cls.registry = c.predecessor(c.ROOT); cls.q = c.read(c.ROOT / c.Q)
        cls.after, cls.following, cls.coverage = c.transition(c.ROOT, cls.before, cls.registry, cls.q)

    def test_complete_counts_and_every_prior_review(self):
        old, new = [json.loads(m[c.META[7]]) for m in [self.before, self.after]]
        self.assertEqual(2094, len(old['reviews'])); self.assertEqual(2097, len(new['reviews']))
        self.assertEqual(old['reviews'], new['reviews'][:-3])
        self.assertEqual(c.read(c.ROOT / c.SOURCE_REVIEW)['primary_review_candidates'], new['reviews'][-3:])
        self.assertEqual(c.totals(), c.validate(*[json.loads(self.after[c.META[i]]) for i in [0, 1, 2, 7]], self.following))
        self.assertEqual((1, 0, 3, 0), tuple(self.coverage[k] for k in ['new_family_credit', 'new_native_family_credit', 'new_primary_review_credit', 'recovered_observations']))

    def test_every_unrelated_provider_and_inventory_entry(self):
        for old, new in [(self.registry, self.following), (json.loads(self.before[c.META[1]]), json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old), len(new)); by_id = {t['id']: t for t in new}
            for tool in old:
                if tool['id'] != 'bolt-lmm': self.assertEqual(tool, by_id[tool['id']])
                else:
                    self.assertEqual('method-overlap', tool['current_coverage'])
                    self.assertEqual('upstream-adapter-validated', by_id['bolt-lmm']['current_coverage'])
                    self.assertEqual(c.ENTRY, by_id['bolt-lmm']['existing_source'])

    def test_all_raw_anchors_null_versions_and_unrelated_uses(self):
        following = {p['paper_id']: p for p in json.loads(self.after[c.META[0]])}
        allowed = {'use_summary', 'implementation_scope_note', 'supporting_evidence', 'review_status', 'evidence_selection', 'source_role_qualification'}
        for paper in json.loads(self.before[c.META[0]]):
            new = following[paper['paper_id']]
            self.assertEqual({k: v for k, v in paper.items() if k != 'tools'}, {k: v for k, v in new.items() if k != 'tools'})
            self.assertEqual(len(paper['tools']), len(new['tools']))
            for use, current in zip(paper['tools'], new['tools']):
                if use['tool_id'] == 'bolt-lmm':
                    self.assertEqual({k: v for k, v in use.items() if k not in allowed}, {k: v for k, v in current.items() if k not in allowed})
                    self.assertIsNone(current['version_reported_near_name'])
                else: self.assertEqual(use, current)

    def test_supporting_versions_remain_distinct_from_author_commands(self):
        roles = self.coverage['per_paper_roles']; self.assertEqual(c.MEMBERS, list(roles))
        self.assertEqual(['2.1', None, '2.3.4'], [roles[p]['reported_version'] for p in c.MEMBERS])
        self.assertEqual([[45, 51], [], [34]], [roles[p]['version_support_indices'] for p in c.MEMBERS])
        self.assertEqual([True, False, True], [roles[p]['reported_edition_available_in_qualified_workflow'] for p in c.MEMBERS])
        self.assertIsNone(roles['P132']['selected_runtime_edition'])
        self.assertEqual(dict(whole_blood=17848, t_cells=822, b_cells=758, monocytes=899), roles['P132']['reported_molecular_qtl_populations'])
        self.assertIn('100 LOCO', roles['P132']['reported_molecular_qtl_covariates'])
        self.assertIn('No additional BOLT covariates', roles['P136']['reported_covariates'])
        self.assertIn('PI_HAT>0.25', roles['P136']['remaining_scope'])
        for role in roles.values():
            self.assertIsNone(role['raw_version_reported_near_name'])
            self.assertFalse(role['historical_author_runtime_authenticated']); self.assertFalse(role['exact_author_recipe_qualified'])
            self.assertFalse(role['whole_paper_reproduced']); self.assertTrue(role['new_analysis_profile_requires_explicit_choice'])

    def test_availability_alternatives_and_reml_earn_no_primary_use(self):
        papers = {p['paper_id']: p for p in json.loads(self.after[c.META[0]])}
        reviews = json.loads(self.after[c.META[7]])['reviews']
        for pid in ['P149', 'P204']:
            self.assertFalse(any(u['tool_id'] == 'bolt-lmm' for u in papers[pid]['tools']))
            self.assertFalse(any(r['tool_id'] == 'bolt-lmm' and r['pmcid'] == papers[pid]['pmcid'] for r in reviews))
        self.assertTrue(c.read(c.ROOT / c.SOURCE_REVIEW)['bolt_reml_is_distinct'])

    def test_exact_predecessor_and_intact_report_history(self):
        before, registry = c.predecessor(c.ROOT)
        self.assertEqual(self.before, before); self.assertEqual(self.registry, registry)
        self.assertFalse((c.ROOT / c.FOLDER / 'metadata-before.zip').exists())
        for name in c.META[3:7]: self.assertTrue(self.after[name].endswith(self.before[name]))
        for name in c.META[8:]:
            history = self.before[name].split(b'<body>', 1)[1].split(b'<site-header root="./"></site-header>', 1)[0]
            self.assertIn(history, self.after[name]); self.assertIn(b'<details id="bolt-lmm-history">', self.after[name])
            for text in [b'id="gwama-workflow-notice"', b'SKIP3/exit3', b'FAIL2/exit2', b'gnu-openblas-source']:
                self.assertIn(text, self.after[name])
        match = re.search(rb'<script id="review-data" type="application/json">(.*?)</script>', self.after[c.META[8]], re.S)
        self.assertEqual(dict(papers=json.loads(self.after[c.META[0]]), tools=json.loads(self.after[c.META[1]]), summary=json.loads(self.after[c.META[2]])), json.loads(match[1]))

    def test_exact_review_inverse_and_refusal_of_old_or_extra_edits(self):
        before, after = self.before[c.META[7]], self.after[c.META[7]]
        compat = c.review_compatibility(before, after)
        self.assertEqual(before, c.prior.prior.reverse_delta(after, compat['paths'][0]))
        for mutate in [lambda v: v['reviews'][0].__setitem__('use_summary', 'changed'),
            lambda v: v['reviews'].append(copy.deepcopy(v['reviews'][-1])), lambda v: v['reviews'].pop(), lambda v: v.__setitem__('extra', True)]:
            value = json.loads(after); mutate(value)
            with self.assertRaises(ValueError): c.review_compatibility(before, c.encoded(value))

    def refuse(self, mutate):
        q = copy.deepcopy(self.q); mutate(q)
        with self.assertRaises(ValueError): c.qualification(q)

    def test_no_source_patch_model_refit_biological_or_extra_credit(self):
        for key in ['local_wsl_created_or_enabled', 'original_source_patched', 'upstream_binary_or_participant_data_bundled',
            'entire_upstream_command_surface_qualified', 'native_reimplements_bolt_model_fit', 'author_recipe_reproduced',
            'biological_dataset_validated', 'whole_goal_complete']:
            self.refuse(lambda q, k=key: q.__setitem__(k, True))
        self.refuse(lambda q: q.__setitem__('new_catalog_family_credit', 1))
        self.refuse(lambda q: q.__setitem__('new_primary_reviews_admitted', 3))
        self.refuse(lambda q: q.__setitem__('qualification_is_not_execution_authentication', False))

    def test_both_source_editions_and_all_exact_head_ci_jobs(self):
        self.refuse(lambda q: q['github_ci']['jobs'].pop())
        self.refuse(lambda q: q['github_ci']['jobs'][0].__setitem__('conclusion', 'skipped'))
        self.refuse(lambda q: q['github_ci']['original_linux'].pop('2.1'))
        self.refuse(lambda q: q['github_ci'].__setitem__('source_commit', '0' * 40))

    def test_complete_table_row_replay_and_native_test_populations(self):
        for key in ['complete_original_cases', 'complete_original_output_rows', 'exact_original_tables_compared', 'complete_replay_files_compared']:
            self.refuse(lambda q, k=key: q['github_ci']['original_linux']['2.3.4'].__setitem__(k, 1))
        self.refuse(lambda q: q['totals'].__setitem__('complete_output_rows', 1))
        self.refuse(lambda q: q['junit']['2.1'].__setitem__('skipped', 1))
        self.refuse(lambda q: q['junit']['2.3.4'].__setitem__('source_probability_pairs', 1))

    def test_all_actual_commands_and_zero_exit_numerical_failure(self):
        def r(q): return q['github_ci']['original_linux']['2.1']
        self.refuse(lambda q: r(q)['commands'].pop())
        self.refuse(lambda q: r(q)['commands'][-1].__setitem__('exit', 0))
        self.refuse(lambda q: next(x for x in r(q)['commands'] if x['label'] == 'original-numerical-nonconvergence').__setitem__('exit', 0))
        self.refuse(lambda q: r(q)['original_nonconvergence_process'].__setitem__('process_exit_code', 1))
        self.refuse(lambda q: r(q)['complete_positive_original_processes']['fresh-replay'].pop())

    def test_exact_provider_classes_compiler_and_private_licence(self):
        def r(q): return q['github_ci']['original_linux']['2.3.4']
        self.refuse(lambda q: r(q)['compiled_classes'].pop(next(iter(r(q)['compiled_classes']))))
        self.refuse(lambda q: r(q)['producer'].__setitem__('sha256', '0' * 64))
        self.refuse(lambda q: r(q).__setitem__('provider', 'prebuilt'))
        self.refuse(lambda q: r(q)['source_build_record']['source_build']['compiler'].__setitem__('sha256', '0' * 64))
        self.refuse(lambda q: q['github_ci']['original_linux']['2.1']['source_build_record'].__setitem__('academic_noncommercial_acknowledged', False))

    def test_bgen_all_records_direct_original_and_synthetic_covariate_scope(self):
        def b(q): return q['github_ci']['original_linux']['2.3.4']['additional_bgen']
        self.refuse(lambda q: b(q).__setitem__('explicit_extra_quantitative_columns', 99))
        self.refuse(lambda q: b(q).__setitem__('original_expression_pcs_reconstructed', True))
        self.refuse(lambda q: b(q).__setitem__('independent_complete_original_tables_compared', 1))
        self.refuse(lambda q: b(q).__setitem__('exact_hardcall_cross_format_cells', 1))
        self.refuse(lambda q: b(q)['complete_native_summary']['input_census']['formats']['bgen'].__setitem__('expected_output_rows', 32))
        self.refuse(lambda q: b(q)['complete_native_summary'].__setitem__('native_recomputes_mixed_model_fit', True))

    def test_all_portable_capsules_identical_jar_no_runtime_or_implicit_install(self):
        def p(q): return q['github_ci']['linux_capsules_native_verified_on_windows_with_identical_jar']['2.3.4']
        self.refuse(lambda q: p(q)['capsules'].pop())
        self.refuse(lambda q: p(q)['producer'].__setitem__('sha256', '0' * 64))
        self.refuse(lambda q: p(q)['capsules'][0].__setitem__('original_runtime_present', True))
        self.refuse(lambda q: p(q)['capsules'][1].__setitem__('complete_jobs', 0))
        self.refuse(lambda q: p(q).__setitem__('windows_analysis_exit', 0))
        self.refuse(lambda q: p(q).__setitem__('implicit_installation', True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--out', type=Path, required=True); args = parser.parse_args()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(BoltLmmCatalogTests))
    if not result.wasSuccessful(): sys.exit(1)
    names = ['tools/literature/bolt_lmm_workflow_catalog.py', 'tools/literature/test_bolt_lmm_workflow_catalog.py']
    record = dict(status='PASSED_BOLT_LMM_METADATA_PRESERVATION_AND_ADMISSION_TESTS', tests=result.testsRun,
        failures=0, errors=0, skipped=0, source_sha256={n: c.pin(c.ROOT / n)['sha256'] for n in names},
        qualifies_original_runtime=False, original_runtime_execution_performed=False, catalog_credit=0, whole_goal_complete=False)
    with args.out.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))
