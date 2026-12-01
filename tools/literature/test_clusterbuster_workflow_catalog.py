"""Whole-population preservation and admission controls; original runtime is qualified separately."""
import argparse
import copy
import json
from pathlib import Path
import re
import sys
import unittest

import clusterbuster_workflow_catalog as c


class ClusterBusterCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before, cls.registry = c.predecessor(c.ROOT)
        cls.q = c.read(c.ROOT / c.Q)
        cls.after, cls.following_registry, cls.coverage = c.transition(c.ROOT, cls.before, cls.registry, cls.q)

    def test_complete_counts_and_all_preceding_reviews_are_preserved(self):
        old, new = [json.loads(x[c.META[7]]) for x in [self.before, self.after]]
        self.assertEqual(2089, len(old['reviews'])); self.assertEqual(2091, len(new['reviews']))
        self.assertEqual(old['reviews'], new['reviews'][:-2])
        self.assertEqual(c.read(c.ROOT / c.SOURCE_REVIEW)['proposed_new_reviews'], new['reviews'][-2:])
        values = [json.loads(self.after[c.META[i]]) for i in [0, 1, 2, 7]]
        self.assertEqual(c.totals(), c.validate(*values, self.following_registry))
        self.assertEqual((1, 0, 2, 0), tuple(self.coverage[k] for k in ['new_family_credit', 'new_native_family_credit', 'new_primary_review_credit', 'recovered_observations']))
        compat = c.review_compatibility(self.before[c.META[7]], self.after[c.META[7]])
        self.assertEqual(self.before[c.META[7]], c.reverse_delta(self.after[c.META[7]], compat['paths'][0]))

    def test_every_unrelated_provider_and_inventory_entry_is_exact(self):
        for old, new in [(self.registry, self.following_registry), (json.loads(self.before[c.META[1]]), json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old), len(new)); by_id = {t['id']: t for t in new}
            for tool in old:
                if tool['id'] != 'clusterbuster':
                    self.assertEqual(tool, by_id[tool['id']])
                else:
                    self.assertEqual('missing', tool['current_coverage'])
                    self.assertEqual('upstream-adapter-validated', by_id[tool['id']]['current_coverage'])
                    self.assertEqual(c.ENTRY, by_id[tool['id']]['existing_source'])
            self.assertEqual({'native_tree_path', 'original_genomic_dinuc100'}, set(by_id['shap']['qualified_operations']))
            self.assertEqual('native-subset-validated', by_id['shap']['current_coverage'])

    def test_every_unrelated_use_and_all_raw_anchors_are_exact(self):
        following = {p['paper_id']: p for p in json.loads(self.after[c.META[0]])}
        new_review_fields = {'use_summary', 'implementation_scope_note', 'supporting_evidence', 'review_status', 'evidence_selection', 'source_role_qualification'}
        for paper in json.loads(self.before[c.META[0]]):
            new = following[paper['paper_id']]
            self.assertEqual({k: v for k, v in paper.items() if k != 'tools'}, {k: v for k, v in new.items() if k != 'tools'})
            self.assertEqual(len(paper['tools']), len(new['tools']))
            for use, current in zip(paper['tools'], new['tools']):
                if use['tool_id'] == 'clusterbuster' and paper['paper_id'] in c.MEMBERS:
                    allowed = {'source_role_qualification'} if paper['paper_id'] == 'P061' else new_review_fields
                    self.assertEqual({k: v for k, v in use.items() if k not in allowed}, {k: v for k, v in current.items() if k not in allowed})
                    self.assertIsNone(current['version_reported_near_name'])
                else:
                    self.assertEqual(use, current)

    def test_paper_roles_distinguish_reported_settings_and_downstream_requirements(self):
        roles = self.coverage['per_paper_roles']
        self.assertEqual(c.MEMBERS, list(roles))
        for pid, role in roles.items():
            self.assertIsNone(role['reported_version'])
            self.assertTrue(role['original_grouped_scanner_available'])
            self.assertFalse(role['native_hmm_available'])
            self.assertFalse(role['exact_author_recipe_qualified'])
            self.assertFalse(role['whole_paper_reproduced'])
            self.assertTrue(role['selected_profile_requires_explicit_user_choice'])
            self.assertEqual(c.PROFILE, role['selected_profile'])
            self.assertEqual(c.COMMIT, role['selected_source_commit'])
        for pid in ['P047', 'P061']:
            self.assertIsNone(roles[pid]['reported_scan_options'])
            self.assertEqual((49504, 8045), (roles[pid]['reported_motif_pwms'], roles[pid]['reported_motif_groups']))
        self.assertEqual(3, roles['P061']['downstream_cistarget_nes_cutoff'])
        self.assertIsNone(roles['P061']['clusterbuster_leading_edge_score_cutoff'])
        self.assertEqual(dict(cluster_score=0, motif_score=3), roles['P065']['reported_scan_options'])
        self.assertIsNone(roles['P065']['reported_standard_deviation_ddof'])
        self.assertIsNone(roles['P065']['reported_bedtools_merge_arguments'])

    def test_exact_metadata_reconstruction_keeps_history_and_current_embedded_payload(self):
        before, registry = c.predecessor(c.ROOT)
        self.assertEqual(self.before, before); self.assertEqual(self.registry, registry)
        self.assertFalse((c.ROOT / c.FOLDER / 'metadata-before.zip').exists())
        for name in c.META[3:7]:
            self.assertTrue(self.after[name].endswith(self.before[name]))
        marker = b'<site-header root="./"></site-header>'
        for name in c.META[8:]:
            old = self.before[name].split(b'<body>', 1)[1].split(marker, 1)[0]
            self.assertIn(old, self.after[name])
            self.assertIn(b'<details id="clusterbuster-history">', self.after[name])
            self.assertIn(b'id="genomic-shap-workflow-notice"', self.after[name])
            self.assertLess(self.after[name].index(b'id="clusterbuster-history"'), self.after[name].index(b'id="genomic-shap-workflow-notice"'))
            self.assertIn(b'SKIP3/exit3', self.after[name]); self.assertIn(b'FAIL2/exit2', self.after[name])
        match = re.search(rb'<script id="review-data" type="application/json">(.*?)</script>', self.after[c.META[8]], re.S)
        self.assertEqual(dict(papers=json.loads(self.after[c.META[0]]), tools=json.loads(self.after[c.META[1]]), summary=json.loads(self.after[c.META[2]])), json.loads(match[1]))

    def test_changed_historical_review_or_extra_review_cannot_use_compatibility(self):
        before, after = self.before[c.META[7]], self.after[c.META[7]]
        for mutate in [lambda v: v['reviews'][0].__setitem__('use_summary', 'changed'),
                       lambda v: v['reviews'].append(copy.deepcopy(v['reviews'][-1])),
                       lambda v: v['reviews'].pop(), lambda v: v.__setitem__('unrelated', True)]:
            value = json.loads(after); mutate(value)
            with self.assertRaises(ValueError):
                c.review_compatibility(before, c.encoded(value))
        changed = dict(self.before); summary = json.loads(changed[c.META[2]]); summary['reviewed_tool_uses'] += 1
        changed[c.META[2]] = c.encoded(summary)
        with self.assertRaises(ValueError):
            c.transition(c.ROOT, changed, self.registry, self.q)

    def refuse(self, mutate):
        value = copy.deepcopy(self.q); mutate(value)
        with self.assertRaises(ValueError):
            c.qualification(value)

    def test_patched_source_extra_family_or_whole_package_claim_is_refused(self):
        for field in ['original_source_patched', 'original_hmm_reimplemented_in_java', 'whole_clusterbuster_package_admitted',
                      'biological_dataset_validated', 'author_recipe_reproduced', 'whole_goal_complete', 'upstream_cpp_source_published', 'upstream_cpp_binary_published', 'local_wsl_created_or_enabled']:
            self.refuse(lambda q: q.__setitem__(field, True))
        self.refuse(lambda q: q.__setitem__('new_catalog_family_credit', 1))
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['build'].__setitem__('profile', 'other'))
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['build'].__setitem__('source_commit', 'other'))

    def test_all_jobs_profiles_and_both_native_suites_are_required(self):
        self.refuse(lambda q: q['github_ci']['jobs'].pop())
        self.refuse(lambda q: q['github_ci']['jobs'][0].__setitem__('conclusion', 'skipped'))
        self.refuse(lambda q: q['github_ci']['original_profiles'].pop())
        self.refuse(lambda q: q['github_ci']['original_profiles'].__setitem__(0, copy.deepcopy(q['github_ci']['original_profiles'][1])))
        self.refuse(lambda q: q['github_ci']['linux_native_tests'].__setitem__('skipped', 1))
        self.refuse(lambda q: q['local_windows']['tests'].__setitem__('tests', 15))

    def test_no_sequence_group_or_matrix_population_can_be_trimmed(self):
        for field in ['complete_sequences', 'complete_groups', 'complete_motifs']:
            self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'][-1].__setitem__(field, 1))
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'].pop())
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'][-1].__setitem__('all_input_records_groups_and_matrices_retained', False))
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'][-1].__setitem__('biological_dataset', True))

    def test_original_bytes_native_printed_values_and_no_hit_control_are_required(self):
        for field in ['complete_original_bytes_compared', 'complete_native_entries_compared', 'complete_printed_score_ieee_values_compared']:
            self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary'].__setitem__(field, 1))
        for field, value in [('native_saved_replay', 'FAIL'), ('fresh_original_replay', 'NOT_RUN'),
                             ('original_comparison', 'Sampled or rounded values'), ('fresh_files_compared', 5)]:
            self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'][-1].__setitem__(field, value))
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['summary']['cases'][-2].__setitem__('case', 'invented-zero-filled-hits'))

    def test_every_fresh_original_execution_and_compared_file_is_required(self):
        def row(q): return q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'][-1]
        self.refuse(lambda q: q['github_ci']['original_profiles'][0]['original_executions_and_fresh_replays'].pop())
        for field, value in [('group_count', 1), ('sequence_count', 1), ('original_source_patched', True), ('profile', 'other')]:
            self.refuse(lambda q: row(q)['original_execution'].__setitem__(field, value))
        self.refuse(lambda q: row(q)['fresh_original_replay']['complete_files_compared'].pop())
        self.refuse(lambda q: row(q)['fresh_original_replay'].__setitem__('source_reexecuted', False))

    def test_actual_timeout_tamper_refusals_and_no_prefix_are_required(self):
        def n(q): return q['github_ci']['original_profiles'][0]['negative_controls']
        self.refuse(lambda q: n(q)['cases'].pop())
        self.refuse(lambda q: n(q)['cases'][0].__setitem__('case', 'invented-refusal'))
        self.refuse(lambda q: n(q)['cases'][0].__setitem__('complete_result_admitted', True))
        self.refuse(lambda q: n(q)['cases'][0].__setitem__('actual_exit', 0))
        self.refuse(lambda q: n(q).__setitem__('actual_original_worker_timeout', False))
        self.refuse(lambda q: next(v for v in n(q)['cases'] if v['case'] == 'actual-owned-original-timeout')['observed_owned_processes'][0].__setitem__('same_identity_alive', True))
        self.refuse(lambda q: next(v for v in n(q)['cases'] if v['case'] == 'actual-owned-original-timeout').__setitem__('original_worker_started', False))
        self.refuse(lambda q: next(v for v in n(q)['cases'] if v['saved_verification_refusal']).__setitem__('original_worker_started', True))

    def test_portable_verification_requires_both_complete_directions_without_source(self):
        def portable(q): return q['github_ci']['opposite_platform_saved_verification']
        self.refuse(lambda q: portable(q).pop())
        for field, value in [('complete_sequences', 1), ('complete_groups', 1), ('complete_motifs', 1),
                             ('exit_code', 2), ('source_reexecuted', True), ('original_producer_paths_available', True)]:
            self.refuse(lambda q: portable(q)[0]['result'].__setitem__(field, value))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(ClusterBusterCatalogTests))
    if not result.wasSuccessful():
        sys.exit(1)
    names = ['tools/literature/clusterbuster_workflow_catalog.py', 'tools/literature/test_clusterbuster_workflow_catalog.py']
    record = dict(status='PASSED_CLUSTERBUSTER_METADATA_PRESERVATION_AND_ADMISSION_TESTS', tests=result.testsRun,
        failures=0, errors=0, skipped=0, source_sha256={n: c.pin(c.ROOT / n)['sha256'] for n in names},
        qualifies_original_runtime=False, original_runtime_execution_performed=False, catalog_credit=0, whole_goal_complete=False)
    with args.out.open('x', encoding='utf8', newline='\n') as stream:
        stream.write(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))
