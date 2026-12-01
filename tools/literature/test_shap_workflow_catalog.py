"""Metadata preservation and scientific-scope mutation tests; no runtime is executed."""
import argparse
import copy
import json
from pathlib import Path
import sys
import unittest
import zipfile

import shap_workflow_catalog as c


class ShapCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive = c.ROOT / c.FOLDER / 'metadata-before.zip'
        if archive.exists():
            with zipfile.ZipFile(archive) as source:
                cls.before = {name: source.read(name) for name in c.META}
            cls.registry = c.archived_predecessor(c.ROOT, cls.before)
        else:
            cls.before = {name: (c.ROOT / name).read_bytes() for name in c.META}
            cls.registry = c.read(c.ROOT / c.prior.FOLDER / 'REGISTRY.json')
        cls.q = c.read(c.ROOT / c.Q)
        cls.audit = c.read(c.ROOT / c.SOURCE_REVIEW)
        cls.extraction = c.read(c.ROOT / c.EXTRACTION)

    def result(self, **changes):
        return c.transition(c.ROOT, changes.get('before', self.before), self.registry,
                            changes.get('q', self.q), changes.get('audit', self.audit), changes.get('extraction', self.extraction))

    def test_every_previous_review_and_unrelated_paper_use_remains_exact(self):
        after, registry, coverage = self.result()
        old = json.loads(self.before[c.META[7]])['reviews']; new = json.loads(after[c.META[7]])['reviews']
        self.assertEqual(2079, len(old)); self.assertEqual(old, new[:-10]); self.assertEqual(2089, len(new))
        self.assertEqual(c.totals(), c.validate(*[json.loads(after[c.META[i]]) for i in [0, 1, 2, 7]], registry))
        following = {p['paper_id']: p for p in json.loads(after[c.META[0]])}
        for oldpaper in json.loads(self.before[c.META[0]]):
            newpaper = following[oldpaper['paper_id']]
            self.assertEqual({k: v for k, v in oldpaper.items() if k != 'tools'}, {k: v for k, v in newpaper.items() if k != 'tools'})
            for olduse in oldpaper['tools']:
                if olduse['tool_id'] != 'shap':
                    self.assertEqual(olduse, next(u for u in newpaper['tools'] if u['tool_id'] == olduse['tool_id']))
        self.assertEqual(1, coverage['new_family_credit']); self.assertEqual(1, coverage['new_native_family_credit'])

    def test_all_unrelated_labels_and_providers_preserve_every_field(self):
        after, registry, _ = self.result()
        for old, new, count in [(json.loads(self.before[c.META[1]]), json.loads(after[c.META[1]]), 456), (self.registry, registry, 495)]:
            self.assertEqual(count, len(new)); current = {t['id']: t for t in new}
            self.assertEqual(set(c.source.NAMED), set(current) - {t['id'] for t in old})
            for tool in old:
                if tool['id'] != 'shap': self.assertEqual(tool, current[tool['id']])
        tools = {t['id']: t for t in json.loads(after[c.META[1]])}
        for name in c.source.NAMED:
            self.assertEqual('missing', tools[name]['implementation_status'])
            self.assertIsNone(tools[name]['implementation_source'])

    def test_native_credit_never_substitutes_neural_background_r_or_wrapper_operations(self):
        after, _, coverage = self.result()
        roles = coverage['per_paper_roles']
        for key, role in roles.items():
            self.assertEqual(key == 'P240/shap', role['native_component_available'])
            self.assertFalse(role['exact_author_recipe_qualified']); self.assertFalse(role['whole_paper_reproduced'])
        self.assertTrue(roles['P240/shap']['native_profile_requires_explicit_user_choice'])
        self.assertFalse(coverage['whole_shap_package_admitted'])
        papers = {p['paper_id']: p for p in json.loads(after[c.META[0]])}
        ruse = next(u for u in papers['P191']['tools'] if u['tool_id'] == 'shap')
        self.assertIn('R kernelshap', ruse['use_summary'])
        self.assertIn('sklearn1.2.2', next(u for u in papers['P148']['tools'] if u['tool_id'] == 'shap')['implementation_scope_note'])

    def test_original_raw_anchors_matches_sections_and_null_versions_remain_exact(self):
        after, _, _ = self.result(); papers = {p['paper_id']: p for p in json.loads(after[c.META[0]])}
        changed = {'use_summary', 'implementation_scope_note', 'supporting_evidence', 'review_status', 'evidence_selection', 'source_role_qualification'}
        for paper in json.loads(self.before[c.META[0]]):
            for old in paper['tools']:
                if old['tool_id'] != 'shap': continue
                new = next(u for u in papers[paper['paper_id']]['tools'] if u['tool_id'] == 'shap')
                self.assertEqual({k: v for k, v in old.items() if k not in changed}, {k: v for k, v in new.items() if k not in changed})
        before = copy.deepcopy(self.before); raw = json.loads(before[c.META[0]])
        next(u for p in raw if p['paper_id'] == 'P065' for u in p['tools'] if u['tool_id'] == 'shap')['version_reported_near_name'] = '0.42.1'
        before[c.META[0]] = c.encoded(raw)
        with self.assertRaises(ValueError): self.result(before=before)

    def test_ledger_inverse_restores_exact_earlier_bytes_and_rejects_old_review_edits(self):
        after, _, _ = self.result(); compat = c.review_compatibility(self.before[c.META[7]], after[c.META[7]])
        self.assertEqual(self.before[c.META[7]], c.reverse_delta(after[c.META[7]], compat['paths'][0]))
        changed = json.loads(after[c.META[7]]); changed['reviews'][0]['use_summary'] = 'Unrelated replacement'
        with self.assertRaises(ValueError): c.review_compatibility(self.before[c.META[7]], c.encoded(changed))
        with self.assertRaises(ValueError): c.reverse_delta(after[c.META[7]] + b' ', compat['paths'][0])

    def test_census_and_each_primary_identity_supporting_pointer_and_role_are_bound(self):
        for field in ['doi', 'evidence_paragraph_sha256', 'use_summary', 'implementation_scope_note']:
            audit = copy.deepcopy(self.audit); audit['proposed_reviews'][0][field] = 'Changed'
            with self.assertRaises(ValueError): self.result(audit=audit)
        audit = copy.deepcopy(self.audit); audit['proposed_reviews'][4]['supporting_evidence'].append({'paragraph_index': 999})
        with self.assertRaises(ValueError): self.result(audit=audit)
        audit = copy.deepcopy(self.audit); audit['paper_roles']['P067']['provider'] = 'ordinary TreeExplainer'
        with self.assertRaises(ValueError): self.result(audit=audit)
        audit = copy.deepcopy(self.audit); audit['counts']['papers'] = 249
        with self.assertRaises(ValueError): self.result(audit=audit)

    def test_recovered_observations_cannot_change_raw_names_anchors_or_versions(self):
        for key, value in [('matched_text', 'SHAP'), ('evidence_paragraph_index', 0), ('version_reported_near_name', '0.42.1')]:
            changed = copy.deepcopy(self.extraction); changed['observations'][0][key] = value
            with self.assertRaises(ValueError): self.result(extraction=changed)
        changed = copy.deepcopy(self.extraction); changed['observations'].pop()
        with self.assertRaises(ValueError): self.result(extraction=changed)

    def test_failed_or_missing_platform_profiles_do_not_admit(self):
        q = copy.deepcopy(self.q); q['github_ci']['jobs'][1]['conclusion'] = 'skipped'
        with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['github_ci']['complete_original_reference_profiles'].pop()
        with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['github_ci']['complete_original_reference_profiles'][0]['artifact'] = q['github_ci']['complete_original_reference_profiles'][1]['artifact']
        with self.assertRaises(ValueError): self.result(q=q)

    def test_prefix_results_looser_tolerance_missing_output_or_failed_replay_do_not_admit(self):
        for key, value in [('rows', 660), ('compared_values', 29171), ('absolute_tolerance', 1e-2)]:
            q = copy.deepcopy(self.q); q['github_ci']['complete_original_reference_profiles'][0]['summary'][key] = value
            with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['local_windows']['packaged_native_comparison']['cases'][0]['saved_replay'] = 'FAIL'
        with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['github_ci']['complete_original_reference_profiles'][0]['summary']['cases'].pop()
        with self.assertRaises(ValueError): self.result(q=q)

    def test_provider_edition_large_population_exporter_and_independent_oracle_cannot_drift(self):
        for key, value in [('sklearn_version', '1.4.0'), ('complete_exported_trees_compared', False), ('biological_dataset', True)]:
            q = copy.deepcopy(self.q); q['github_ci']['complete_original_reference_profiles'][0]['original_reference'][key] = value
            with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['local_windows']['original_reference']['cases'][0]['independent_all_coalitions_checked'] = False
        with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['local_windows']['original_reference']['cases'][-1]['features'] = 3
        with self.assertRaises(ValueError): self.result(q=q)

    def test_whole_tool_author_or_another_algorithm_claim_is_rejected(self):
        for key in ['interventional_qualified', 'deep_explainer_qualified', 'r_kernelshap_qualified', 'author_recipe_reproduced', 'whole_shap_package_admitted', 'whole_goal_complete']:
            q = copy.deepcopy(self.q); q[key] = True
            with self.assertRaises(ValueError): self.result(q=q)
        q = copy.deepcopy(self.q); q['catalog_family_credit'] = 1
        with self.assertRaises(ValueError): self.result(q=q)

    def test_frozen_cohort_identity_and_complete_predecessor_counts_are_required(self):
        before = copy.deepcopy(self.before); papers = json.loads(before[c.META[0]]); papers[0]['doi'] = 'changed'
        before[c.META[0]] = c.encoded(papers)
        with self.assertRaises(AssertionError): self.result(before=before)
        before = copy.deepcopy(self.before); summary = json.loads(before[c.META[2]]); summary['reviewed_tool_uses'] -= 1
        before[c.META[2]] = c.encoded(summary)
        with self.assertRaises(ValueError): self.result(before=before)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(ShapCatalogTests))
    if not result.wasSuccessful(): sys.exit(1)
    names = ['tools/literature/shap_workflow_catalog.py', 'tools/literature/test_shap_workflow_catalog.py']
    record = dict(status='PASSED_SYNTHETIC_METADATA_PRESERVATION_TESTS_ONLY', tests=result.testsRun, failures=0, errors=0,
                  skipped=0, source_sha256={name: c.pin(c.ROOT / name)['sha256'] for name in names},
                  qualifies_original_runtime=False, original_runtime_execution_performed=False, catalog_credit=0, whole_goal_complete=False)
    with args.out.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record))
