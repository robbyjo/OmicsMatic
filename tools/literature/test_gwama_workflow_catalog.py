"""Whole-catalog preservation and meaningful GWAMA qualification/admission refusals."""
import argparse
import copy
import json
from pathlib import Path
import re
import sys
import unittest
import gwama_workflow_catalog as c


class GwamaCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before,cls.registry=c.predecessor(c.ROOT);cls.q=c.read(c.ROOT/c.Q)
        cls.after,cls.following,cls.coverage=c.transition(c.ROOT,cls.before,cls.registry,cls.q)

    def test_complete_counts_and_every_prior_review(self):
        old,new=[json.loads(m[c.META[7]]) for m in [self.before,self.after]]
        self.assertEqual(2091,len(old['reviews']));self.assertEqual(2094,len(new['reviews']));self.assertEqual(old['reviews'],new['reviews'][:-3])
        self.assertEqual(c.read(c.ROOT/c.SOURCE_REVIEW)['primary_review_candidates'],new['reviews'][-3:])
        self.assertEqual(c.totals(),c.validate(*[json.loads(self.after[c.META[i]]) for i in [0,1,2,7]],self.following))
        self.assertEqual((1,0,3,0),tuple(self.coverage[k] for k in ['new_family_credit','new_native_family_credit','new_primary_review_credit','recovered_observations']))

    def test_every_unrelated_provider_and_inventory_entry(self):
        for old,new in [(self.registry,self.following),(json.loads(self.before[c.META[1]]),json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old),len(new));by_id={t['id']:t for t in new}
            for tool in old:
                if tool['id']!='gwama':self.assertEqual(tool,by_id[tool['id']])
                else:
                    self.assertEqual('method-overlap',tool['current_coverage']);self.assertEqual('upstream-adapter-validated',by_id['gwama']['current_coverage']);self.assertEqual(c.ENTRY,by_id['gwama']['existing_source'])

    def test_all_raw_anchors_versions_and_unrelated_uses(self):
        following={p['paper_id']:p for p in json.loads(self.after[c.META[0]])}
        allowed={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection','source_role_qualification'}
        for paper in json.loads(self.before[c.META[0]]):
            new=following[paper['paper_id']];self.assertEqual({k:v for k,v in paper.items() if k!='tools'},{k:v for k,v in new.items() if k!='tools'});self.assertEqual(len(paper['tools']),len(new['tools']))
            for use,current in zip(paper['tools'],new['tools']):
                if use['tool_id']=='gwama':
                    self.assertEqual({k:v for k,v in use.items() if k not in allowed},{k:v for k,v in current.items() if k not in allowed});self.assertEqual(c.source.ROLES[paper['paper_id']]['reported_version'],current['version_reported_near_name'])
                else:self.assertEqual(use,current)

    def test_literal_paper_roles_do_not_infer_historical_21(self):
        roles=self.coverage['per_paper_roles'];self.assertEqual(c.MEMBERS,list(roles))
        self.assertEqual(['2.2.2',None,'2.1'],[roles[p]['reported_version'] for p in c.MEMBERS])
        self.assertTrue(roles['P074']['reported_edition_matches_selected_runtime']);self.assertFalse(roles['P105']['reported_edition_matches_selected_runtime']);self.assertFalse(roles['P128']['reported_edition_matches_selected_runtime'])
        self.assertEqual('SKIP3_AUTHENTIC_HISTORICAL_21_UNRESOLVED',roles['P128']['reported_21_dependent_analysis_status'])
        self.assertIsNone(roles['P128']['reported_model']);self.assertIsNone(roles['P105']['reported_command_options'])
        self.assertIn('0.05/261',roles['P074']['reported_heterogeneity_sensitivity']);self.assertIn('MAF>=0.001',roles['P074']['reported_postfilters'])
        self.assertEqual('METAL',roles['P105']['reported_distinct_fixed_effects_provider']);self.assertEqual(3,len(roles['P128']['reported_contexts']))
        for role in roles.values():
            self.assertEqual('2.2.2',role['selected_runtime_edition']);self.assertFalse(role['historical_author_runtime_qualified']);self.assertFalse(role['exact_author_recipe_qualified']);self.assertFalse(role['whole_paper_reproduced']);self.assertTrue(role['new_analysis_profile_requires_explicit_choice'])

    def test_exact_predecessor_without_another_archive(self):
        before,registry=c.predecessor(c.ROOT);self.assertEqual(self.before,before);self.assertEqual(self.registry,registry);self.assertFalse((c.ROOT/c.FOLDER/'metadata-before.zip').exists())
        for name in c.META[3:7]:self.assertTrue(self.after[name].endswith(self.before[name]))
        marker=b'<site-header root="./"></site-header>'
        for name in c.META[8:]:
            history=self.before[name].split(b'<body>',1)[1].split(marker,1)[0];self.assertIn(history,self.after[name]);self.assertIn(b'<details id="gwama-history">',self.after[name]);self.assertIn(b'id="clusterbuster-workflow-notice"',self.after[name]);self.assertIn(b'SKIP3/exit3',self.after[name]);self.assertIn(b'FAIL2/exit2',self.after[name])
        match=re.search(rb'<script id="review-data" type="application/json">(.*?)</script>',self.after[c.META[8]],re.S)
        self.assertEqual(dict(papers=json.loads(self.after[c.META[0]]),tools=json.loads(self.after[c.META[1]]),summary=json.loads(self.after[c.META[2]])),json.loads(match[1]))

    def test_exact_review_inverse_and_refusal_of_old_or_extra_edits(self):
        before,after=self.before[c.META[7]],self.after[c.META[7]];compat=c.review_compatibility(before,after);self.assertEqual(before,c.prior.reverse_delta(after,compat['paths'][0]))
        for mutate in [lambda v:v['reviews'][0].__setitem__('use_summary','changed'),lambda v:v['reviews'].append(copy.deepcopy(v['reviews'][-1])),lambda v:v['reviews'].pop(),lambda v:v.__setitem__('extra',True)]:
            value=json.loads(after);mutate(value)
            with self.assertRaises(ValueError):c.review_compatibility(before,c.encoded(value))

    def refuse(self,mutate):
        q=copy.deepcopy(self.q);mutate(q)
        with self.assertRaises(ValueError):c.qualification(q)

    def test_no_source_patch_historical_substitution_or_extra_credit(self):
        for key in ['historical_gwama21_reproduced','entire_upstream_command_surface_qualified','author_recipe_reproduced','biological_dataset_validated','original_source_patched','upstream_source_or_binary_bundled','local_wsl_created_or_enabled','new_catalog_family_credit','whole_goal_complete']:
            self.refuse(lambda q,k=key:q.__setitem__(k,True))
        self.refuse(lambda q:q.__setitem__('new_primary_reviews_admitted',3));self.refuse(lambda q:q.__setitem__('original_edition','2.1'));self.refuse(lambda q:q.__setitem__('literal_stale_analysis_log_label','2.2.2'))

    def test_both_source_platforms_all_jobs_and_native_suites(self):
        self.refuse(lambda q:q['github_ci']['jobs'].pop());self.refuse(lambda q:q['github_ci']['jobs'][0].__setitem__('conclusion','skipped'))
        self.refuse(lambda q:q['github_ci']['platforms'].pop('Linux'));self.refuse(lambda q:q['github_ci']['platforms']['Windows'].__setitem__('system','Linux'))
        self.refuse(lambda q:q['local_windows']['junit'][0].__setitem__('skipped',1));self.refuse(lambda q:q['github_ci']['platforms']['Linux']['junit'].pop())

    def test_no_cohort_marker_or_numeric_population_prefix(self):
        def report(q):return q['github_ci']['platforms']['Windows']
        self.refuse(lambda q:report(q)['cases'].pop())
        for field in ['complete_input_rows','retained_variants','numeric_cells_compared']:
            self.refuse(lambda q,k=field:report(q)['cases'][-1]['summary'].__setitem__(k,1))
        self.refuse(lambda q:report(q).__setitem__('complete_input_rows',1));self.refuse(lambda q:report(q).__setitem__('numeric_cells_compared',1))

    def test_all_original_traces_and_real_package_classes(self):
        self.refuse(lambda q:q['local_windows']['cases'][0]['source_files'].pop('original.gc.out'));self.refuse(lambda q:q['local_windows']['compiled_classes_matching_jar'].pop())
        self.refuse(lambda q:q['local_windows']['cases'][0]['summary'].__setitem__('original_reexecuted_by_native_verify',True))
        self.refuse(lambda q:q['local_windows']['cases'][0]['summary'].__setitem__('author_recipe_reproduced',True))

    def test_all_actual_refusals_and_saved_verification_are_required(self):
        def r(q):return q['github_ci']['platforms']['Linux']
        self.refuse(lambda q:r(q)['commands'].pop());self.refuse(lambda q:r(q)['commands'][-1].__setitem__('exit',0));self.refuse(lambda q:r(q)['commands'][-1].__setitem__('label','fake'))
        self.refuse(lambda q:next(x for x in r(q)['commands'] if x['label']=='historical_21_never_substituted_skip3').__setitem__('expected_exit',0))

    def test_fresh_source_replay_cannot_be_replaced_by_saved_output(self):
        self.refuse(lambda q:q['local_windows']['fresh_replay'].__setitem__('source_reexecuted',False));self.refuse(lambda q:q['local_windows']['fresh_replay']['complete_files_compared'].pop())
        self.refuse(lambda q:q['local_windows']['fresh_replay'].__setitem__('author_recipe_reproduced',True))

    def test_exact_original_source_binary_compiler_and_version(self):
        def b(q):return q['github_ci']['platforms']['Linux']['source_build_record']
        self.refuse(lambda q:b(q)['complete_source_files'].pop('main.cpp'));self.refuse(lambda q:b(q)['binary'].__setitem__('sha256','0'*64));self.refuse(lambda q:b(q)['compiler_executable'].__setitem__('sha256','0'*64))
        self.refuse(lambda q:b(q).__setitem__('literal_version_stdout','GWAMA version: 2.1\n'));self.refuse(lambda q:b(q).__setitem__('historical_gwama21_reproduced',True))

    def test_all_22_portable_capsules_require_identical_jar_and_no_original(self):
        def p(q):return q['github_ci']['windows_capsules_verified_on_linux_with_identical_producer_jar']
        self.refuse(lambda q:p(q)['cases'].pop());self.refuse(lambda q:p(q).__setitem__('complete_capsules',1));self.refuse(lambda q:p(q)['producer'].__setitem__('sha256','0'*64))
        self.refuse(lambda q:p(q)['cases'][0].__setitem__('original_runtime_available',True));self.refuse(lambda q:p(q)['cases'][0].__setitem__('exit',2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(GwamaCatalogTests))
    if not result.wasSuccessful():sys.exit(1)
    names=['tools/literature/gwama_workflow_catalog.py','tools/literature/test_gwama_workflow_catalog.py']
    record=dict(status='PASSED_GWAMA_METADATA_PRESERVATION_AND_ADMISSION_TESTS',tests=result.testsRun,failures=0,errors=0,skipped=0,source_sha256={n:c.pin(c.ROOT/n)['sha256'] for n in names},qualifies_original_runtime=False,original_runtime_execution_performed=False,catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))
