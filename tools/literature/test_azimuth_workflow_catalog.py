"""Require complete original controls and preserve the entire preceding catalog."""
import argparse
import copy
import json
from pathlib import Path
import re
import sys
import unittest
import azimuth_workflow_catalog as c


class AzimuthCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before,cls.registry=c.predecessor(c.ROOT);cls.q=c.read(c.ROOT/c.Q)
        cls.after,cls.following,cls.coverage=c.transition(c.ROOT,cls.before,cls.registry,cls.q)

    def refuse(self,mutate):
        q=copy.deepcopy(self.q);mutate(q)
        with self.assertRaises((ValueError,KeyError)):c.qualification(q)

    def test_01_complete_counts_and_byte_identical_review_ledger(self):
        self.assertEqual(self.before[c.META[7]],self.after[c.META[7]])
        self.assertEqual(2100,len(json.loads(self.after[c.META[7]])['reviews']))
        self.assertEqual(c.totals(),c.validate(*[json.loads(self.after[c.META[i]])for i in [0,1,2,7]],self.following))
        self.assertEqual((1,0,0,0),tuple(self.coverage[k]for k in ['new_family_credit','new_native_family_credit','new_primary_review_credit','recovered_observations']))

    def test_02_every_unrelated_provider_is_unchanged(self):
        for old,new in [(self.registry,self.following),(json.loads(self.before[c.META[1]]),json.loads(self.after[c.META[1]]))]:
            self.assertEqual(len(old),len(new));following={t['id']:t for t in new}
            for tool in old:
                if tool['id']!='azimuth':self.assertEqual(tool,following[tool['id']])
                else:self.assertEqual(('missing','upstream-adapter-validated'),(tool['current_coverage'],following['azimuth']['current_coverage']))

    def test_03_every_raw_field_anchor_and_unrelated_use_is_unchanged(self):
        following={p['paper_id']:p for p in json.loads(self.after[c.META[0]])}
        for paper in json.loads(self.before[c.META[0]]):
            new=copy.deepcopy(following[paper['paper_id']])
            for use in new['tools']:
                if use['tool_id']=='azimuth':
                    self.assertIsNone(use['version_reported_near_name']);use.pop('source_role_qualification')
            self.assertEqual(paper,new)

    def test_04_distinct_roles_never_infer_historical_editions(self):
        roles=self.coverage['per_paper_roles'];self.assertEqual(c.MEMBERS,list(roles))
        for role in roles.values():
            self.assertIsNone(role['reported_version']);self.assertIsNone(role['selected_runtime_edition'])
            self.assertFalse(role['historical_author_runtime_authenticated']);self.assertFalse(role['historical_reference_or_panel_release_inferred'])
            self.assertFalse(role['exact_author_recipe_qualified']);self.assertFalse(role['whole_paper_reproduced'])
            self.assertTrue(role['new_analysis_profile_requires_explicit_choice'])
        self.assertIn('manual',roles['P123']['remaining_scope'].lower())
        self.assertIn('Harmony',roles['P187']['remaining_scope'])
        self.assertIn('Seurat4.4.0 is adjacent',roles['P213']['remaining_scope'])
        self.assertIn('enrichment',roles['P213']['remaining_scope'])

    def test_05_full_source_census_and_nonsoftware_contexts(self):
        audit=self.q['source_review'];self.assertEqual(250,audit['counts']['papers'])
        self.assertEqual(3,audit['counts']['positive_software_use_papers'])
        self.assertEqual(1,audit['counts']['angular_paragraphs']);self.assertEqual(1,audit['counts']['background_paragraphs'])
        papers={p['paper_id']:p for p in json.loads(self.after[c.META[0]])}
        self.assertFalse(any(u['tool_id']=='azimuth'for u in papers['P018']['tools']))
        self.assertFalse(any(u['tool_id']=='azimuth'for u in papers['P083']['tools']))

    def test_06_complete_report_history_and_embedded_metadata(self):
        for name in c.META[3:7]:self.assertTrue(self.after[name].endswith(self.before[name]))
        for name in c.META[8:]:
            history=self.before[name].split(b'<body>',1)[1].split(b'<site-header root="./"></site-header>',1)[0]
            self.assertIn(history,self.after[name]);self.assertIn(b'<details id="azimuth-history">',self.after[name])
            for text in [b'id="minfi-workflow-notice"',b'SKIP3/exit3',b'FAIL2/exit2',b'allow_reference_network:true']:
                self.assertIn(text,self.after[name])
        match=re.search(rb'<script id="review-data" type="application/json">(.*?)</script>',self.after[c.META[8]],re.S)
        self.assertEqual(dict(papers=json.loads(self.after[c.META[0]]),tools=json.loads(self.after[c.META[1]]),summary=json.loads(self.after[c.META[2]])),json.loads(match[1]))
        self.assertFalse((c.ROOT/c.FOLDER/'metadata-before.zip').exists())

    def test_07_any_review_ledger_change_is_refused(self):
        before=self.before[c.META[7]];self.assertEqual([],c.review_compatibility(before,before)['paths'])
        for mutate in [lambda x:x['reviews'][0].__setitem__('use_summary','changed'),lambda x:x['reviews'].pop(),lambda x:x['reviews'].append(copy.deepcopy(x['reviews'][-1])),lambda x:x.__setitem__('extra',True)]:
            value=json.loads(before);mutate(value)
            with self.assertRaises(ValueError):c.review_compatibility(before,c.encoded(value))

    def test_08_no_extra_credit_or_whole_package_claim(self):
        for key in ['source_or_namespace_patched','local_WSL_created_or_enabled','runtime_payload_exported','native_refits_anchors_SCT_homology_or_UMAP','historical_author_versions_or_references_inferred','author_recipe_reproduced','biological_accuracy_validated','whole_upstream_package_qualified','whole_goal_complete']:
            self.refuse(lambda q,k=key:q.__setitem__(k,True))
        for key in ['new_family_credit','new_primary_review_credit']:self.refuse(lambda q,k=key:q.__setitem__(k,1))

    def test_09_every_whole_input_profile_and_original_job_required(self):
        self.refuse(lambda q:q['complete_controls'].pop('pbmc-trusted'))
        self.refuse(lambda q:q['complete_controls']['liver-counts']['replay']['terminal'].__setitem__('exit',2))
        self.refuse(lambda q:q['complete_controls']['liver-counts']['production']['input'].__setitem__('cells',50000))
        self.refuse(lambda q:q['complete_controls']['pbmc-counts']['production']['original'].__setitem__('original_RNA_defaults',False))

    def test_10_original_constructor_and_all_numeric_populations_required(self):
        def run(q):return q['complete_controls']['liver-counts']['production']
        self.refuse(lambda q:run(q)['constructor'].__setitem__('source_feature_names_changed',0))
        self.refuse(lambda q:run(q)['constructor'].__setitem__('complete_numeric_slots_identical',False))
        self.refuse(lambda q:run(q)['native_audit'].__setitem__('score_cells_checked',1))
        self.refuse(lambda q:run(q)['matrices']['input-counts'].__setitem__('nonzeros',1))
        self.refuse(lambda q:run(q)['matrices']['reduction-ref.umap'].__setitem__('rows',1))
        self.refuse(lambda q:run(q)['matrices']['scores-celltype.l1'].__setitem__('rows',8))

    def test_11_complete_replay_and_producing_closure_required(self):
        def mutate(q):
            files=q['complete_controls']['pbmc-counts']['replay']['completion']['files']
            files.pop(next(n for n in files if n.startswith('session/original/input-counts/')))
        self.refuse(mutate)
        self.refuse(lambda q:q['producing_jar'].__setitem__('sha256','0'*64))
        self.refuse(lambda q:q['actual_compiled_classes'].pop(next(iter(q['actual_compiled_classes']))))
        self.refuse(lambda q:q['actual_embedded_bridge'].pop('map.R'))
        self.refuse(lambda q:q['portable_verifications'].pop())

    def test_12_original_network_runtime_and_reference_locks_required(self):
        def run(q):return q['complete_controls']['pbmc-counts']['production']
        self.refuse(lambda q:run(q)['request'].__setitem__('allow_reference_network',False))
        self.refuse(lambda q:run(q)['homology_after'].__setitem__('original_wire_bytes_authenticated',True))
        self.refuse(lambda q:run(q)['runtime_binding']['pin'].__setitem__('sha256','0'*64))
        self.refuse(lambda q:q['reference_GCS']['references']['files'][next(iter(q['reference_GCS']['references']['files']))].__setitem__('full_generation_readback_verified',False))

    def test_13_complete_marker_lists_and_source_operator_limits_required(self):
        self.assertEqual((8,9),tuple(self.q['complete_controls'][p]['production']['input']['levels']['celltype.l1']['classes']for p in ['pbmc-counts','liver-counts']))
        self.refuse(lambda q:q['marker_panel'].__setitem__('marker_rows',1250))
        self.refuse(lambda q:q['marker_panel']['short_original_PBMC_L3_lists'].__setitem__('B memory kappa',10))
        self.refuse(lambda q:q['operator_reference'].__setitem__('whole_Seurat_TransferData_function_executed',True))
        self.refuse(lambda q:q['packaged_marker_contracts']['Windows'].__setitem__('all_five_levels_compared',False))

    def test_14_actual_failure_capacity_preservation_and_native_controls_required(self):
        self.refuse(lambda q:q['junit'].__setitem__('skipped',1))
        self.refuse(lambda q:q['native_matrix_contracts']['contracts'].pop())
        self.refuse(lambda q:q['prerequisite_contracts']['commands'][0].__setitem__('exit',0))
        self.refuse(lambda q:q['prerequisite_contracts'].__setitem__('new_original_mapping_processes_started',1))
        for text in ['SKIP3/exit3','FAIL2/exit2','WARNINGS.md/FAILURE.json','WSL disabled','MaxQuant skipped/pending']:
            self.assertIn(text,c.ACTION)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(AzimuthCatalogTests))
    if not result.wasSuccessful():sys.exit(1)
    names=['tools/literature/azimuth_workflow_catalog.py','tools/literature/test_azimuth_workflow_catalog.py']
    record=dict(status='PASSED_AZIMUTH_METADATA_PRESERVATION_AND_ADMISSION_TESTS',tests=result.testsRun,failures=0,errors=0,skipped=0,
        source_sha256={n:c.pin(c.ROOT/n)['sha256']for n in names},qualifies_original_runtime=False,original_runtime_execution_performed=False,catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n')as stream:stream.write(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))
