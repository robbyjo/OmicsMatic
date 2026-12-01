"""Mutation tests for catalog preservation; these do not execute or qualify R."""
import argparse
import copy
import json
from pathlib import Path
import sys
import unittest
import zipfile

import scran_workflow_catalog as c


class ScranCatalogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive=c.ROOT/c.FOLDER/'metadata-before.zip'
        if archive.exists():
            with zipfile.ZipFile(archive) as source:cls.before={name:source.read(name) for name in c.META}
            cls.registry=c.archived_predecessor(c.ROOT,cls.before)
        else:
            cls.before={name:(c.ROOT/name).read_bytes() for name in c.META}
            cls.registry=c.read(c.ROOT/c.prior.FOLDER/'REGISTRY.json')
        cls.audit=c.read(c.ROOT/c.SOURCE_REVIEW);cls.q=c.read(c.ROOT/c.Q)
        cls.context=c.read(c.ROOT/'docs/literature/scran-editions-validation/ORIGINAL-WORKFLOW-CONTEXT-1.28.2.json')

    def result(self,q=None,audit=None,before=None):
        return c.transition(c.ROOT,self.before if before is None else before,self.registry,
                            self.q if q is None else q,self.audit if audit is None else audit)

    def test_exact_three_reviews_preserve_every_earlier_review_and_unrelated_use(self):
        after,registry,coverage=self.result()
        old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews']
        self.assertEqual(2076,len(old));self.assertEqual(old,new[:-3]);self.assertEqual(2079,len(new))
        actual=c.validate(json.loads(after[c.META[0]]),json.loads(after[c.META[1]]),json.loads(after[c.META[2]]),json.loads(after[c.META[7]]),registry)
        self.assertEqual(c.totals(),actual);self.assertEqual(1,coverage['new_family_credit']);self.assertEqual(0,coverage['new_native_family_credit'])
        following={paper['paper_id']:paper for paper in json.loads(after[c.META[0]])}
        for paper in json.loads(self.before[c.META[0]]):
            newpaper=following[paper['paper_id']]
            self.assertEqual({k:v for k,v in paper.items() if k!='tools'},{k:v for k,v in newpaper.items() if k!='tools'})
            self.assertEqual([use for use in paper['tools'] if use['tool_id']!='scran'],[use for use in newpaper['tools'] if use['tool_id']!='scran'])

    def test_all453_labels492_providers_and_other_implementation_fields_remain_exact(self):
        after,registry,_=self.result()
        for old,new,count in [(json.loads(self.before[c.META[1]]),json.loads(after[c.META[1]]),453),(self.registry,registry,492)]:
            before={row['id']:row for row in old};following={row['id']:row for row in new}
            self.assertEqual(count,len(following));self.assertEqual(set(before),set(following))
            for name,value in before.items():
                if name!='scran':self.assertEqual(value,following[name])

    def test_incomplete_unqualified_or_overclaimed_original_matrix_is_refused(self):
        for field in ['original_source_patched','namespace_modified_by_guard','historical_author_environment_reproduced','author_recipe_reproduced','whole_goal_complete']:
            q=copy.deepcopy(self.q);q[field]=True
            with self.assertRaises(ValueError):self.result(q=q)
        for field in ['total_complete_original_operations','total_intended_cause_refusals','total_windows_portable_saved_verifications']:
            q=copy.deepcopy(self.q);q[field]-=1
            with self.assertRaises(ValueError):self.result(q=q)
        q=copy.deepcopy(self.q);q['public_run']['jobs'][0]['conclusion']='skipped'
        with self.assertRaises(ValueError):self.result(q=q)
        q=copy.deepcopy(self.q);q['editions']['1.28.2']['r_packages']=130
        with self.assertRaises(ValueError):self.result(q=q)

    def test_refusals_require_the_declared_cause_and_no_surviving_process(self):
        for name in c.CAUSES:
            context=copy.deepcopy(self.context);case=next(row for row in context['cases'] if row['case']==name)
            case['source_failure']['cause']='unrelated generic error'
            with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)
        context=copy.deepcopy(self.context);case=next(row for row in context['cases'] if row['case']=='negative-owned-process-wall')
        case['process_record']['owned_live_after_cleanup']=[123]
        with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)
        context=copy.deepcopy(self.context);case=next(row for row in context['cases'] if row['case']=='negative-missing-runtime')
        case['process_record']={'owned_processes':[123]}
        with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)
        context=copy.deepcopy(self.context);case=next(row for row in context['cases'] if row['exit_code']!=0);case['complete_operation']=True
        with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)

    def test_primary_doi_anchor_scope_and_all_named_contexts_are_required(self):
        for field in ['doi','evidence_paragraph_sha256','use_summary','implementation_scope_note']:
            audit=copy.deepcopy(self.audit);audit['proposed_reviews'][0][field]='changed'
            with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['proposed_reviews'][1]['supporting_evidence'].pop()
        with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['counts']['software_paragraphs']=5
        with self.assertRaises(ValueError):self.result(audit=audit)

    def test_reported_editions_never_repair_the_null_raw_methods_version(self):
        after,_,_=self.result();papers={paper['paper_id']:paper for paper in json.loads(after[c.META[0]])}
        for pid,expected in [('P051','1.34.0'),('P082',None),('P087','1.30.2')]:
            self.assertEqual(expected,next(use for use in papers[pid]['tools'] if use['tool_id']=='scran')['version_reported_near_name'])
        audit=copy.deepcopy(self.audit);audit['paper_roles']['P082']['raw_version']='1.28.2'
        with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['paper_roles']['P087']['reported_edition']='1.34.0'
        with self.assertRaises(ValueError):self.result(audit=audit)

    def test_incomplete_results_subsets_or_edition_substitution_cannot_admit(self):
        for field,value in [('all_result_rows_compared',False),('extra_input_subsets',True),('features',1999),('edition','1.34.0')]:
            context=copy.deepcopy(self.context);context['cases'][0]['comparison'][field]=value
            with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)
        context=copy.deepcopy(self.context);context['large_sparse_fixture']['cells']=99999
        with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)
        context=copy.deepcopy(self.context);context['cases'].pop()
        with self.assertRaises(ValueError):c.original_context(context,'1.28.2',self.q)

    def test_interface_compatibility_permits_only_the_exact_declared_copy_and_dispatch(self):
        for name,archive in c.dispatch.ORIGINALS.items():
            before=(c.ROOT/c.dispatch.BEFORE/archive).read_bytes();after=c.dispatch.changed(name,before)
            c.dispatch.exact_delta(name,before,after)
            with self.assertRaises(ValueError):c.dispatch.exact_delta(name,before,after+b'\n// scientific algorithm edit\n')
        with self.assertRaises(ValueError):c.dispatch.changed('src/main/resources/org/jlinalg/omics/scran/workflow.R',b'changed algorithm')

    def test_public_evidence_requires_both_platforms_real_packaged_checks_and_success(self):
        windows=c.read(c.ROOT/c.VALIDATION/'WINDOWS-INTERFACE-TESTS.json');linux=copy.deepcopy(windows);linux['platform']='Linux-metadata-test'
        interface=dict(status='PASS_SCRAN_PUBLIC_INTERFACE_PRESERVING_QUALIFIED_SCIENCE',windows_tests=windows['tests'],linux_tests=windows['tests'],
            historical_scientific_sources_preserved=49,original_runtime_execution_repeated=False,source_pins=windows['source_pins'],
            actual_producing_jar=windows['actual_producing_jar'],source_commit='a'*40,
            public_run=dict(status='completed',conclusion='success',head_sha='a'*40,jobs=[dict(name='public-scran',conclusion='success')]))
        c.public_interface(interface,windows,linux)
        changed=copy.deepcopy(interface);changed['public_run']['conclusion']='failure'
        with self.assertRaises(ValueError):c.public_interface(changed,windows,linux)
        changed=copy.deepcopy(linux);changed['packaged_checks']['invalid_request']['exit_code']=0
        with self.assertRaises(ValueError):c.public_interface(interface,windows,changed)
        changed=copy.deepcopy(linux);changed['historical_qualified_scientific_sources_unchanged']=False
        with self.assertRaises(ValueError):c.public_interface(interface,windows,changed)
        changed=copy.deepcopy(linux);changed['actual_producing_jar']['sha256']='0'*64
        with self.assertRaises(ValueError):c.public_interface(interface,windows,changed)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(ScranCatalogTests))
    if not result.wasSuccessful():sys.exit(1)
    names=['tools/literature/scran_workflow_catalog.py','tools/literature/test_scran_workflow_catalog.py']
    record=dict(status='PASSED_SYNTHETIC_METADATA_PRESERVATION_TESTS_ONLY',tests=result.testsRun,failures=0,errors=0,skipped=0,
                source_sha256={name:c.pin(c.ROOT/name)['sha256'] for name in names},qualifies_original_runtime=False,
                original_runtime_execution_performed=False,catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as out:out.write(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))
