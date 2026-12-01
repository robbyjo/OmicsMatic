"""Synthetic metadata tests only: these never qualify a GLIMPSE execution."""
import copy
import json
from pathlib import Path
import re
import unittest
import zipfile

import glimpse_workflow_catalog as c
from catalog_source_integrity import reverse_delta


def synthetic_qualification():
    jar=dict(bytes=1,sha256='0'*64);contexts={}
    profiles=c.read(c.ROOT/'src/main/resources/org/jlinalg/omics/glimpse/PROFILES.json')['profiles']
    for edition,rows,chunks,stages in [('1.1.1',929834,28,31),('2.0.1',928514,16,34)]:
        labels=['WHOLE-LIGATED-COMPARISON','WHOLE-SOLVED-COMPARISON','WHOLE-FINAL-COMPARISON']if edition=='1.1.1'else['WHOLE-LIGATED-COMPARISON','WHOLE-FINAL-COMPARISON']
        failures={'negative-missing-runtime':3,'negative-whole-record-capacity':2,'negative-late-task-index':2,'negative-owned-process-wall':2}
        contexts[edition]=dict(status='PASS_COMPLETE_PUBLIC_NATIVE_WORKFLOW_VERSUS_FRESH_ORIGINALS_WITH_REFUSALS',edition=edition,
            source_commit=profiles[edition]['source_commit'],public_jar_entrypoint=True,reference_samples=3199,reference_variants=929834,complete_chunks=chunks,
            producing_jar=jar,native_complete=dict(producing_jar=jar,status='COMPLETE_ORIGINAL_GLIMPSE_DECLARED_COHORT',tasks=1,original_analysis_commands=stages),
            final_native_witness=dict(records=rows,phased_GT_cells=rows,samples=['NA12878'],missing_GT_cells=0,nonfinite_nonmissing_float_values_retained=0),
            complete_native_results=[dict(records=rows,genotype_cells=rows,phased_diploid_cells=rows,complete=True,
                original_commands=[dict(exit_code=0,owned_live_after_cleanup=[])for _ in range(stages)])],
            comparisons=[dict(label=label,report=dict(status='PASS_WHOLE_ORDERED_BCF_TYPED_PAYLOAD_COMPARISON',records=rows,samples=1,
                all_INFO_and_FORMAT_payload_bits_compared=True,all_declared_contigs_compared=True))for label in labels],
            complete_cohort_refusal_controls=dict(status='PASS_COMPLETE_COHORT_REFUSAL_CONTROLS',edition=edition,producing_jar=jar,cases=[
                dict(case=name,exit_code=code,failure=dict(complete_cohort=False,status='SKIP3'if code==3 else'FAIL2'),
                     original_processes=1 if name=='negative-owned-process-wall'else 0)for name,code in failures.items()]),
            biological_accuracy_proven=False,author_recipe_reproduced=False,extra_input_subsets=False,automatic_catalog_credit=0,whole_goal_complete=False)
    return dict(schema_version=1,status='PASS_SCOPED_ORIGINAL_GLIMPSE_PUBLIC_COHORTS',source_commit='0'*40,
        windows_tests=dict(tests=103,failures=0,errors=0,skipped=0),linux_tests=dict(tests=103,failures=0,errors=0,skipped=0),
        public_run=dict(status='completed',conclusion='success',head_sha='0'*40,jobs=[dict(conclusion='success')for _ in range(3)]),
        contexts=contexts,actual_linux_jar=jar,primary_XMLs_checked=250,new_primary_reviews=3,native_helper_extra_family_credit=False,whole_goal_complete=False)


class GlimpseCatalog(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root=Path(__file__).resolve().parents[2];archive=cls.root/c.FOLDER/'metadata-before.zip'
        if archive.exists():
            with zipfile.ZipFile(archive)as z:cls.before={name:z.read(name)for name in c.META}
        else:cls.before={name:(cls.root/name).read_bytes()for name in c.META}
        cls.registry=c.read(cls.root/c.prior.FOLDER/'REGISTRY.json');cls.audit=c.read(cls.root/c.SOURCE_REVIEW)
    def result(self,q=None,audit=None):
        return c.transition(self.root,self.before,self.registry,synthetic_qualification()if q is None else q,copy.deepcopy(self.audit if audit is None else audit))
    def test_counts_complete_report_and_no_extra_native_credit(self):
        after,registry,coverage=self.result();papers,tools,summary,ledger=[json.loads(after[c.META[i]])for i in [0,1,2,7]]
        self.assertEqual(c.totals(),c.validate(papers,tools,summary,ledger,registry));self.assertEqual(1,coverage['new_family_credit'])
        self.assertEqual(0,coverage['new_native_family_credit']);self.assertEqual(3,coverage['new_primary_review_credit'])
        match=re.search(r'<script id="review-data" type="application/json">(.*?)</script>',after[c.META[8]].decode(),re.S)
        self.assertEqual(dict(papers=papers,tools=tools,summary=summary),json.loads(match[1]))
    def test_all2073_old_reviews_and_unrelated_paper_observations_remain_exact(self):
        after,_,_=self.result();old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews']
        self.assertEqual(2073,len(old));self.assertEqual(old,new[:-3]);self.assertEqual(2076,len(new))
        oldpapers={p['paper_id']:p for p in json.loads(self.before[c.META[0]])};newpapers={p['paper_id']:p for p in json.loads(after[c.META[0]])}
        for pid,paper in oldpapers.items():
            self.assertEqual({k:v for k,v in paper.items()if k!='tools'},{k:v for k,v in newpapers[pid].items()if k!='tools'})
            self.assertEqual([u for u in paper['tools']if not(pid in c.MEMBERS and u['tool_id']=='glimpse')],
                             [u for u in newpapers[pid]['tools']if not(pid in c.MEMBERS and u['tool_id']=='glimpse')])
    def test_unrelated453_labels_and492_providers_are_unchanged(self):
        after,registry,_=self.result()
        for before,following,count in [(json.loads(self.before[c.META[1]]),json.loads(after[c.META[1]]),453),(self.registry,registry,492)]:
            old={x['id']:x for x in before};new={x['id']:x for x in following};self.assertEqual(count,len(new));self.assertEqual(set(old),set(new))
            for name,value in old.items():
                if name!='glimpse':self.assertEqual(value,new[name])
    def test_incomplete_or_overclaimed_original_runs_are_refused(self):
        for field in ['native_helper_extra_family_credit','whole_goal_complete']:
            q=synthetic_qualification();q[field]=True
            with self.assertRaises(ValueError):self.result(q=q)
        for field in ['biological_accuracy_proven','author_recipe_reproduced','extra_input_subsets']:
            q=synthetic_qualification();q['contexts']['2.0.1'][field]=True
            with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['1.1.1']['comparisons'].pop()
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['public_run']['jobs'][0]['conclusion']='skipped'
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.0.1']['complete_native_results'][0]['records']-=1
        with self.assertRaises(ValueError):self.result(q=q)
    def test_refusals_never_admit_a_completed_prefix_or_surviving_process(self):
        q=synthetic_qualification();q['contexts']['1.1.1']['complete_cohort_refusal_controls']['cases'][0]['failure']['complete_cohort']=True
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.0.1']['complete_cohort_refusal_controls']['cases'].pop()
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.0.1']['complete_native_results'][0]['original_commands'][0]['owned_live_after_cleanup']=[123]
        with self.assertRaises(ValueError):self.result(q=q)
    def test_primary_doi_anchor_scope_and_complete_context_census_are_required(self):
        for field in ['doi','evidence_paragraph_sha256','use_summary','implementation_scope_note']:
            audit=copy.deepcopy(self.audit);audit['proposed_reviews'][0][field]='changed'
            with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['counts']['software_paragraphs']=3
        with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['proposed_reviews'][1]['supporting_evidence'].pop()
        with self.assertRaises(ValueError):self.result(audit=audit)
    def test_reported_editions_do_not_repair_raw_near_name_versions(self):
        after,_,_=self.result();papers=json.loads(after[c.META[0]])
        for pid in c.MEMBERS:self.assertIsNone(next(u for p in papers if p['paper_id']==pid for u in p['tools']if u['tool_id']=='glimpse')['version_reported_near_name'])
        audit=copy.deepcopy(self.audit);audit['paper_roles']['P071']['semantically_reported_edition']='2.0.1'
        with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['paper_roles']['P078']['raw_near_name_version']='1.1.1'
        with self.assertRaises(ValueError):self.result(audit=audit)
    def test_ledger_compatibility_only_allows_three_exact_new_reviews(self):
        after,_,_=self.result();record=c.review_compatibility(self.before[c.META[7]],after[c.META[7]])
        self.assertEqual(self.before[c.META[7]],reverse_delta(after[c.META[7]],record['paths'][0]))
        ledger=json.loads(after[c.META[7]]);ledger['reviews'][0]['use_summary']='rewritten old source'
        with self.assertRaises(ValueError):c.review_compatibility(self.before[c.META[7]],c.encoded(ledger))


if __name__=='__main__':unittest.main()
