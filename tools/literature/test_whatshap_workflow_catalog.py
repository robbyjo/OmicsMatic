"""Synthetic metadata tests only; these never qualify an upstream execution."""
import copy
import json
from pathlib import Path
import re
import unittest
import zipfile

import whatshap_workflow_catalog as c


def synthetic_qualification():
    jar=dict(bytes=1,sha256='0'*64);contexts={}
    common={'phase-original-task-1':4,'phase-original-task-2':5,'phase-original-one-read-CRAM':1,'combined-original-phase':4,'combined-original-tags':2,'haplotag-original-twenty-reads':20,'haplotag-original-unmapped':6}
    for edition in ['2.3','2.4']:
        rows=dict(common)
        if edition=='2.4':rows['haplotag-original-pacbio-CRAM']=26
        cases={'phase-whole-three-task-cohort':0,'phase-and-tag-whole-indels':0,'haplotag-whole-supported-task-cohort':0,'negative-late-index':2,'negative-record-capacity':2,'negative-late-reference-disagreement':2,'negative-owned-process-wall':2,'negative-unqualified-edition':3}
        if edition=='2.3':cases['negative-original-confirmed-late-CRAM']=2
        contexts[edition]=dict(status='ACTUAL_JAVA_WHATSHAP_COHORT_CONTROLS_PASSED',edition=edition,public_main_dispatch=True,positive_cohort_invocations=3,negative_invocations=6 if edition=='2.3'else 5,whole_original_positive_tasks=6 if edition=='2.3'else 7,complete_original_data_comparisons=[dict(case=k,records=v,sha256='0'*64)for k,v in rows.items()],additional_genuine_original_baseline_commands=3,actual_producing_jar=jar,original_source_or_package_patches=False,biological_accuracy_proven=False,author_recipe_reproduced=False,catalog_credit=0,cases=[dict(case=k,exit_code=v,failure=dict(complete_cohort=False))for k,v in cases.items()],original_source_refusals=[dict(original_exit_code=1,whole_original_alignment=dict(bytes=38094,sha256='06abb4034e71e6a23c65b06c69eb23178c87a91e50d82530fe9060c210191aeb'),original_source_patched=False,automatic_version_substitution=False)]if edition=='2.3'else[])
    return dict(schema_version=1,status='PASS_SCOPED_ORIGINAL_WHATSHAP_PUBLIC_COHORTS',windows_tests=dict(tests=99,failures=0,errors=0,skipped=0),linux_tests=dict(tests=99,failures=0,errors=0,skipped=0),public_run=dict(status='completed',conclusion='success',head_sha='0'*40,jobs=[dict(conclusion='success')for _ in range(3)]),contexts=contexts,actual_linux_jar=jar,primary_XMLs_checked=250,new_primary_reviews=3,native_helper_extra_family_credit=False,whole_goal_complete=False)


class WhatsHapCatalog(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root=Path(__file__).resolve().parents[2];archive=cls.root/c.FOLDER/'metadata-before.zip'
        if archive.exists():
            with zipfile.ZipFile(archive)as z:cls.before={n:z.read(n)for n in c.META}
        else:cls.before={n:(cls.root/n).read_bytes()for n in c.META}
        cls.registry=c.read(cls.root/c.prior.FOLDER/'REGISTRY.json');cls.audit=c.read(cls.root/c.SOURCE_REVIEW)
    def result(self,q=None,audit=None):
        return c.transition(self.root,self.before,self.registry,synthetic_qualification()if q is None else q,copy.deepcopy(self.audit if audit is None else audit))
    def test_whole_counts_and_embedded_report(self):
        after,registry,coverage=self.result();papers,tools,summary,ledger=[json.loads(after[c.META[i]])for i in[0,1,2,7]]
        self.assertEqual(c.totals(),c.validate(papers,tools,summary,ledger,registry));self.assertEqual(1,coverage['new_family_credit']);self.assertEqual(0,coverage['new_native_family_credit']);self.assertEqual(3,coverage['new_primary_review_credit'])
        match=re.search(r'<script id="review-data" type="application/json">(.*?)</script>',after[c.META[8]].decode(),re.S);self.assertEqual(dict(papers=papers,tools=tools,summary=summary),json.loads(match[1]))
    def test_every_preceding_review_and_unrelated_observation_remains_exact(self):
        after,_,_=self.result();old=json.loads(self.before[c.META[7]])['reviews'];new=json.loads(after[c.META[7]])['reviews'];self.assertEqual(2070,len(old));self.assertEqual(old,new[:-3]);self.assertEqual(2073,len(new))
        oldpapers={p['paper_id']:p for p in json.loads(self.before[c.META[0]])};newpapers={p['paper_id']:p for p in json.loads(after[c.META[0]])}
        for pid,paper in oldpapers.items():
            self.assertEqual({k:v for k,v in paper.items()if k!='tools'},{k:v for k,v in newpapers[pid].items()if k!='tools'})
            self.assertEqual([u for u in paper['tools']if not(pid in c.MEMBERS and u['tool_id']=='whatshap')],[u for u in newpapers[pid]['tools']if not(pid in c.MEMBERS and u['tool_id']=='whatshap')])
    def test_unrelated_labels_and_providers_do_not_gain_or_lose_credit(self):
        after,registry,_=self.result();old={x['id']:x for x in json.loads(self.before[c.META[1]])};new={x['id']:x for x in json.loads(after[c.META[1]])};self.assertEqual(453,len(new));self.assertEqual(set(old),set(new))
        for key,value in old.items():
            if key!='whatshap':self.assertEqual(value,new[key])
        old={x['id']:x for x in self.registry};new={x['id']:x for x in registry};self.assertEqual(492,len(new));self.assertEqual(set(old),set(new))
        for key,value in old.items():
            if key!='whatshap':self.assertEqual(value,new[key])
    def test_incomplete_or_overclaimed_runtime_qualification_is_refused(self):
        for field in ['native_helper_extra_family_credit','whole_goal_complete']:
            q=synthetic_qualification();q[field]=True
            with self.assertRaises(ValueError):self.result(q=q)
        for field in ['original_source_or_package_patches','biological_accuracy_proven','author_recipe_reproduced']:
            q=synthetic_qualification();q['contexts']['2.4'][field]=True
            with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.3']['complete_original_data_comparisons'].pop()
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['public_run']['jobs'][0]['conclusion']='skipped'
        with self.assertRaises(ValueError):self.result(q=q)
    def test_original_version_specific_refusal_and_no_completed_prefix_are_required(self):
        q=synthetic_qualification();q['contexts']['2.3']['original_source_refusals']=[]
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.3']['cases'][-1]['failure']['complete_cohort']=True
        with self.assertRaises(ValueError):self.result(q=q)
        q=synthetic_qualification();q['contexts']['2.3']['original_source_refusals'][0]['automatic_version_substitution']=True
        with self.assertRaises(ValueError):self.result(q=q)
    def test_primary_doi_anchor_and_role_cannot_be_rewritten(self):
        for field in ['doi','evidence_paragraph_sha256','use_summary','implementation_scope_note']:
            audit=copy.deepcopy(self.audit);audit['proposed_reviews'][0][field]='changed'
            with self.assertRaises(ValueError):self.result(audit=audit)
        audit=copy.deepcopy(self.audit);audit['counts']['supporting_table_cells']=2
        with self.assertRaises(ValueError):self.result(audit=audit)
    def test_reported_versions_are_semantic_overlays_without_raw_field_repair(self):
        after,_,_=self.result();papers=json.loads(after[c.META[0]])
        for pid,expected in [('P210',None),('P214','2.4'),('P247',None)]:self.assertEqual(expected,next(x for p in papers if p['paper_id']==pid for x in p['tools']if x['tool_id']=='whatshap')['version_reported_near_name'])
        audit=copy.deepcopy(self.audit);next(x for x in audit['software_paragraphs']if x['paper_id']=='P210')['semantically_reported_edition']='2.4'
        with self.assertRaises(ValueError):self.result(audit=audit)
    def test_only_three_exact_qualified_reviews_may_use_ledger_compatibility(self):
        after,_,_=self.result();record=c.review_compatibility(self.before[c.META[7]],after[c.META[7]]);self.assertEqual(self.before[c.META[7]],c.dispatch.reverse_delta(after[c.META[7]],record['paths'][0]))
        ledger=json.loads(after[c.META[7]]);ledger['reviews'][0]['use_summary']='rewritten old source'
        with self.assertRaises(ValueError):c.review_compatibility(self.before[c.META[7]],c.encoded(ledger))


if __name__=='__main__':unittest.main()
