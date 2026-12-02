"""Independent population and source-attribution checks on the published catalog."""
import copy
import json
import re
import unittest

import gctb_scoring_catalog as catalog


class GctbScoringCatalogTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before, cls.registry = catalog.predecessor(catalog.ROOT)
        cls.roles, cls.reviews = catalog.paper_roles(catalog.ROOT, None)
        cls.snapshot = catalog.transition(catalog.ROOT, cls.before, cls.registry, cls.roles, cls.reviews)

    def test_all_rows_and_raw_fields(self):
        prior = json.loads(self.before[catalog.META[0]])
        current = json.loads(self.snapshot[catalog.META[0]])
        fields = {'use_summary', 'implementation_scope_note', 'supporting_evidence', 'review_status',
                  'evidence_selection', 'source_role_qualification'}
        changes = []
        for old, new in zip(prior, current, strict=True):
            self.assertEqual(old.keys(), new.keys())
            self.assertEqual({k:v for k,v in old.items() if k!='tools'}, {k:v for k,v in new.items() if k!='tools'})
            for a, b in zip(old['tools'], new['tools'], strict=True):
                if a == b:
                    continue
                self.assertEqual((a['tool_id'],b['tool_id']), ('sbayesr','sbayesr'))
                self.assertEqual({k:v for k,v in a.items() if k not in fields}, {k:v for k,v in b.items() if k not in fields})
                changes.append(new['paper_id'])
        self.assertEqual(changes, ['P140','P141','P240'])

    def test_ledger_and_registry(self):
        old = json.loads(self.before[catalog.META[7]])['reviews']
        new = json.loads(self.snapshot[catalog.META[7]])['reviews']
        self.assertEqual(len(old), 2100)
        self.assertEqual(new, old+self.reviews)
        self.assertEqual([r['doi'] for r in new[-3:]], ['10.1038/s41588-025-02391-z','10.1038/s41588-026-02705-9','10.1016/j.ajhg.2026.02.011'])
        for predecessor, current in [(self.registry,json.loads(self.snapshot[catalog.REGISTRY])),
                (json.loads(self.before[catalog.META[1]]),json.loads(self.snapshot[catalog.META[1]]))]:
            changed = [(a,b) for a,b in zip(predecessor,current,strict=True) if a!=b]
            self.assertEqual(len(changed),1)
            a,b=changed[0]
            self.assertEqual((a['id'],b['id'],a['current_coverage'],b['current_coverage']),
                             ('sbayesr','sbayesr','missing','upstream-adapter-validated'))

    def test_distinct_models_and_editions(self):
        annotations=[(r['model'],r['reported_provider_edition'],r['available_runtime_edition']) for r in self.roles.values()]
        self.assertEqual(annotations,[('SBayesR','2.05beta_Linux','2.05beta'),('SBayesRC',None,'2.5.5'),('SBayesR',None,'2.05beta')])
        self.assertEqual(self.roles['P140']['author_code_manifest'],catalog.AUTHORS)
        self.assertNotIn('P105',self.roles)
        self.assertTrue(all(not r['author_cohort_reproduced'] for r in self.roles.values()))
        self.assertEqual(len(self.reviews[1]['supporting_evidence']),1)

    def test_mismatched_source_anchor_is_rejected(self):
        rows=copy.deepcopy(self.reviews)
        rows[1]['evidence_paragraph_sha256']='0'*64
        with self.assertRaisesRegex((ValueError,AssertionError,RuntimeError,SystemExit),'Raw source anchor changed'):
            catalog.transition(catalog.ROOT,self.before,self.registry,self.roles,rows)

    def test_browser_payload_matches_published_data(self):
        page=self.snapshot[catalog.META[8]].decode('utf8')
        match=re.search(r'<script id="review-data" type="application/json">(.*?)</script>',page,re.S)
        data=json.loads(match[1])
        for i,key in enumerate(['papers','tools','summary']):
            self.assertEqual(data[key],json.loads(self.snapshot[catalog.META[i]]))
        self.assertEqual((data['summary']['reviewed_tool_uses'],data['summary']['pending_tool_use_reviews']), (2103,648))


if __name__=='__main__':
    unittest.main()
