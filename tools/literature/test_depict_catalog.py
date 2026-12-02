"""Check that the three DEPICT roles are distinct and the other catalog records survive."""
import copy
import json
import unittest

import depict_catalog as catalog


class DepictCatalogTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.before,cls.registry=catalog.predecessor(catalog.ROOT)
        cls.source=catalog.read(catalog.ROOT/catalog.SOURCE)
        cls.after=catalog.transition(catalog.ROOT,cls.before,cls.registry,cls.source)

    def test_unchanged_raw_paper_population(self):
        changed=[]
        for old,new in zip(json.loads(self.before[catalog.META[0]]),json.loads(self.after[catalog.META[0]]),strict=True):
            self.assertEqual({k:v for k,v in old.items() if k!='tools'},{k:v for k,v in new.items() if k!='tools'})
            for a,b in zip(old['tools'],new['tools'],strict=True):
                if a==b: continue
                self.assertEqual(a['tool_id'],b['tool_id'])
                self.assertEqual(a['tool_id'],'depict')
                for key in ('evidence_paragraph_sha256','evidence_paragraph_index','version_reported_near_name','matched_text'):
                    self.assertEqual(a[key],b[key])
                changed.append(new['paper_id'])
        self.assertEqual(changed,['P035','P074','P162'])

    def test_source_attribution_and_one_family(self):
        roles=json.loads(self.after[catalog.COVERAGE])['roles']
        self.assertFalse(roles['P035']['original_execution_reported'])
        self.assertIsNone(roles['P035']['qualification'])
        self.assertEqual(roles['P074']['reported_edition'],'v1')
        self.assertEqual(roles['P162']['reported_edition'],'v1 rel194')
        self.assertEqual(roles['P074']['available_edition'],roles['P162']['available_edition'])
        for name in [catalog.META[1],catalog.REGISTRY]:
            before=self.registry if name==catalog.REGISTRY else json.loads(self.before[name])
            after=json.loads(self.after[name])
            changes=[b['id'] for a,b in zip(before,after,strict=True) if a!=b]
            self.assertEqual(changes,['depict'])

    def test_ledger_and_counts(self):
        before=json.loads(self.before[catalog.META[7]])['reviews']
        after=json.loads(self.after[catalog.META[7]])['reviews']
        self.assertEqual(before,after[:-3])
        self.assertEqual([r['tool_id'] for r in after[-3:]],['depict']*3)
        self.assertEqual(len(after),2106)
        s=json.loads(self.after[catalog.META[2]])
        self.assertEqual((s['integration_family_counts']['scoped'],s['pending_tool_use_reviews']),(211,645))

    def test_changed_anchor_rejected(self):
        source=copy.deepcopy(self.source)
        source['papers']['P162']['paragraphs']['40']='0'*64
        with self.assertRaisesRegex((ValueError,AssertionError,RuntimeError,SystemExit),'Changed raw anchor'):
            catalog.transition(catalog.ROOT,self.before,self.registry,source)


if __name__=='__main__':
    unittest.main()
