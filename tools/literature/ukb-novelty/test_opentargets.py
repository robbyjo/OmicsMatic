#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline invariants for the release-pinned Open Targets lead-signal export."""
from decimal import Decimal
import io
import json
import unittest
import zipfile

import opentargets as ot


STUDY = "GCST002227"


def lead(i, **kw):
    data = dict(credibleSetId=f"{i:032x}", studyId=STUDY, studyType="gwas",
                leadVariantId=f"16_{100+i}_A_G", chromosome="chr16", leadPosition=100+i,
                leadPValueMantissa=2.0, leadPValueExponent=-14)
    return {**data, **kw}


def page(rows, count=None, terms=("EFO_0004340",), month="12"):
    return ot.encode({"data": {
        "meta": {"dataVersion": {"year": "26", "month": month}},
        "study": {"id": STUDY, "traitFromSource": "Body mass index", "publicationDate": "2013-10-08",
                  "diseases": [{"id": term, "name": "test"} for term in terms],
                  "credibleSets": {"count": len(rows) if count is None else count, "rows": rows}}
    }})


def snapshot(*responses):
    pages = iter(responses)

    def read(data):
        request = json.loads(data)
        if request["variables"]["study"] != STUDY or request["query"] != ot.QUERY:
            raise AssertionError("Unexpected request")
        return next(pages)

    return ot.collect([STUDY], read)


class ReleaseTest(unittest.TestCase):
    def test_mapped_terms_and_underflow(self):
        _, _, hits, audit = snapshot(page(
            [lead(1, leadPValueMantissa=3.0, leadPValueExponent=-374)],
            terms=("EFO_0004874", "MONDO_0005252", "EFO_0004874")))
        self.assertEqual([row[-1] for row in hits], ["EFO:0004874", "MONDO:0005252"])
        self.assertEqual(hits[0][:4], ("16", 101, "16_101_A_G", STUDY))
        self.assertEqual(Decimal(hits[0][4]), Decimal("3e-374"))
        self.assertEqual(len(audit), 2)

    def test_no_assumed_cutoff(self):
        _, _, hits, _ = snapshot(page([lead(1, leadPValueExponent=-1)]))
        self.assertEqual(Decimal(hits[0][4]), Decimal("0.2"))

    def test_distinct_ids_and_matching_hits(self):
        first = lead(1)
        second = dict(first, credibleSetId=f"{2:032x}")
        _, _, hits, audit = snapshot(page([first, second]))
        self.assertEqual(len(hits), 1)
        self.assertEqual([a[-1] for a in audit], ["EXPORTED", "DUPLICATE"])
        with self.assertRaises(ValueError):
            snapshot(page([first, first]))

    def test_all_pages_and_replay(self):
        rows = [lead(i) for i in range(101)]
        result = snapshot(page(rows[:100], 101), page(rows[100:], 101))
        report, raw, hits, audit = result
        self.assertEqual([p["index"] for p in report["pages"]], [0, 1])
        self.assertEqual((len(hits), len(audit)), (101, 101))
        with zipfile.ZipFile(io.BytesIO(raw)) as capture:
            self.assertEqual(ot.collect(None, live=lambda _: self.fail("Online call"), replay=capture), result)

    def test_changed_response_fails_replay(self):
        _, raw, _, _ = snapshot(page([lead(1)]))
        changed = io.BytesIO()
        with zipfile.ZipFile(io.BytesIO(raw)) as original, zipfile.ZipFile(changed, "w") as edited:
            for name in original.namelist():
                edited.writestr(name, original.read(name) if name == "manifest.json" else page([lead(2)]))
        with zipfile.ZipFile(changed) as capture, self.assertRaises(ValueError):
            ot.collect(None, replay=capture)

    def test_missing_or_unsuitable_rows_are_audited(self):
        _, _, hits, audit = snapshot(page([
            lead(1, studyType="eqtl"), lead(2, leadPValueMantissa=None),
            lead(3, leadPValueMantissa=0), lead(4, leadPosition=None), lead(5, chromosome="chrM")]))
        self.assertEqual(hits, [])
        self.assertEqual([a[-1] for a in audit],
                         ["NON_GWAS", "NO_P", "ZERO_P", "NO_LEAD", "UNSUPPORTED_CHROM"])
        self.assertEqual(snapshot(page([lead(1)], terms=[]))[3][0][-1], "NO_TERM")

    def test_fail_closed(self):
        for response in (page([lead(1)], 2), page([lead(1)], month="09"), page([lead(1, leadPosition=999)]),
                         page([lead(1, studyId="OTHER")]), page([lead(1, leadPValueExponent=5)]),
                         page([lead(1, leadPValueMantissa=-1)]), page([lead(1)], terms=["bad"]),
                         b'{"data":null, "errors":[{"message":"missing field"}]}'):
            with self.subTest(response=response[:60]), self.assertRaises(ValueError):
                snapshot(response)
        with self.assertRaises(ValueError):
            snapshot(page([lead(i) for i in range(100)], 101), page([lead(100), lead(101)], 102))

    def test_named_public_ids_only(self):
        for values in ([], ["GCST001", "GCST001"], ["../x"], ["file:///tmp"], ["bad id"],
                       [f"GCST{i}" for i in range(101)]):
            with self.assertRaises(ValueError):
                ot.collect(values, lambda _: self.fail("Unexpected network access"))


if __name__ == "__main__":
    unittest.main()
