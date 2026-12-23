# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent normalization of the public tables. Never infer suppressed counts."""
import csv
from decimal import Decimal
import hashlib
import io
import math
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
AUTHORS = "https://raw.githubusercontent.com/reznik-lab/rrna-hotspots/8c5d6d7d572bf1c37e2976f691568b1698ab9015/"
SOURCES = {
    "workbook": (PMC + "PMC12597822.1/41588_2025_2374_MOESM2_ESM.xlsx",
                 "c3796e777fab0808269617a0e32bf4c73d8bdc0477eeb32edf652a662c6a3779"),
    "script": (AUTHORS + "src/GEL/run_hotspots_snv.R",
               "b9e4f26198ba319d741146114c9bdda5a44e73e0f3047988a215b6ad0b3ff409"),
    "positions": (AUTHORS + "data/hotspots_snv_5.txt",
                  "36508dc7b58b1393e15b94311fae01bb3255f63aa1d4f8251148eb6abe6eba10"),
    "P144": (PMC + "PMC12597822.1/PMC12597822.1.xml",
             "084f83cf713abecdee19731c157de0d166428cd5dd7cd00efc1a41c335288fc0"),
    "R011": (PMC + "PMC12597818.1/PMC12597818.1.xml",
             "9438f3e8f2b2706c2adc1dd50a738de15c42fc2650f41faf8c9368d2435aa919"),
    "P126": (PMC + "PMC11549050.1/PMC11549050.1.xml",
             "a214eb2d9260880b2bd89942bf9acb05b599d60956acbbeaeafa8853c7d994d7"),
    "P202": (PMC + "PMC12808983.1/PMC12808983.1.xml",
             "628c3bf98cb3e43a260fc7576a752e95af465d4ab445df0a7ba6dd1c2a041198"),
}
COLUMNS = "family id successes trials probability alternative tests rule reported_p reported_q reported_or".split()


def fetch(name):
    url, digest = SOURCES[name]
    with urllib.request.urlopen(url, timeout=50) as source:
        b = source.read()
    if hashlib.sha256(b).hexdigest() != digest:
        raise ValueError(f"Check upstream release for {name}")
    return b


def study_sources():
    for key, phrases in {
            "P144": ["one-sided binomial test", "two-sided binomial test"],
            "R011": ["217 previously reported SNPs", "170 (78%) showed directionally consistent effects"],
            "P126": ["eight new rare variants", "binomial P = 0.007", "test seven of them"],
            "P202": ["181 (17.0%", "Only one haploid embryo had a Y chromosome"]}.items():
        doc = " ".join("".join(ET.fromstring(fetch(key)).itertext()).split())
        assert all(token in doc for token in phrases), key
    script = fetch("script").decode()
    assert "successes < 2*expected_number_muts_gene" in script and 'alternative="greater"' in script
    assert "p.adjust(res$p.value,method='BH')" in script
    values = list(csv.reader(io.StringIO(fetch("positions").decode()), delimiter="\t"))
    assert len(values) == 139 and len(values[0]) == 14
    return values[1:]


def workbook(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SOURCES["workbook"][1]
    with zipfile.ZipFile(path) as archive:
        strings = ["".join(s.itertext()) for s in ET.fromstring(archive.read("xl/sharedStrings.xml"))]

        def sheet(i):
            xml = ET.fromstring(archive.read(f"xl/worksheets/sheet{i}.xml"))
            parsed = []
            for row in xml.findall(".//{*}row")[2:]:
                values = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value:
                        values[cell.attrib["r"][0]] = strings[int(value)] if cell.get("t") == "s" else value
                parsed.append(values)
            return parsed

        sites, tissues = sheet(2), sheet(4)
    assert len(sites) == 138 and len(tissues) == 26
    records = []
    original = study_sources()
    for i, row in enumerate(sites):
        copy = original[i]
        assert len(copy) == 15 and row["A"] == copy[0] == str(i + 1)
        assert row["C"] == copy[2] and row["B"] == copy[1]
        for key in "JKLMNO":
            assert math.isclose(float(row[key]), float(copy[ord(key) - ord("A")]), rel_tol=1e-12)
        records.append(["P144_T2", row["C"] + ":" + row["B"], row["J"], row["K"], row["M"],
                        "greater", "6375", "p144", row["N"], row["O"], "NA"])
    # Infer the BH denominator from the first selected row. Cross-check on all selected rows in R.
    assert round(float(sites[0]["O"])/float(sites[0]["N"])) == 6375
    for row in tissues:
        hidden = row["D"] == "<5"
        if not hidden:
            observed = Decimal(row["D"]) / (Decimal(row["B"]) - Decimal(row["D"]))
            null_odds = observed / Decimal(row["F"])
            assert abs(null_odds/(1+null_odds) - Decimal(91)/2351) < Decimal("1e-13")
        records.append(["P144_T4", row["A"], row["D"], row["B"], "91/2351", "two.sided", "26", "none",
                        row["E"], row["G"], "NA" if hidden else row["F"]])
    return records
