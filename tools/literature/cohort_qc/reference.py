# SPDX-License-Identifier: GPL-3.0-or-later
"""Read only the pinned supplementary conditions and public software examples."""
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import operator
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

RAW = "https://raw.githubusercontent.com/"
SOURCES = {
    "supplement": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx",
        "6321a014eb442239930e6ccc830256e4cf351950671a9c5f0c484a9b286d4b13"),
    "concordance": (
        RAW + "broadinstitute/picard/2.20.3/testdata/picard/vcf/"
        "CEUTrio-snps_vs_CEUTrio-snps_GtConcordanceDiff.genotype_concordance_summary_metrics",
        "f95319898c6cddbe34db2a07c67faf1583767f9067e621ca2f9daf45b239ec43"),
    "legacy_wgs": (
        RAW + "broadinstitute/picard/2.20.3/testdata/picard/analysis/"
        "TheoreticalSensitivity/test_Solexa-332667.wgs_metrics",
        "2e4cace99bb4d91d1414c74eb787e6eee1702f9ea5dfd6dfb1053bc08ad39947"),
    "selfsm": (RAW + "DecodeGenetics/read_haps/v0.3/experiments/raw_100_verifyBamID.selfSM",
               "e025be816d6cf018e279f968d76990d69f8110a7ce980a52ed91192b8f14d90c"),
    "haps": (RAW + "DecodeGenetics/read_haps/v0.3/experiments/raw_100_read_haps",
             "eb7c3fabcf495a92ff58cfdf90211142d09147049dfbab0dbf3fe6443eecf7af"),
    "stats": (RAW + "samtools/samtools/1.9/test/stat/11.stats.expected",
              "18391ee239d7129788a28fbf672a192d0aceacf2d99f6bd3f65041e6e910e7ef")
}


def fetch(name):
    url, digest = SOURCES[name]
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic R047 report validation"}), timeout=60) as f:
        data = f.read()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Source changed for {name}. Review against {url} before use.")
    return data


def read_rules():
    """Parse the simple comparisons in Figure S14 without executing downloaded code."""
    with ZipFile(BytesIO(fetch("supplement"))) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    p = {i: " ".join("".join(x.text or "" for x in node.findall(".//{*}t")).split())
         for i, node in enumerate(doc.findall(".//{*}p"), start=1)}
    assert p[355].startswith("Fig. S14") and p[1841].startswith("Table S23")
    assert "mismatch rate >2%" in p[2218] and "ratio > 0.7" in p[2244]
    assert "NRD < 2%" in p[2278] and "separation > 95%" in p[2278]
    assert "at least 95%" in p[2278] and "1% <= FREEMIX < 5%" in p[2278]
    assert "NX<=0.3" in p[1825] and "NX>=0.7" in p[1825]
    assert p[1822].split(" from ")[0] in p[1828]
    metrics = [p[i] for i in range(1817, 1841, 3)]
    conditions = [p[i] for i in range(335, 354) if p[i]]
    assert len(conditions) == 13 and conditions[0] == "QC_VERDICT = 'PASS'"
    rules = []
    for condition, assignment in zip(conditions[1::2], conditions[2::2]):
        match = re.fullmatch(r"if (discordance_prc is not -1 and )?([a-z_0-9]+) (>=|<) ([0-9.]+):", condition)
        guard, variable, symbol, bound = match.groups()
        assert bool(guard) == (variable == "discordance_prc")
        decision = re.fullmatch(r"QC_VERDICT = '(REVIEW|FAIL)'", assignment)[1]
        rules.append((variable, {"<": operator.lt, ">=": operator.ge}[symbol], Fraction(bound), decision))
    return metrics, rules


def expected(row, rules):
    """Use rational numbers and the two distinct S23 denominators."""
    def number(i):
        return Fraction(row[i])

    def corrected(i):
        return number(i) * (1 - sum(map(number, range(i + 1, i + 4)))) / (1 - number(i + 4))

    nx = "-" if row[13] == "-" else ("Female" if number(13) <= Fraction(3, 10)
                                      else "Male" if number(13) >= Fraction(7, 10) else "Undetermined")
    values = [number(6) * 100, corrected(1), nx, corrected(7) * number(12),
              "-" if row[14] == "-" else number(14) * 100, number(15) * 100,
              number(16) * 100 / number(17), -1 if row[18] == "-" else 100 * (1 - number(18))]
    names = {"prc_auto_ge_15x": 0, "coverage": 1, "freemix_percentage": 5,
             "prc_proper_pairs": 6, "discordance_prc": 7}
    labels = ["AUTO_15X", "COVERAGE", "", "", "", "FREEMIX", "PROPER_PAIRS", "DISCORDANCE"]
    verdict = "PASS"
    reasons = {"REVIEW": [], "FAIL": []}
    for name, compare, bound, action in rules:
        i = names[name]
        if values[i] != -1 and compare(values[i], bound):
            verdict = action
            reasons[action].append(labels[i])
    return values, [row[0], verdict, ",".join(reasons["REVIEW"]) or "-", ",".join(reasons["FAIL"]) or "-",
                    "NO_CHIP" if values[-1] == -1 else "AVAILABLE"]
