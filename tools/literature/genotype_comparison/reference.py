# SPDX-License-Identifier: GPL-3.0-or-later
"""Pinned P042 articles, examples and an independent ST12 extraction."""
import csv
from collections import Counter
from hashlib import sha256
from io import BytesIO
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/"
AUTHORS = "https://raw.githubusercontent.com/RyulKim-Inocras/breast_cancer/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/"
FILES = {
    "article": (PMC + "PMC12851938.1.xml",
                "f0afc65188e9145ff67bf07b2368a662d51fa8661da21a7cad0ea07e94230c9d"),
    "st12.xlsx": (PMC + "41586_2025_9812_MOESM3_ESM.xlsx",
                  "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888"),
    "figure": (AUTHORS + "Figure_2/APOBEC3A3B_germline_deletion.R",
               "d6e69a436a8e8c2b430bd6f034b9eb83c267e21dff266d0a2276862643964e1c"),
    "df_apobec.tsv": (AUTHORS + "Example_data/df_apobec.tsv",
                      "409b529d32636fc5865ea76d0341068adfb2f36e84faaedbc8968bcc16b03b9d"),
    "df_sig_snv_proportion.tsv": (AUTHORS + "Example_data/df_sig_snv_proportion.tsv",
                                "3bb545268c4af10a7ef4d1962a51f54d101117ca1a09268b60b36b8283d6e0fd")
}


def fetch(name):
    url, expected = FILES[name]
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic P042 comparison verification"}), timeout=60) as r:
        data = r.read()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected {name} checksum. Review the source edition before proceeding.")
    return data


def table12(data):
    # Use fixed worksheet coordinates from this exact edition, independently of the Java relationship reader.
    with ZipFile(BytesIO(data)) as z:
        ss = ET.fromstring(z.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in item.findall(".//{*}t")) for item in ss]
        cells = {}
        for cell in ET.fromstring(z.read("xl/worksheets/sheet12.xml")).findall(".//{*}c"):
            name = cell.get("r")
            raw = cell.findtext("{*}v")
            if re.fullmatch(r"[APS]\d+", name) and raw:
                assert name not in cells and cell.get("t") in ("s", "n", None)
                cells[name] = strings[int(raw)] if cell.get("t") == "s" else raw
    assert (cells["A4"], cells["P4"], cells["S4"]) == ("ID", "PAM50", "APOBEC3A/3B germline deletion")
    assert len({cells[f"A{i}"] for i in range(5, 1369)}) == 1364
    groups = Counter((cells[f"P{i}"], cells[f"S{i}"]) for i in range(5, 1369))
    assert {call for group, call in groups} == {"wt", "hetero", "homo"}
    return {s: [groups[s, call] for call in ("wt", "hetero", "homo")] for s in sorted({g for g, _ in groups})}


def references(folder):
    files = {key: fetch(key) for key in FILES}
    for name in ("st12.xlsx", "df_apobec.tsv", "df_sig_snv_proportion.tsv"):
        (folder / name).write_bytes(files[name])
    article = ET.fromstring(files["article"])
    text = next(" ".join("".join(p.itertext()).split()) for p in article.findall(".//body//p")
                if "".join(p.itertext()).startswith("APOBEC-associated mutational signatures"))
    cases = re.search(r"present in (\d+) individuals, (\d+) being homozygous and (\d+) heterozygous", text)
    carriers, homo, hetero = map(int, cases.groups())
    assert carriers == homo + hetero and "P = 0.276" in text
    baseline = re.search(r"([\d,]+) out of ([\d,]+) individuals, with (\d+) being homozygous and (\d+) heterozygous", text)
    n, total, hom, het = [int(k.replace(",", "")) for k in baseline.groups()]
    assert n == hom + het
    script = files["figure"].decode()
    assert 'c("homo", "hetero", "wt")' in script and "arrange(desc(v3_2+v3_13))" in script
    assert "bin_size=30" in script and "dplyr::count(BIN, gdel)" in script
    europe = re.search(r"n=c\((\d+), (\d+), (\d+)\)", script)
    groups = table12(files["st12.xlsx"])
    case_counts = list(map(sum, zip(*groups.values())))
    assert case_counts == [1364 - carriers, hetero, homo]
    assert [x-y for x, y in zip(case_counts, groups["NA"])] == [549, 539, 121]
    counts = {"CUBRICS": case_counts, "Korean_reference": [total-n, het, hom],
              "European_cases": list(map(int, reversed(europe.groups())))}
    matches = re.search(r"([0-9.]+)% in the top (\d+) cases versus ([0-9.]+)% in others", text)
    frac, size, other = matches.groups()
    size = int(size)
    possible = [i for i in range(size+1) if f"{100*i/size:.1f}" == frac
                and f"{100*(case_counts[0]-i)/(1364-size):.1f}" == other]
    assert possible == [3] and size == 30
    a, s = [list(csv.DictReader(files[f].decode().splitlines(), delimiter="\t"))
            for f in ("df_apobec.tsv", "df_sig_snv_proportion.tsv")]
    ids = {row["tumor_id"] for row in a if row["normal_control"] == "FALSE"}
    assert len(a) == len(s) == 10 and len(ids) == 5 and ids.isdisjoint(row["tumor_id"] for row in s)
    return counts, groups, [possible[0], size-possible[0]]
