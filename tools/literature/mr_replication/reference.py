# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent worksheet reconstruction and R reference for the R053 release."""
import csv
import hashlib
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12256824.1/"
URLS = {
    "workbook": (PMC + "mmc2.xlsx", "0660d0d26ff2803b9795c9956c006da81c99f506b3d1adc429d4a9349d83beb7"),
    "article": (PMC + "PMC12256824.1.xml", "bb8e92c8f105e151fcfd89b13ade7fc5a6184439d75a17a10fd8803874ccf9d3"),
    "pipeline": ("https://raw.githubusercontent.com/DeepVasc-Lab/3-step_sceQTLMR/1d9694953d43eb94dc6efd2dc945851b3937ef15/analysispipeline_main.R",
                 "205eb8681ac99154dea8f15de39aba990bbc6e8e3bcfa46e8bf7cecb469f43e9"),
    "TwoSampleMR": ("https://raw.githubusercontent.com/MRCIEU/TwoSampleMR/v0.6.8/R/mr.R",
                    "a3b4f51bab18ee0ce055b791b13ea430220e7f0854057d258e2fdce8a49979d4"),
}
PARENT = {cell: group for group, names in {
    "CD4": "CD4S CD4NC CD4ET", "CD8": "CD8S CD8NC CD8ET", "B": "B Plasma BM",
    "DC": "DC", "Mono": "MonoC MonoNC", "NK": "NKR NK"
}.items() for cell in names.split()}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def download(name):
    address, checksum = URLS[name]
    with urllib.request.urlopen(address, timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(f"Unexpected release of {name}. Check provenance before continuing.")
    return data.decode()


def control(directory):
    download("article")
    download("pipeline")
    # Only the two unmodified function definitions are needed. Both use base R and stats.
    code = download("TwoSampleMR").splitlines()
    path = directory / "control.R"
    with path.open("x", encoding="utf-8") as handle:
        for name in ["mr_wald_ratio", "mr_ivw"]:
            start, = [i for i, s in enumerate(code) if s.startswith(name + " <- function(")]
            handle.write("\n".join(code[start:code.index("}", start) + 1]) + "\n")
    return path


def read_tables(workbook):
    with zipfile.ZipFile(workbook) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]

        def sheet(n):
            with z.open(f"xl/worksheets/sheet{n}.xml") as xml:
                for _, row in ET.iterparse(xml):
                    if row.tag.endswith("}row"):
                        if int(row.attrib["r"]) > 2:
                            data = {}
                            for cell in row.findall("{*}c"):
                                value = cell.findtext("{*}v")
                                if value:
                                    col = re.sub(r"\d+", "", cell.attrib["r"])
                                    data[col] = strings[int(value)] if cell.get("t") == "s" else value
                            yield data
                        row.clear()

        instruments = {}
        counts = Counter()
        kept = defaultdict(list)
        published = {}
        for n, disease, columns in [(1, "CAD", "CDEFGHPILQ"), (2, "LAS", "CDEFGHOILP"),
                                    (3, "PAD", "CDEFGHPIMQ"), (7, None, "DEFGHIQJMO")]:
            stage = "discovery" if disease else "replication"

            def group(r):
                return (stage, disease, r["A"], r["B"]) if disease else (stage, r["A"], r["B"], r["C"])

            for r in sheet(n):
                key = group(r)
                snp, ea, oa, other_ea, other_oa, bx, sx, by, sy, px = [r.get(c, "-") for c in columns]
                assert (ea, oa) == (other_ea, other_oa) and float(px) < 1e-5
                reject = []
                if disease and {ea, oa} in ({"A", "T"}, {"G", "C"}):
                    reject.append("PALINDROME")
                if sx == "-":
                    reject.append("MISSING_SX")
                assert (*key, snp) not in instruments
                instruments[(*key, snp)] = (ea, oa, other_ea, other_oa, bx, sx, by, sy, px,
                                            "effect_only" if disease else "aligned", ",".join(reject) or "USED")
                counts[key] += 1
                if not reject:
                    kept[key].append([bx, sx, by, sy])
            for r in sheet(n + 3 if disease else 8):
                key = group(r)
                assert key not in published
                published[key] = tuple(r[c] for c in ("CDEFGH" if disease else "DEFGHI"))
        signals = {(r["A"], r["B"], r["C"]): r["D"] for r in sheet(9)}
        assert published.keys() == kept.keys() and len(kept) == 34388 and len(signals) == 38
        return instruments, counts, kept, published, signals


def fit(directory, rscript, groups):
    source = control(directory)
    index = list(groups)
    family = {}
    matrix = directory / "used.tsv"
    reference = directory / "fits.tsv"
    with matrix.open("x", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "family", "bx", "sx", "by", "sy"])
        for i, key in enumerate(index):
            label = family.setdefault(key[:3], len(family))
            for row in groups[key]:
                w.writerow([i, label, *row])
    version = subprocess.check_output([rscript, "--vanilla", Path(__file__).with_suffix(".R"),
                                       source, matrix, reference], cwd=directory, text=True, timeout=300)
    output = {index[int(r["group"])]: r for r in rows(reference)}
    assert output.keys() == groups.keys()
    return version.strip(), output
