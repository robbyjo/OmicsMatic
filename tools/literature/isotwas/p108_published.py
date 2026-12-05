"""Compare private original software results to two independently published sets of statistics."""
import argparse
import csv
from decimal import Decimal
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

from p108_sources import GENES, TABLE


class Preformatted(HTMLParser):
    def __init__(self):
        super().__init__()
        self.blocks = []
        self.on = False

    def handle_starttag(self, tag, attrs):
        if tag == "pre":
            self.blocks.append("")
            self.on = True

    def handle_endtag(self, tag):
        if tag == "pre":
            self.on = False

    def handle_data(self, data):
        if self.on:
            self.blocks[-1] += data


def vignette(path):
    parsed = Preformatted()
    parsed.feed(path.read_text())
    block, = [x for x in parsed.blocks if x.splitlines() and
              x.splitlines()[0].split() == ["##","Gene","Feature","Z","P","permute.P"]
              and "Confirmation.P" in x and "Screen.P.Adjusted" in x
              and len(re.findall(r"^##\s+\d+\s+ENSG\d+\s+ENST\d+", x, re.MULTILINE)) == 10]
    results, leading = {}, {}
    for line in block.splitlines():
        parts = line.strip().split()
        if len(parts) < 5 or parts[0] != "##" or not parts[1].isdecimal():
            continue
        ix = int(parts[1])
        if parts[2].startswith("ENSG"):
            leading[ix] = (parts[2], parts[3])
            results[leading[ix]] = dict(Z=parts[4], P=parts[5], permutation=parts[6])
        elif parts[2].startswith("rs"):
            results[leading[ix]].update(top=parts[2], top_p=parts[3])
    if len(results) != 10 or any(len(x) != 5 for x in results.values()):
        raise ValueError("Could not recover the complete ten-feature rendered comparison")
    return results


def paper_table(path):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open("xl/worksheets/sheet1.xml") as source:
            header = None
            for _, row in ET.iterparse(source, events=("end",)):
                if row.tag != ns + "row":
                    continue
                values = {}
                for cell in row.findall(ns+"c"):
                    key = re.match("[A-Z]+",cell.attrib["r"])[0]
                    value = cell.findtext(ns+"v","")
                    values[key] = strings[int(value)] if cell.get("t")=="s" and value else value
                if header is None:
                    header = values
                    required = {"Dataset", "Trait", "Gene", "Transcript", "Z", "P", "Permutation P",
                                "Top GWAS SNP", "Top GWAS P"}
                    if not required <= set(header.values()):
                        raise ValueError("Unexpected adult-cortex results workbook")
                else:
                    record = {header[k]: v for k,v in values.items() if k in header}
                    if record.get("Gene") in GENES and record.get("Trait","").lower() in {"scz","schizophrenia"}:
                        yield record
                row.clear()


def rounded_equal(actual, printed):
    tolerance = Decimal(1).scaleb(Decimal(printed).as_tuple().exponent) / 2
    return abs(Decimal(actual) - Decimal(printed)) <= tolerance


def tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(originals, release, fitted, output):
    tutorial = vignette(release / "docs/articles/stageassoc.html")
    continuous, reversed_alleles = {}, {}
    for gene in GENES:
        for row in tsv(fitted / gene / "vignette-continuous.tsv"):
            continuous[(gene,row["Feature"])] = row
        for row in tsv(fitted / gene / "original-ref.tsv"):
            reversed_alleles[(gene,row["Feature"])] = row
    if set(continuous) != set(tutorial):
        raise ValueError("Released transcript sets differ")
    primary = {}
    for original, published in (("Z","Z"),("P","P"),("permute.P","permutation"),("topSNP.P","top_p")):
        primary[original] = sum(rounded_equal(row[original], tutorial[k][published]) for k,row in continuous.items())
    primary["topSNP"] = sum(row["topSNP"] == tutorial[k]["top"] for k,row in continuous.items())
    if any(value != len(tutorial) for value in primary.values()):
        raise ValueError("An original result differs from the archived vignette at its displayed precision.")
    signed = []
    matched = set()
    for row in paper_table(originals / TABLE):
        key = row["Gene"], row["Transcript"]
        if key not in continuous:
            continue
        if key in matched:
            raise ValueError("Non-unique schizophrenia result in adult cortex workbook")
        matched.add(key)
        fitted_row, ref = continuous[key], reversed_alleles[key]
        signed.append({"Gene":key[0],"Feature":key[1],"same_signed_Z":math.isclose(float(row["Z"]),float(fitted_row["Z"]),rel_tol=1e-9,abs_tol=1e-10),
                       "reverse_signed_Z":math.isclose(float(row["Z"]),float(ref["Z"]),rel_tol=1e-9,abs_tol=1e-10),
                       "same_P":math.isclose(float(row["P"]),float(fitted_row["P"]),rel_tol=1e-8,abs_tol=1e-15),
                       "same_topSNP":row["Top GWAS SNP"]==fitted_row["topSNP"],
                       "same_top_P":math.isclose(float(row["Top GWAS P"]),float(fitted_row["topSNP.P"]),rel_tol=1e-8,abs_tol=1e-15),
                       "same_permutation_P":math.isclose(float(row["Permutation P"]),float(fitted_row["permute.P"]),rel_tol=1e-8)})
    # This private per-feature diagnostic is never part of the public qualification record.
    output.mkdir()
    (output/"paper-row-comparison.json").write_text(json.dumps(signed,indent=2)+"\n")
    agreement = {name:sum(r[name] for r in signed) for name in ("same_signed_Z","reverse_signed_Z","same_P",
                                                                "same_topSNP","same_top_P","same_permutation_P")}
    if matched != set(continuous):
        raise ValueError("The published adult schizophrenia comparison is missing released transcripts.")
    result={"archived_vignette":{"features":len(tutorial),"fields_matching_at_published_precision":primary},
            "published_adult_cortex":{"matched_features":len(signed),"agreements":agreement}}
    (output/"published-comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("originals","release","fitted","new_output"):
        p.add_argument(key,type=Path)
    a=p.parse_args()
    run(a.originals,a.release,a.fitted,a.new_output)
