"""Verify R006 cohort counts, independent R comparisons and the GATK segment control."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

import r006

HERE = Path(__file__).resolve().parent
PAPER = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/PMC11549055.1.xml"
XML_SHA = "ebb601623944632d885da434a8075560aad410860d4137d637bb417d2ebe43c4"
FILES = {"R006.xml": dict(url=PAPER, sha256=XML_SHA),
         "R006.xlsx": dict(url=r006.SOURCE, sha256=r006.SHA256, bytes=r006.SIZE),
         "control.seg": json.loads((HERE/"inputs.json").read_text(encoding="utf8"))["files"]["control.seg"]}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(folder, source):
    folder.mkdir()
    for name, meta in FILES.items():
        if source:
            data = (source/name).read_bytes()
        else:
            with urllib.request.urlopen(meta["url"], timeout=90) as resp:
                data = resp.read()
        check(hashlib.sha256(data).hexdigest() == meta["sha256"], f"Restore the pinned {name}")
        if "bytes" in meta:
            check(len(data) == meta["bytes"], f"Wrong length for {name}")
        (folder/name).write_bytes(data)
    (folder/"manifest.tsv").write_text("sample\tgroup\tpath\ntest-sample\tcontrol\tcontrol.seg\n")
    (folder/"counts.tsv").write_text("sample\tgroup\tcount\ns1\tA\t2\ns2\tA\t0\ns3\tB\t1\ns4\tB\t0\n")
    (folder/"details.tsv").write_text("sample\tevents\tcount\ns2\tcytogenetically normal\t0\n"
                                     "s1\tchr 1: loss, -1 copy, chr 1: CN-LOH\t2\n")


def text(node):
    return " ".join("".join(node.itertext()).split())


def article(file):
    doc = ET.parse(file)
    body = [text(n) for n in doc.findall("./body//p")]
    table = doc.find(".//table-wrap[@id='Tab1']")
    rows = [[text(c) for c in tr] for tr in table.iter("tr")]
    check(rows[16][0] == "2022 ELN genetic risk group, n (%)" and
          rows[17:21] == [["Favorable","41 (41)"], ["Intermediate","22 (22)"],
                          ["Adverse","37 (37)"], ["CN-AML, n (%)","38 (38)"]], "Review Table 1")
    for row, anchor in [(13,"39 patients with cytogenetically normal AML"), (20,"Supplementary Tables 5 and 6"),
                        (56,"Churchill"), (60,"Wilcoxon rank-sum")]:
        check(anchor in body[row-1], f"Review body paragraph {row}")
    return dict(doi="10.1038/s41588-024-01929-x", anchors=[13,20,56,60],
                table1_eln=dict(Favorable=41,Intermediate=22,Adverse=37),
                cn_aml=dict(table1=38,results=39,table6=37),
                interpretation="Resolve the denominators and ELN assignment discrepancies before inference.")


def records(data):
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        strings = [text(x) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        totals = r006.read_table(book,strings,5,("Sample ID","2022 ELN genetic-risk group","Number of CNAs"),100)
        detail = r006.read_table(book,strings,6,("Sample ID","NGS CNA","CNA number by NGS"),37)
    return totals, detail


def rows(file):
    with file.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def compare_table(folder, name, keys, expected):
    actual = rows(folder/(name+".tsv"))
    check(len(actual) == len(expected), f"Wrong number of {name} rows")
    seen = set()
    for r in actual:
        key = tuple(r[k] for k in keys)
        check(key in expected and key not in seen, f"Unexpected {name} row")
        seen.add(key)
        check(set(r) == set(keys) | set(expected[key]), f"Wrong {name} columns")
        for k,v in expected[key].items():
            check(float(r[k]) == v, f"{name} {key} {k} differs")
    return len(seen)


def validate(results, totals, detail):
    expected, hist, classes, chromosomes = {}, {}, {}, {}
    for label in ["ALL", "Adverse", "Favorable", "Intermediate"]:
        cohort = {key for key,(group,n) in totals.items() if label=="ALL" or group==label}
        matched = cohort.intersection(detail)
        detailed = sum(detail[k][1] for k in matched)
        for name, keys in [("cohort",cohort),("detail",matched)]:
            if not keys:
                continue
            values = [totals[k][1] for k in keys]
            e = r006.describe(values)
            e.update(prevalence=e["positive"]/len(values), detailed_samples=len(matched), detailed_events=detailed,
                     without_detail=len(keys)-len(matched), events_without_detail=e["events"]-detailed)
            expected[name,label] = e
            for n,freq in Counter(values).items():
                hist[name,label,str(n)] = dict(samples=freq)
        support = defaultdict(list)
        for k in matched:
            for chrom, kind in r006.events(detail[k][0]):
                support[(kind,)].append(k)
                support[chrom,kind].append(k)
        for key,samples in support.items():
            target = classes if len(key)==1 else chromosomes
            target[("detail",label,*key)] = dict(events=len(samples),positive=len(set(samples)),
                                                 detailed_samples=len(matched))
    return dict(burden=compare_table(results,"burden",["scope","group"],expected),
                distribution=compare_table(results,"distribution",["scope","group","count"],hist),
                classes=compare_table(results,"classes",["scope","group","class"],classes),
                chromosomes=compare_table(results,"chromosomes",["scope","group","chromosome","class"],chromosomes))


def compare_r(rscript, root, totals):
    # No sample IDs are needed by the independent statistical calculations.
    f = root/"aggregate-input.tsv"
    with f.open("x",encoding="utf8") as out:
        out.write("group\tcount\n")
        for group,count in sorted(totals.values()):
            out.write(f"{group}\t{count}\n")
    subprocess.run([rscript,"--vanilla",HERE/"burden.R",f,root/"r.tsv"],check=True,timeout=90)
    a, b = rows(root/"r.tsv"), rows(root/"study/comparisons.tsv")
    check(len(a)==len(b)==4, "Three pairs and one global comparison expected")
    error, n = 0, 0
    for ref,obs in zip(a,b):
        check(ref.keys()==obs.keys(), "Comparison fields")
        for key,val in ref.items():
            if key in ["scope","group1","group2","n"] or val=="NA":
                check(val == obs[key], key)
            else:
                diff = abs(float(val)-float(obs[key]))
                check(diff < 2e-12, f"Review exploratory {key}")
                error = max(error,diff)
                n += 1
    return dict(contrasts=len(a), numeric_fields=n, max_abs_error=error, exploratory=True)


def run(args, root):
    ins = root/"data"
    prepare(ins, args.refs)
    data = (ins/"R006.xlsx").read_bytes()
    audit = r006.audit(data)
    totals, detail = records(data)
    report = dict(sources=FILES, article=article(ins/"R006.xml"), workbook=audit,
                  jar_sha256=sha(args.jar), inputs={p.name:sha(p) for p in sorted(ins.iterdir())}, products={})
    for folder, opts in [("study",["--workbook","data/R006.xlsx","--compare","true"]),
                         ("example",["--counts","data/counts.tsv","--details","data/details.tsv"]),
                         ("segments",["--segments","data/manifest.tsv"])]:
        dest = root/folder
        cmd = [args.java,"-jar",args.jar.resolve(),"gatk-tools","--method","cna-burden",*opts,"--out",folder]
        p = subprocess.run(cmd,cwd=root,capture_output=True,timeout=120)
        check(p.returncode == 0,(folder,p.stderr[-500:]))
        report["products"][folder] = {p.name:sha(p) for p in sorted(dest.glob("*.tsv"))}
    report["checked_tables"] = validate(root/"study", totals, detail)
    report["statistics"] = compare_r(args.rscript,root,totals)
    warnings = (root/"study/WARNINGS.md").read_text(encoding="utf8")
    check(all(word in warnings for word in ["Table 5", "Table 6", "38", "39", "Exploratory", "Churchill"]),
          "Retain study discrepancies")
    # The only TSV output dimensions are scopes, risk labels, event counts, chromosomes and classes.
    for f in (root/"study").glob("*.tsv"):
        check(not any("sample" in field.lower() and field not in {"samples","detailed_samples"}
                      for field in f.read_text().splitlines()[0].split("\t")), "Unexpected sample field")
    ex = rows(root/"example/burden.tsv")[0]
    check((ex["samples"],ex["events"],ex["positive"],ex["without_detail"]) == ("4","3","2","2"), "Example")
    control = rows(root/"segments/classes.tsv")
    check({r["class"]: (r["events"],r["positive"]) for r in control if r["group"]=="ALL"} ==
          {"gain":("1","1"),"loss":("1","1")}, "Segment counts")
    check("ZERO_SPREAD" in (root/"segments/WARNINGS.md").read_text(), "Control baseline")
    report["segment_control"] = dict(gains=1,losses=1,neutral=2,baseline="ZERO_SPREAD")
    if args.examples:
        shutil.copytree(ins,args.examples)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--refs",type=Path,help="Offline directory with pinned R006.xml, R006.xlsx and control.seg")
    p.add_argument("--examples",type=Path,help="New private directory for the three source files and example inputs")
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        result = run(args,Path(temp))
        with args.out.open("x",encoding="utf8") as dest:
            json.dump(result,dest,indent=2,allow_nan=False)
            dest.write("\n")
