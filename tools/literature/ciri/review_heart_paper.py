"""Recheck the published cardiac BSJ abundance filter and linked supplemental selections."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def tables(archive):
    with zipfile.ZipFile(archive) as z:
        member, = [p for p in z.namelist() if p.endswith("/Supplemental_Table_S5.xlsx")]
        workbook = io.BytesIO(z.read(member))
    sheets = []
    with zipfile.ZipFile(workbook) as z:
        strings = ["".join(run.text or "" for run in v.findall(".//{*}t"))
                   for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for index in (1, 2, 3):
            rows = []
            sheet = ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml"))
            for r in sheet.findall(".//{*}sheetData/{*}row"):
                values = []
                for c in r.findall("{*}c"):
                    value = c.findtext("{*}v")
                    values.append(strings[int(value)] if value is not None and c.get("t") == "s" else value)
                if values and values[0]: rows.append(values)
            header = rows[1]
            assert header[0] == "GRCh38/hg38_COORDINATES"
            assert all(len(row) == len(header) for row in rows[2:])
            sheets.append({row[0]: dict(zip(header,row)) for row in rows[2:]})
            assert len(sheets[-1]) == len(rows)-2
    return sheets


def run(root,jar):
    data = root/"data"
    hits = set()
    support = Counter()
    sample_list = data/"heart-one-cohort.tsv"
    positives = data/"heart-five-reads.tsv"
    with gzip.open(root/"refs/heart.csv.gz","rt") as f, positives.open("w") as w:
        rows = csv.reader(f)
        samples = next(rows)[1:]
        assert len(samples)==len(set(samples))==40
        sample_list.write_text("sample\tcohort\n"+"".join(f"{s}\tall_libraries\n" for s in samples))
        w.write("sample\tcirc_id\n")
        for row in rows:
            assert len(row)==41
            circ = row[0]
            passing = [s for s,n in zip(samples,row[1:]) if float(n)>=5]
            support[len(passing)]+=1
            for s in passing: w.write(f"{s}\t{circ}\n")
            if len(passing)>=20: hits.add(circ)
    full, significant, top = tables(root/"refs/cells-12-02578-s001.zip")
    # The publication labels chromosomes in UCSC style. Report both literal and prefix-normalized joins.
    def norm(k): return k[3:] if k.startswith("chr") else k
    named = set(full)
    literal = len(hits & named)
    h = {norm(k) for k in hits}
    s = {norm(k) for k in named}
    assert len(h)==len(hits)==1500 and len(s)==len(named)==1500
    assert h==s,(len(h-s),len(s-h))
    sig = {k for k,r in full.items() if float(r["P.Value"])<.05}
    combined = {k for k in sig if abs(float(full[k]["logFC"]))>1}
    assert set(significant)<=named and set(top)<=set(significant)
    signature_counts = Counter(r["DE_Pvalue"] for r in significant.values())
    output = {"status":"PASS","source":"GSE198945 / PMC10648415 Supplemental Table S5",
              "raw_observed":sum(support.values()),"article_methods_observed":134712,"article_results_observed":134713,
              "matrix_libraries":40,"minimum_reads":5,"minimum_libraries":20,
              "selected_loci":len(hits),"unique_s5a":len(full),"exact_identifier_matches":literal,
              "chromosome_prefix_normalized_matches":len(h&s),"s5b_rows":len(significant),"s5c_rows":len(top),
              "rounding":"S5A and S5B P values printed to four decimals. S5C retains additional precision.",
              "s5b_reported_groups":dict(signature_counts),
              "s5a_p_lt_point05":len(sig),"s5a_p_lt_point05_s5b_intersection":len(sig & set(significant)),
              "s5a_p_lt_point05_and_absolute_logfc_gt1":len(combined),"same_with_s5b_intersection":len(combined & set(significant)),
              "q_lt_point05_on_s5a":sum(float(r["adj.P.Val"])<.05 for r in full.values()),
              "s5c_in_s5b":len(set(top)&set(significant)),
              "sensitivity_min_libraries":{str(n):sum(v for k,v in support.items() if k>=n) for n in (19,20,21)}}
    if jar:
        target = root/"native-heart"/"published-five-reads"
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"ciri","cohort-overlap","--samples",str(sample_list),
                        "--detections",str(positives),"--prevalence",".5","--prevalence-rule","ge","--out",str(target)],check=True)
        with (target/"summary.tsv").open() as f: summary=list(csv.DictReader(f,delimiter="\t"))
        assert all(int(r["union_loci"])==len(hits) for r in summary)
        with (target/"cohort-totals.tsv").open() as f: mar,=csv.DictReader(f,delimiter="\t")
        assert int(mar["assayed_samples"])==40 and int(mar["loci"])==1500
        with (target/"intersections.tsv").open() as f: pattern,=csv.DictReader(f,delimiter="\t")
        assert pattern=={"all_libraries":"1","count":"1500"}
        with (target/"recurrence.tsv").open() as f: recur=list(csv.DictReader(f,delimiter="\t"))
        assert all(int(r["loci"])==1500 and int(r["cohort_count"])==1 for r in recur)
        with jar.open("rb") as f: output["jar_sha256"]=hashlib.file_digest(f,"sha256").hexdigest()
        output["native_four_tables_checked"]=True
    p=root/("REVIEW-HEART-PUBLISHED.json" if jar else "data/heart-s5-oracle.json")
    p.write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output,sort_keys=True))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--jar",type=Path)
    args=parser.parse_args()
    run(args.root.resolve(),args.jar.resolve() if args.jar else None)
