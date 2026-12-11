"""Validate the packaged P096 study importer by reading the original worksheet cells independently."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
import subprocess
from statistics import median
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HASHES=("9c09c11020ed4c06f9c735d0bf360160433e42cb4304fc678fbf5076d7a793be","fd4ec24c2f8dc267c9dafcea547e0c151cb5174cbdc65f2257c22e1e42376e85","993d320582df3be0f2441721550127e3ce458c4787fe2aa2a3d63a307e1c1fff")
SHEETS={"pediatric":"Paediatric_minimal_markers","adult":"Adult_minimal_markers"}


def sha(f):
    d=hashlib.sha256()
    with f.open("rb") as src:
        for b in iter(lambda:src.read(1024*1024),b""):
            d.update(b)
    return d.hexdigest()


class Workbook:
    def __init__(self,path):
        with ZipFile(path) as z:
            shared=["".join(t.text or "" for t in item.findall(".//{*}t")) for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
            rels={x.get("Id"):x.get("Target") for x in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
            self.sheets={}
            for s in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet"):
                target=rels[s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
                location=target.lstrip("/") if target.startswith("/") else "xl/"+target
                body={}
                for row in ET.fromstring(z.read(location)).findall(".//{*}row"):
                    values={}
                    for item in row.findall("{*}c"):
                        value=item.findtext("{*}v","")
                        if item.get("t")=="s":value=shared[int(value)]
                        if item.get("t")=="inlineStr":value="".join(t.text or "" for t in item.findall(".//{*}t"))
                        if value:values["".join(x for x in item.get("r") if x.isalpha())]=value
                    if values:body[int(row.get("r"))]=values
                self.sheets[s.get("name")]=body


def readtab(path):
    with path.open(encoding="utf8",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))


def rows(path,expected):
    observed=readtab(path)
    assert [list(x.values()) for x in observed]==expected,path.name


def compare(out,run,age,published):
    with run.open(encoding="utf8",newline="") as f:runrows=list(csv.DictReader(f))
    supplied={(r["clusterName"],r["markerGene"]):r["score"] for r in runrows};assert len(runrows)==len(supplied)
    section=[r for r in readtab(out/"comparison.tsv") if r["age"]==age]
    assert len(section)==len(published.keys()|supplied.keys())
    group={p[0] for p in supplied}; seen=set();summary=Counter()
    for r in section:
        pair=(r["subtype"],r["gene"]);assert pair not in seen;seen.add(pair)
        label="both" if pair in published and pair in supplied else "run_only" if pair in supplied else "published_only"
        assert (r["category"],r["published_fbeta"],r["run_fbeta"],r["subtype_present_in_run"])==(label,published.get(pair,""),supplied.get(pair,""),str(pair[0] in group).lower())
        if label=="both":assert float(r["run_minus_published"])==float(supplied[pair])-float(published[pair])
        else:assert not r["run_minus_published"]
        summary[label]+=1
    assert seen==published.keys()|supplied.keys()
    return dict(source_basename=run.name,source_sha256=sha(run),original_rows=len(runrows),compared_pairs=len(seen),category_counts=dict(summary))


def qualify(a):
    books=(a.markers,a.counts,a.expanded)
    assert tuple(sha(x) for x in books)==HASHES
    markers,counts,expanded=(Workbook(f).sheets for f in books)
    a.out.mkdir()
    out=a.out/"packaged"
    cmd=[str(a.java),"-Xmx768m","-jar",str(a.jar),"nsforest","study","--markers",str(a.markers),"--counts",str(a.counts),"--binary-markers",str(a.expanded),"--out",str(out)]
    for age in SHEETS:
        arg=getattr(a,"compare_"+age)
        if arg:cmd+=["--compare-"+age,str(arg)]
    with (a.out/"package.log").open("x") as log:
        res=subprocess.run(cmd+["--no-config","--no-log"],stdout=log,stderr=subprocess.STDOUT)
    if res.returncode:raise RuntimeError((a.out/"package.log").read_text())
    all_markers=[];source_pairs={};panels=defaultdict(list);flags=Counter()
    for age,sheet in SHEETS.items():
        pairs={}
        for i,r in markers[sheet].items():
            if i==1:continue
            all_markers.append([age,str(i),*[r[c] for c in "ABCDEFGH"]]);pair=(r["B"],r["C"]);assert pair not in pairs
            pairs[pair]=r["D"];panels[age,r["B"]].append((r["C"],r["D"]))
        source_pairs[age]=pairs
    rows(out/"minimal_markers.tsv",all_markers)
    checks=markers["Aevermann_markers_in_our_data"]
    rows(out/"reference_marker_tests.tsv",[[str(i),*[r.get(c,"") for c in "ABCDEFGH"]] for i,r in checks.items() if i!=1])
    source_counts=list(counts.values())[0]
    rows(out/"published_counts.tsv",[[r[c] for c in "ABCDEFGH"] for i,r in source_counts.items() if i!=1])
    summaries=[];binary=[];totals=Counter()
    for age in SHEETS:
        for i,r in source_counts.items():
            if i==1:continue
            group=panels[age,r["A"]]
            values=list(dict.fromkeys(x[1] for x in group));assert len(values)<=1
            summaries.append([age,r["A"],r["H" if age=="pediatric" else "G"],str(len(group)),"|".join(values),"|".join(x[0] for x in group)])
    rows(out/"subtype_scores.tsv",summaries)
    assert set(expanded)=={r["A"] for i,r in source_counts.items() if i!=1}
    for i,r in source_counts.items():
        if i==1:continue
        subtype=r["A"];present=[set() for _ in range(3)]
        for j,v in expanded[subtype].items():
            if j==1:continue
            for ix,(col,cat) in enumerate(zip("ABC",["shared","pediatric_specific","adult_specific"])):
                if v.get(col):
                    binary.append([subtype,cat,str(j),v[col]]);totals[cat]+=1
                    assert v[col] not in present[ix];present[ix].add(v[col])
        assert [len(x) for x in present]==[int(r[c]) for c in "BCD"]
    rows(out/"binary_markers.tsv",binary)
    summary=json.loads((out/"summary.json").read_bytes())
    counts=summary["cohorts"]
    assert [counts["pediatric"][k] for k in ("minimal_marker_pairs","distinct_genes","reported_subtype_panels","data7_nuclei")]==[202,157,74,28026]
    assert [counts["adult"][k] for k in ("minimal_marker_pairs","distinct_genes","reported_subtype_panels","data7_nuclei")]==[196,153,75,28026]
    assert summary["shared_distinct_genes"]==76 and summary["shared_subtype_gene_pairs"]==68
    assert summary["age_specific_flag_disagreements"]==summary["subtype_reuse_flag_disagreements"]==0
    medians={}
    for age,pairs in source_pairs.items():
        one_per_panel={subtype:float(value) for (subtype,gene),value in pairs.items()}
        medians[age]=dict(reported_article_median=0.55 if age=="pediatric" else 0.6,
                          median_per_reported_subtype=median(one_per_panel.values()),
                          median_across_marker_rows=median(float(v) for v in pairs.values()))
    comparisons={age:compare(out,getattr(a,"compare_"+age),age,source_pairs[age]) for age in SHEETS if getattr(a,"compare_"+age)}
    return dict(status="PASS",public_doi="10.1038/s41588-024-01990-6",tissue="human temporal cerebral cortex",
                jar_sha256=sha(a.jar),verifier_sha256=sha(Path(__file__)),input_workbooks={f.name:sha(f) for f in books},
                minimal_marker_rows=len(all_markers),subtype_age_rows=len(summaries),external_test_rows=len(checks)-1,
                published_count_rows=len(source_counts)-1,expanded_list_rows=len(binary),expanded_by_category=dict(totals),
                source_counts_and_flags_agree=True,cohorts=counts,shared_gene_symbols=76,shared_subtype_gene_pairs=68,
                missing_pediatric_panel="Exc L2-4 LINC00507 GLP2R",original_result_comparisons=comparisons,
                published_score_medians=medians,package_outputs={f.name:sha(f) for f in sorted(out.glob("*.tsv"))})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("java","jar","markers","counts","expanded","out"):p.add_argument(arg,type=Path)
    for age in SHEETS:p.add_argument("--compare-"+age,type=Path)
    a=p.parse_args();v=qualify(a)
    with (a.out/"STUDY-VALIDATION.json").open("x") as f:json.dump(v,f,indent=2);f.write("\n")
    print(v["minimal_marker_rows"],v["expanded_list_rows"],"published rows matched")
