"""Compare all cohort results to READv2 and the published Table S3 without exporting pair identifiers."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
from statistics import median

from study_prepare import COHORTS, read_book, sha

FILES = ("Read_Results.tsv","meansP0_AncientDNA_normalized_READv2")
FIELDS = {"OverlapNSNPs":10,"P0_mean":8,"KinshipCoefficient":11,"Zup":6,"Zdown":7}
TOLERANCE = {"OverlapNSNPs":0,"P0_mean":1e-8,"KinshipCoefficient":1e-8,"Zup":1e-6,"Zdown":1e-6}
def read_results(path):
    with path.open() as src:
        reader=csv.DictReader(src,delimiter="\t")
        out={}
        for row in reader:
            pair=tuple(sorted(row["PairIndividuals"].split(",")))
            assert len(pair)==2 and pair[0]!=pair[1] and pair not in out
            out[pair]=row
        return tuple(reader.fieldnames),out

def summarize(bag):
    rows=[(r,output) for _,r,output in bag]
    agree=lambda field,column:sum(str(r[column])==o[field] for r,o in rows)
    metrics={}
    for field,column in FIELDS.items():
        delta=[abs(float(o[field])-float(r[column])) for r,o in rows if o[field] not in {"NA","N/A","nan","NaN",""} and r[column] is not None]
        metrics[field]=dict(paired_numeric_values=len(delta),unavailable_estimates=len(rows)-len(delta),tolerance=TOLERANCE[field],within_tolerance=sum(d<=TOLERANCE[field] for d in delta),
                            median_absolute_difference=median(delta),maximum_absolute_difference=max(delta))
    return dict(pairs=len(rows),same_reported_degree=agree("Rel",5),same_subtype_including_NA=agree("1st_Type",9),
                first_degree_rows=sum(r[5]=="First Degree" for r,o in rows),
                same_first_degree_subtypes=sum(r[5]=="First Degree" and r[9]==o["1st_Type"] for r,o in rows),
                metrics=metrics)
def stats(values):
    return dict(minimum=min(values),median=median(values),maximum=max(values))
def compare_public(root,mode,meta,source):
    idmap={v[0]:v[2] for v in meta if v[2]}
    resolved=[]
    ambiguous=[]
    groups={}
    for g in COHORTS:
        _,results=read_results(root/mode/g/FILES[0])
        rows=[];folds=[]
        for index,r in enumerate(source,3):
            opts=[(a,b) for a in r[0].split("/") for b in r[1].split("/")]
            for alternative,(a,b) in enumerate(opts,1):
                key=tuple(sorted((idmap[a],idmap[b])))
                o=results.get(key)
                if o is None:continue
                if len(opts)!=1:
                    ambiguous.append(dict(supplement_row=index,alternative_in_label_order=alternative,cohort=g,
                        relationship_matches=o["Rel"]==r[5],subtype_matches=o["1st_Type"]==r[9],
                        published_overlap=int(r[10]),recomputed_overlap=int(o["OverlapNSNPs"]),
                        published_normalized_P0=float(r[8]),recomputed_normalized_P0=float(o["P0_mean"])))
                else:
                    rows.append((index,r,o))
                    if int(o["OverlapNSNPs"])==int(r[10]):
                        folds.append(float(o["Nonnormalized_P0"])/float(r[8]))
        assert rows
        resolved.extend(rows)
        groups[g]=dict(all_pairs=len(results),all_degree_counts=dict(Counter(r["Rel"] for r in results.values())),
                       computed_median_raw_P0=median(float(r["Nonnormalized_P0"]) for r in results.values()),
                       implied_normalization_from_matched_overlap_rows=stats(folds),published_subset=summarize(rows))
    assert len(resolved)==len({i for i,_,_ in resolved})==103 and len(ambiguous)==2
    diffs=[dict(workbook_row=i,published_overlap=int(r[10]),recomputed_overlap=int(o["OverlapNSNPs"]))
           for i,r,o in resolved if int(r[10])!=int(o["OverlapNSNPs"])]
    return dict(resolved=summarize(resolved),per_cohort=groups,compound_label_evaluations=ambiguous,
                discrepant_unambiguous_overlap_rows=diffs)

def numbers(cell):
    if cell in {"","NA","NaN","nan","N/A","None","null"}:return []
    if "," in cell:
        return [float(v.strip()) for v in cell.strip("[]").split(",")]
    return [float(cell)]
def compare_implementations(root,source_mode,native_mode):
    result={}
    for g in COHORTS:
        result[g]={}
        for name in FILES:
            head,source=read_results(root/source_mode/g/name);head_java,native=read_results(root/native_mode/g/name)
            assert head_java==head and source.keys()==native.keys(),(g,name,"columns or pairs")
            diffs={k:0.0 for k in head if k not in {"PairIndividuals","Rel","1st_Type"}}
            categories={k:0 for k in head if k in {"Rel","1st_Type"}}
            failures=Counter()
            for key,a in source.items():
                b=native[key]
                for k in categories:
                    categories[k]+=a[k]==b[k]
                    if a[k]!=b[k]:failures[k]+=1
                for k in diffs:
                    x,y=numbers(a[k]),numbers(b[k])
                    if len(x)!=len(y):failures[k]+=1;continue
                    for v,w in zip(x,y):
                        if math.isnan(v) or math.isnan(w):
                            if not (math.isnan(v) and math.isnan(w)):failures[k]+=1
                        elif not math.isfinite(v) or not math.isfinite(w):
                            if v!=w:failures[k]+=1
                        else:
                            diffs[k]=max(diffs[k],abs(v-w))
                            if not math.isclose(v,w,rel_tol=2e-9,abs_tol=2e-9):failures[k]+=1
            result[g][name]=dict(pairs=len(source),same_pair_set=True,same_columns=True,
                                 categorical_matches=categories,maximum_absolute_difference=diffs,
                                 discrepant_fields=dict(failures))
    return result
def main(root,output,jar_sha,source_script):
    meta,source=read_book(root/"table.xlsx")
    assert len(source)==104
    consensus=Counter()
    for r in source:
        read,other=str(r[5]),str(r[12]).lower()
        if read=="First Degree":
            consensus["first_parent_offspring" if other=="parent-offspring" else "first_full_siblings"]+=1
        else:
            consensus[{"second degree":"second_degree","second/third degree":"second_or_third","unrelated":"unrelated"}[other]]+=1
    summary=dict(status="PASS",study="P071",source_tag="2.1.1",original_script_sha256=sha(source_script),
        reported_protocol=dict(cohorts=list(COHORTS),genome_wide=True,normalization="within-group median of all pairwise raw P0",
                               jackknife_block_bp=50000000,first_degree_subtype_bp=20000000),
        published_table=dict(rows=len(source),READ_classes=dict(Counter(r[5] for r in source)),
                             READ_subtypes=dict(Counter(r[9] for r in source)),lcMLkin_comparison=dict(consensus),
                             independent_evidence="Study main text reports 25 high-confidence first/second-degree pairs after 22 genetically identical individuals were removed."),
        direct_50Mb_vs_published=compare_public(root,"direct",meta,source),
        direct_5Mb_sensitivity_vs_published=compare_public(root,"sensitivity",meta,source),
        warnings=["Two alternatives of one slash-delimited Table S3 sample are retained separately; neither was silently selected.",
                  "The paper specifies 50-Mb jackknife blocks. The separate 5-Mb condition evaluates sensitivity and does not establish which historical command was used."])
    if jar_sha:
        assert len(jar_sha)==64 and set(jar_sha)<=set("0123456789abcdef")
        summary["jar_sha256"]=jar_sha
        summary["source_vs_native"]=compare_implementations(root,"direct","native")
        summary["source_vs_native_sensitivity"]=compare_implementations(root,"sensitivity","native-5mb")
        summary["status"]="PASS" if all(not f["discrepant_fields"] for k in ("source_vs_native","source_vs_native_sensitivity")
            for group in summary[k].values() for f in group.values()) else "FAIL"
    with output.open("x") as out:json.dump(summary,out,indent=2,allow_nan=False);out.write("\n")
    assert summary["status"]=="PASS", "Source/native mismatch. See recorded aggregate diagnostics."
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("output",type=Path);j=p.add_mutually_exclusive_group();j.add_argument("--jar",type=Path);j.add_argument("--validated-jar-sha256");p.add_argument("--source-script",type=Path,required=True)
    a=p.parse_args();main(a.root,a.output,sha(a.jar) if a.jar else a.validated_jar_sha256,a.source_script)
