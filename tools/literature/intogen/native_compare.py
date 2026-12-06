"""Compare every published IntOGen driver/cohort row and original v2023 tiers with the packaged Java commands."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile


def checksum(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(2**20),b""): h.update(block)
    return h.hexdigest()


def table_member(path, leaf):
    with ZipFile(path) as z:
        members=[k for k in z.namelist() if k.split("/")[-1]==leaf]
        assert len(members)==1
        return z.read(members[0]).decode("utf-8-sig")


def command(jar,op,arguments,out):
    proc=subprocess.run(["java","-jar",str(jar),"intogen",op,*[str(x) for x in arguments],"--out",str(out)],
                        cwd=out.parent,capture_output=True,text=True)
    assert proc.returncode==0,(proc.stdout,proc.stderr)
    return out


def read_table(text):
    return list(csv.DictReader(io.StringIO(text),delimiter="\t",quoting=csv.QUOTE_NONE))


def lookup(jar,refs,path,date,legacy=False):
    when={"20200201":"2020","20230531":"2023","20240920":"2024"}[date]
    prefix="legacy-" if legacy else ""
    drivers=refs/(prefix+"IntOGen-Drivers-"+date+".zip")
    cohorts=refs/(prefix+"IntOGen-Cohorts-"+date+".zip")
    path.mkdir()
    genes=table_member(drivers,"Compendium_Cancer_Genes.tsv")
    panels=table_member(cohorts,"cohorts.tsv")
    raw=list(read_table(genes))
    width=len(genes.splitlines()[0].split("\t"))
    sizes=Counter(len(row.split("\t")) for row in genes.splitlines()[1:])
    cohort_data=read_table(panels)
    evidence=defaultdict(list)
    for row in raw: evidence[row["SYMBOL"]].append(row)
    paths={}
    for fmt in ("archive","extracted"):
        a,b=drivers,cohorts
        if fmt=="extracted":
            a=path/"Compendium_Cancer_Genes.tsv";b=path/"cohorts.tsv"
            a.write_text(genes);b.write_text(panels)
        out=command(jar,"lookup",["--release",when,"--drivers",a,"--cohorts",b],path/fmt)
        assert (out/"drivers.tsv").read_text().splitlines()==genes.splitlines()
        assert (out/"cohorts.tsv").read_text().splitlines()==panels.splitlines()
        support=read_table((out/"cohort-gene-evidence.tsv").read_text())
        names={"gene":"SYMBOL","transcript":"TRANSCRIPT","cohort":"COHORT","cancer_type":"CANCER_TYPE","methods":"METHODS",
               "mutations":"MUTATIONS","samples":"SAMPLES","qvalue_combination":"QVALUE_COMBINATION","role":"ROLE"}
        assert len(support)==len(raw)
        assert all(int(observed["source_row"])==i+1 and int(observed["source_fields"])==len(genes_line.split("\t"))
                   and all(observed[k]==original[j] for k,j in names.items())
                   for i,(observed,original,genes_line) in enumerate(zip(support,raw,genes.splitlines()[1:])))
        summary=read_table((out/"gene-evidence.tsv").read_text())
        assert [r["gene"] for r in summary]==list(evidence)
        for row in summary:
            matches=evidence[row["gene"]]
            assert len(matches)==int(row["driver_rows"])
            for key,col in (("cohorts","COHORT"),("cancer_types","CANCER_TYPE"),("methods","METHODS"),("roles","ROLE")):
                labels=list(dict.fromkeys(v for r in matches for v in r[col].split(",")))
                assert row[key].split(",")==labels
            assert len(set(r["COHORT"] for r in matches))==int(row["distinct_cohorts"])
        paths[fmt]=out
    for n in ("drivers.tsv","cohorts.tsv","cohort-gene-evidence.tsv","gene-evidence.tsv"):
        assert (paths["archive"]/n).read_bytes()==(paths["extracted"]/n).read_bytes()
    return dict(release=date,legacy_endpoint=legacy,source_driver_archive_sha256=checksum(drivers),source_cohort_archive_sha256=checksum(cohorts),
                source_and_native_driver_rows=len(raw),source_and_native_cohorts=len(cohort_data),distinct_matched_genes=len(evidence),
                source_driver_widths=dict(sorted(sizes.items())),source_header_width=width,all_raw_driver_and_cohort_fields_equal=True,
                all_numeric_and_named_evidence_fields_equal=True,all_gene_membership_counts_equal=True,archive_and_extracted_products_byte_identical=True)


def read_tier_table(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt") as f:
        tab=csv.DictReader(f,delimiter="\t")
        return tab.fieldnames,list(tab)


def original_tiers(jar,path,combined,expected,tolerance=1e-12):
    scores={}
    for key,threshold in (("01",.01),("05",.05)):
        out=command(jar,"tiers",["--combined",combined,"--threshold",str(threshold)],path/("native-"+key))
        h,a=read_tier_table(out/"tiers.tsv")
        eh,e=read_tier_table(expected[key])
        assert h==eh and len(a)==len(e)
        av={r["SYMBOL"]:r for r in a};ev={r["SYMBOL"]:r for r in e}
        assert len(av)==len(a)==len(ev) and set(av)==set(ev)
        numeric=set(h)-{"SYMBOL","All_Bidders","Significant_Bidders","ROLE"}
        maximum=0.0
        for name,r in ev.items():
            for k in h:
                if k not in numeric or not r[k] or not av[name][k]:
                    assert av[name][k]==r[k],(name,k,av[name][k],r[k])
                    continue
                x,y=float(av[name][k]),float(r[k])
                assert math.isclose(x,y,rel_tol=tolerance,abs_tol=tolerance),(name,k,x,y)
                maximum=max(maximum,abs(x-y))
        order=[r["SYMBOL"] for r in a]==[r["SYMBOL"] for r in e]
        assert all(x["RANKING"]==y["RANKING"] or float(x["RANKING"])==float(y["RANKING"]) for x,y in zip(a,e))
        scores[key]=dict(rows=len(a),columns=len(h),source_gene_tier_counts=dict(Counter(r["TIER"] for r in e)),
                         all_keyed_fields_match=True,tier_and_role_decisions_all_equal=True,rank_order_equal=True,
                         within_rank_order_identical=order,maximum_numeric_absolute_error=maximum)
    return scores


def make_boundary(source,python,directory):
    """Use the unmodified installed v2023 classifier as an independent oracle for mixed tiers and missing candidates."""
    directory.mkdir()
    combined=directory/"boundary.tsv"
    header=["SYMBOL","RANKING","QVALUE_stouffer_w","QVALUE_CGC_stouffer_w","All_Bidders","Significant_Bidders",
            "MUTS","SAMPLES","wmis_cv","wnon_cv","wspl_cv","n_mis","n_non"]
    with combined.open("w") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        for symbol,ranking,q,cgc,wmis,wnon,nmis,nnon in source:
            writer.writerow([symbol,ranking,q,cgc,"dndscv,cbase","cbase",7,5,wmis,wnon,1,nmis,nnon])
    code=("import pandas as pd,sys;from intogen_combination.create_tiers_drivers import run;"
          "f=pd.read_csv(sys.argv[1],sep='\\t');"
          "[(run(f.copy(),threshold=t).to_csv(sys.argv[2]+'/'+k+'.tsv',sep='\\t',index=False)) for k,t in [('01',.01),('05',.05)]]")
    subprocess.run([python,"-c",code,str(combined),str(directory)],check=True,capture_output=True,text=True)
    return combined,{k:directory/(k+".tsv") for k in ("01","05")}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",required=True,type=Path)
    p.add_argument("--reference-archives",required=True,type=Path)
    p.add_argument("--original-prefix",required=True,type=Path,help="Original combination prefix ending in /result, preceding .stouffer.out.gz")
    p.add_argument("--original-python",required=True)
    args=p.parse_args()
    jar=args.jar.resolve();root=args.original_prefix.resolve();refs=args.reference_archives.resolve()
    out=dict(status="PASS",jar_sha256=checksum(jar),compendia={},tier_controls={})
    with tempfile.TemporaryDirectory(prefix="intogen-native-") as workspace:
        w=Path(workspace)
        for k,d in (("2020-current","20200201"),("2020-legacy","20200201"),("2023","20230531"),("2024","20240920")):
            out["compendia"][k]=lookup(jar,refs,w/k,d,k.endswith("legacy"))
        c=w/"seven-method-control";c.mkdir()
        out["tier_controls"]["original_generated_seven_method_cohort"]=original_tiers(jar,c,Path(str(root)+".stouffer.out.gz"),
              {k:Path(str(root)+"."+k+".out.gz") for k in ("01","05")})
        rows=[("A",1,.001,.9,3,1,2,1),("B",2,.07,.249,0.2,3,1,2),("C",3,.01,.25,3,0,0,2),
              ("D",3,.03,.25,1.05,1,2,2),("E",4,.015,.9,1,1,1,1),("F",5,.003,.9,4,1,2,2),("G",5,.004,.01,1,3,2,2),
              ("H",6,.5,0,4,0,2,2),("I",7,"",.01,4,0,2,2)]
        for name,fixture in (("thresholds_and_cgc_rescue",rows),("singleton",rows[:1]),("no_eligible_fdr",rows[-2:])):
            d=w/name;combined,expected=make_boundary(fixture,args.original_python,d)
            out["tier_controls"][name]=original_tiers(jar,d,combined,expected)
        out["source_notes"]={"rank_ties":"Compared by gene and rank. Numeric equivalence and within-rank display order are reported separately.",
                             "seven_method_control":"Generated software-control method evidence, evaluated by the full original v2023 combination."}
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
