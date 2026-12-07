"""Check diagnostic-only bundles and partial set failures with the real STAAR engine."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import csv
import hashlib
import json
import subprocess

p=argparse.ArgumentParser()
p.add_argument("--jar",type=Path,required=True);p.add_argument("--work",type=Path,required=True)
p.add_argument("--cohort",type=Path,required=True);p.add_argument("--library",type=Path,required=True)
p.add_argument("--receipt",type=Path,required=True);o=p.parse_args()
w=o.work.resolve();w.mkdir(parents=True,exist_ok=False);h=o.cohort.resolve()
def data(name,text):
    path=w/name;path.write_text(text);return str(path)
def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def emit(path,table):
    with path.open("w",newline="") as f:
        c=csv.DictWriter(f,fieldnames=table[0],delimiter="\t",lineterminator="\n");c.writeheader();c.writerows(table)
members=rows(h/"sets.tsv");gen=rows(h/"genotypes.tsv");af={k:sum(float(x[k]) for x in gen) for k in gen[0] if k!="sample_id"}
low=min(af,key=af.get); common=sorted(af,key=af.get)[-2:]
assert af[low]<10 and all(af[k]/(2*len(gen))>=.001 for k in common)
extra=[dict(gene="LDLR",mask="insufficient-EAC",variant_id=low)]+[dict(gene="LDLR",mask="above-MAF",variant_id=v) for v in common]
emit(w/"mixed.tsv",members+extra);emit(w/"below.tsv",extra)
a=rows(h/"annotations.tsv");a[0]["conservation_phred"]="-10";emit(w/"bad-ann.tsv",a)
sm=rows(h/"samples.tsv");sm[0]["phenotype"]="2";emit(w/"bad-y.tsv",sm)
base=dict(genotypes=str(h/"genotypes.tsv"),samples=str(h/"samples.tsv"),sets=str(h/"sets.tsv"),
          annotations=str(h/"annotations.tsv"),profile="p154",covariates="population",family="binomial",release="0.9.6")
base["r-library"]=str(o.library.resolve())
cases=[("mixed-set-eligibility",0,{"sets":str(w/"mixed.tsv")},"without a reported association"),
 ("ineligible",3,{"sets":str(w/"below.tsv")},"No gene/mask set is eligible"),
 ("absent-data",3,{"genotypes":str(w/"unavailable")},"Restore a missing input"),
 ("absent-package",3,{"release":"0.0.0"},"Requested STAAR"),
 ("absent-rscript",3,{"rscript":str(w/"no-r")},"Cannot launch --rscript"),
 ("unknown-family",2,{"family":"gamma"},"--family"),
 ("paper-related",2,{"kinship":"unused"},"unrelated GLM"),
 ("mismatched-ids",2,{"samples":data("sample.tsv","sample_id\tphenotype\ns1\t0\ns2\t1\n")},"sample IDs differ"),
 ("bad-annotations",2,{"annotations":str(w/"bad-ann.tsv")},"Invalid or out-of-range"),
 ("bad-outcome",2,{"samples":str(w/"bad-y.tsv")},"coded 0/1"),
 ("duplicate-memberships",2,{"sets":data("dup.tsv","gene\tmask\tvariant_id\n"+("LDLR\ttest\t"+low+"\n")*2)},"Duplicate"),
 ("unknown-variant",2,{"sets":data("no-key.tsv","gene\tmask\tvariant_id\nLDLR\ttest\tmissing\n")},"unknown gene/mask/variant")]
prefix=["java","-jar",str(o.jar.resolve()),"staar","original"]
def check(case):
    name,expected,change,text=case;out=w/name
    vals=base|change|{"out":str(out)}
    cmd=prefix+[v for k,x in vals.items() for v in ("--"+k,x)]
    proc=subprocess.run(cmd,text=True,capture_output=True)
    assert proc.returncode==expected and text in proc.stderr,(name,proc.returncode,proc.stderr[-1500:])
    assert text in (out/"WARNINGS.md").read_text() and json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected
    if not expected:
        actual=rows(out/"set-tests.tsv")
        assert sum(x["status"]=="tested" for x in actual)==3
        assert sorted(x["mask"] for x in actual if x["status"]=="skipped")==["above-MAF","insufficient-EAC"]
    else:
        assert not any((out/f).exists() for f in ("set-tests.tsv","components.tsv","eligible-variants.tsv","original"))
        if name=="ineligible":assert len(rows(out/"diagnostic-sets.tsv"))==2
    return dict(case=name,exit_code=expected,warnings_visible=True,admitted_test_sets=3 if not expected else 0)
with ThreadPoolExecutor(max_workers=2) as ex:reports=list(ex.map(check,cases))
old=w/"ineligible/WARNINGS.md";before=old.read_bytes()
pr=subprocess.run(prefix+["--out",str(old.parent)],capture_output=True)
assert pr.returncode==2 and old.read_bytes()==before
reports.append(dict(case="preexisting-output",exit_code=2,unchanged=True))
with o.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
o.receipt.write_text(json.dumps(dict(status="PASS",jar_sha256=sha,cases=reports),indent=2)+"\n")
