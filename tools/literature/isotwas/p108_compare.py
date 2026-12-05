"""Run both packaged burden engines and compare each transcript with the independently sourced original."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess

from p108_sources import GENES

COMMIT = "f9563cd9018129f1e1c5548570968d1d18066977"
SOURCE_HASH = "0630163d668de2ee8446f222c109a30d01140b43dd182e4e49964013d9fd44d8"


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(original, packaged, stats):
    expect, observed = rows(original), rows(packaged/"results.tsv")
    if len(expect)!=len(observed):
        raise ValueError("The number of returned transcripts differs.")
    for a,b in zip(expect,observed):
        if any(a[k]!=b[k] for k in ("Gene","Feature","topSNP")):
            raise ValueError("Transcript order, identifiers or the top SNP differ.")
        for k in ("Z","P","permute.P","topSNP.P"):
            x,y=float(a[k]),float(b[k])
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError("Unexpected nonfinite numeric result.")
            stats[k]=max(stats[k],abs(x-y))
            if k=="permute.P":
                if not math.isclose(x,y,rel_tol=0,abs_tol=1e-14):
                    raise ValueError("The empirical permutation count differs.")
            elif not math.isclose(x,y,rel_tol=2e-11,abs_tol=1e-15):
                raise ValueError(f"Numeric agreement failed for {k}.")
    return len(expect)


def diagnostics(jar, fixtures, out, java):
    checks={}
    for case, engine, want in (("position-beta","native",0),("position-beta","original",0),("duplicate","auto",0),
                               ("duplicate","native",2),("duplicate","missing-r",3),("R2-equality","native",0),
                               ("R2-equality","original",0),("no-overlap","native",0),("no-overlap","original",0)):
        src=fixtures/case
        label=f"{case}-{engine}"
        dest=out/label
        args=[java,"-jar",jar,"isotwas","burden","--model",src/"model.tsv","--ld",src/"ld.tsv","--gwas",src/"gwas.tsv",
              "--gene",GENES[0],"--out",dest,"--engine",("auto" if engine=="missing-r" else engine),
              "--seed","1789","--alpha","1","--nperms","37","--use-pos",str(case=="position-beta").lower()]
        if engine=="missing-r":
            args+=["--rscript",str(out.resolve()/"deliberately-absent-Rscript")]
        with (out/(label+".log")).open("x") as log:
            p=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
        if p.returncode!=want:
            raise ValueError(f"{label}: expected exit {want}, obtained {p.returncode}")
        manifest=(dest/"manifest.yaml").read_text()
        if want:
            detail=(out/(label+".log")).read_text()+manifest
            if ("Repeated" if want==2 else "SKIP3") not in detail:
                raise ValueError(f"{label}: missing actionable failure or skip")
        elif (src/"original.tsv").exists():
            used="original" if engine=="auto" else engine
            if f"engine_used: {used}" not in manifest or SOURCE_HASH not in manifest:
                raise ValueError(f"{label}: provenance differs")
            check(src/"original.tsv",dest,{k:0.0 for k in ("Z","P","permute.P","topSNP.P")})
        else:
            message=(src/"original-message.txt").read_text().strip()
            if message not in {"The isoform is not predicted at R2 > 0.01","SNPs not found."}:
                raise ValueError(f"{label}: unknown upstream response")
            status=rows(dest/"status.tsv")
            expected="no_matching_SNPs" if case=="no-overlap" else "below_R2_cutoff"
            if rows(dest/"results.tsv") or len(status)!=1 or status[0]["status"]!=expected:
                raise ValueError(f"{label}: empty output or transcript status differs")
        checks[label]={"expected_exit":want,"status":"passed"}
    return checks


def run(jar, work, published, out, java, fixtures=None):
    out.mkdir()
    with jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    cases={}
    for engine, (case,alpha,first,second) in itertools.product(
            ("native","original"),(("alt","0.001","ALT","REF"),("ref","0.001","REF","ALT"),
                                   ("default","0.0000025","ALT","REF"))):
        stats={k:0.0 for k in ("Z","P","permute.P","topSNP.P")}
        count=0
        for gene in GENES:
            source=work/gene
            dest=out/f"{engine}-{case}-{gene}"
            args=[java,"-jar",jar,"isotwas","burden","--model",source/"model.tsv","--ld",source/"ld.tsv",
                  "--gwas",work/"gwas.tsv","--gene",gene,"--out",dest,"--engine",engine,"--alpha",alpha,
                  "--nperms","1000","--seed","1789","--model-a1",first,"--model-a2",second]
            with (out/(dest.name+".log")).open("x") as log:
                subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
            manifest=(dest/"manifest.yaml").read_text()
            if f"engine_used: {engine}" not in manifest or SOURCE_HASH not in manifest:
                raise ValueError(f"{dest.name}: executed engine or source edition differs")
            count+=check(source/f"original-{case}.tsv",dest,stats)
        cases[f"{engine}-{case}"]={"genes":len(GENES),"transcripts":count,"alpha":alpha,"model_a1":first,
                                  "ordered_features_and_top_SNP":"passed","empirical_counts":"passed",
                                  "maximum_absolute_difference":stats}
    source_result=json.loads((published/"published-comparison.json").read_bytes())
    record={"status":"passed","jar_sha256":digest,"software_commit":COMMIT,"package_version":"1.0.0",
            "original_burden_source_sha256":SOURCE_HASH,"cases":cases,"published":source_result,
            "tolerances":{"Z_P_topSNP.P":{"relative":2e-11,"absolute":1e-15},
                          "permute.P":{"relative":0,"absolute":1e-14},
                          "gene_feature_order_and_topSNP":"exact"},
            "scope":"Summary-statistic burden association on the three released adult-cortex models and matched SCZ summary statistics."}
    if fixtures is not None:
        record["diagnostics"]=diagnostics(jar,fixtures,out,java)
    (out/"ORIGINAL-COMPARISON.json").write_text(json.dumps(record,indent=2)+"\n")
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","original_outputs","published_comparison","new_directory"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--diagnostic-inputs",type=Path)
    a=parser.parse_args()
    run(a.jar,a.original_outputs,a.published_comparison,a.new_directory,a.java,a.diagnostic_inputs)
