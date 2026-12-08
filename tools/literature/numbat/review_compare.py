"""Compare genuine WGS/RNA inputs against the source R functions and packaged Java."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
from pathlib import Path
from review_published import METHODS, SAMPLES, tab

H = ["CHROM","seg_start","seg_end","cnv_state"]
JAR = "9aa04be52bc0612310d50dae5f8cf4a77074a791144971ea83cfa1d13403f394"

def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))

def main():
    q = argparse.ArgumentParser()
    q.add_argument("--stage", type=Path, required=True); q.add_argument("--jar", type=Path, required=True)
    q.add_argument("--rscript", type=Path, required=True)
    args = q.parse_args()
    stage=args.stage.resolve();d=stage/"derived";jar=args.jar.resolve()
    assert hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()==JAR
    prof=[]
    for i,s in enumerate(SAMPLES):
        for method in METHODS[1:]:
            prof.append((f"figure-{i+1}-{method}-all",s+"-DNA.tsv",s+"-"+method+".tsv","all","release"))
        for state in ["amp","del","loh","bamp","bdel"]:
            prof.append((f"figure-{i+1}-Numbat-{state}",s+"-DNA.tsv",s+"-Numbat.tsv",state,"release"))
    prof.append(("chromosome3-exact-DNA-figure-RNA","published-chr3-wgs.tsv","published-chr3-rna.tsv","nonneutral","release"))
    for cell in (35,42):
        prof.append((f"original-dna-definitions-{cell}",f"printed-dna-{cell}-0.tsv",f"printed-dna-{cell}-1.tsv","all","release"))
    # The NCI-N87 notebook prints all five clone posteriors for the exact 7b region.
    # This state is bdel; compare the direction of loss. The independent scDNA file
    # supplies gain/base/loss fractions and cannot establish integer zero copy.
    ref=json.loads((stage/"refs/NCI-N87.ipynb").read_text())["cells"][41]["outputs"][0]["data"]["text/plain"]
    clones=[row.split() for row in ref[1:]]
    assert len(clones)==5 and len({tuple(a[2:7]) for a in clones})==1 and all(a[6]=="bdel" for a in clones)
    chrom,start,end=clones[0][2],int(clones[0][4]),int(clones[0][5])
    bins=[];fraction=[]
    with (stage/"refs/NCIN87_wgs_results_formated.csv").open() as f:
        for r in csv.DictReader(f):
            if r["chr"]!=chrom or int(r["end"])<start or int(r["start"])>end:continue
            frac=[float(r[s+"_wgs"]) for s in ["gain","base","loss"]]
            assert abs(sum(frac)-1)<1e-6
            call=["amp","neu","del"][frac.index(max(frac))]
            bins.append([chrom,max(start,int(r["start"])),min(end,int(r["end"])),call]);fraction.append(frac[2])
    assert bins and all(r[3]=="del" for r in bins)
    tab(d/"NCI-DNA.tsv",H,bins);tab(d/"NCI-state.tsv",H,[[chrom,start,end,"del"]]);tab(d/"NCI-confident.tsv",H,[])
    assert max(float(r[7]) for r in clones)<.5
    for state in ("state","confident"):prof.append(("NCI-"+state,"NCI-DNA.tsv","NCI-"+state+".tsv","del","release"))
    tab(stage/"profiles.tsv",["profile","truth","calls","state","gaps"],prof)
    runner=Path(__file__).resolve().with_name("review_compare.R")
    with (stage/"original.log").open("w") as f:
        subprocess.run([str(args.rscript),"--vanilla",str(runner),str(stage)],check=True,stdout=f,stderr=f)
    refs={(r.pop("profile"),r.pop("CHROM")):r for r in read(stage/"original.tsv")}
    counts=dict(integers=0,finite_rates=0,nonfinite_rates=0);maxerr=0.
    numeric=[];prod=stage/"packaged";prod.mkdir(exist_ok=False)
    for key,truth,calls,state,gaps in prof:
        dest=prod/key
        with (prod/(key+".log")).open("w") as log:
            cmd=["java","-jar",str(jar),"numbat","compare-calls","--truth",str(d/truth),"--calls",str(d/calls),"--state",state,"--out",str(dest)]
            if gaps=="none":cmd+=["--gaps","none"]
            subprocess.run(cmd,stdout=log,stderr=log,check=True)
        sums=read(dest/"summary.tsv");assert len(sums)==1
        for row in [dict(CHROM="ALL",**sums[0])]+read(dest/"chromosomes.tsv"):
            orig=refs.pop((key,row.pop("CHROM")))
            for col,v in orig.items():
                if col.endswith("_bp"):assert int(v)==int(row[col]); counts["integers"]+=1
                else:
                    v=float("nan") if v=="NA" else float(v);vv=float(row[col])
                    if math.isnan(v):assert math.isnan(vv);counts["nonfinite_rates"]+=1
                    else:
                        err=abs(v-vv);assert err<5e-14;maxerr=max(maxerr,err);counts["finite_rates"]+=1
        numeric.append([key]+[sums[0][x] for x in sums[0]])
    assert not refs
    tab(stage/"numeric.tsv",["profile"]+list(sums[0]),numeric)
    relevant=[r for r in numeric if r[0].startswith("figure") and r[0].endswith("Numbat-all")]
    pooled=[sum(int(r[j]) for r in relevant) for j in range(1,5)]
    out={"status":"PASS","jar_sha256":JAR,"source_release":"1.4.2","profiles":len(prof),"source_functions":["evaluate_calls","compare_segs"],
         "comparisons":counts,"max_abs_rate_difference":maxerr,"five_sample_figure_pooled_precision":pooled[2]/pooled[1],
         "five_sample_figure_pooled_recall":pooled[2]/pooled[0],"five_sample_figure_pooled_jaccard":pooled[2]/pooled[3],
         "NCI_N87":{"measured_scDNA_bins":len(bins),"bin_loss_fraction_range":[min(fraction),max(fraction)],"loss_is_most_frequent_state_bins":sum(r[3]=="del" for r in bins),
         "loss_fraction_above_half_bins":sum(x>0.5 for x in fraction),
         "source_RNA_clone_posteriors":len(clones),"maximum_p_bdel":max(float(r[7]) for r in clones),"above_0_5":0,
         "comparison":"Assesses direction of loss at the published 7b segment. DNA categories do not measure homozygous deletion."}}
    (stage/"REVIEW-COMPARISON.json").write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":main()
