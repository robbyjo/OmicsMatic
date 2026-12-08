"""Compare the original tagged caller, packaged figures and pileup tables on genuine public human graph alignments."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter
import csv
import json
import math
import os
import subprocess as sp
import sys
import xml.etree.ElementTree as ET
from original_inputs import EXE,LOCI,PROFILES,save,sha
def tsv(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def args(r,profile):
    p=r/"inputs/direct"/profile
    return dict(reads=p/"sorted.bam",vcf=p/"genotypes.vcf",reference=r/"references/genome.fa",catalog=r/"inputs/human/catalog.json",locus=",".join(LOCI),**{"region-extension-length":750 if profile=="HG002-path" else 1000})
def direct(r,profile):
    opts=args(r,profile)
    name=profile+("-750" if profile=="HG002-path" else "")
    d=r/"direct"/name;d.mkdir(parents=True,exist_ok=True)
    cmd=[EXE,"--output-prefix",d/"plot"]
    for k,v in opts.items():cmd.extend(["--"+k,str(v)])
    if not all((d/f"plot.{l}.svg").is_file() for l in LOCI):
        with (d/"caller.log").open("wb") as f:sp.run(cmd,stdout=f,stderr=sp.STDOUT,check=True)
    return d
def packaged(jar,d,options):
    cmd=["java","-jar",str(jar),"reviewer","original","--out",str(d)]
    for k,v in options.items():cmd+=["--"+k,str(v)]
    return sp.run(cmd,capture_output=True,text=True)
def svg_stats(p):
    root=ET.parse(p).getroot();assert root.tag.endswith("}svg")
    shape=Counter(e.tag.split("}")[-1] for e in root.iter())
    return sum(shape[k] for k in ["rect","line","path","polygon","polyline","text"])
def evaluate(r,jar,label,opts,loci,baseline,prefix):
    out=r/"packaged"/label;out.parent.mkdir(exist_ok=True);opts=dict(opts,executable=EXE)
    if not out.exists():
        a=packaged(jar,out,opts);assert a.returncode==0,(label,a.stderr[-650:])
    dir=out/"original";direct_path=lambda suffix:Path(str(baseline/prefix)+suffix)
    files=0
    for name in [".phasing.tsv",".metrics.tsv",*[f".{l}.svg" for l in loci]]:
        assert sha(dir/("plot"+name))==sha(direct_path(name)),(label,name)
        files+=1
    metrics=tsv(dir/"plot.metrics.tsv");phases=tsv(dir/"plot.phasing.tsv");figures=tsv(out/"figures.tsv")
    assert len(figures)==len(loci)
    for row in figures:
        loc=row["locus"];p=[x for x in phases if x["LocusId"]==loc];scores=[float(x["Score"]) for x in p]
        assert len(scores)==int(row["diplotypes"]) and sum(v==max(scores) for v in scores)==int(row["max_score_ties"])
        assert int(row["svg_elements"])==svg_stats(dir/("plot."+loc+".svg"))
    alleles=[float(a) for x in metrics for a in x["AlleleDepth"].split("/")]
    assert all(math.isfinite(v) and v>=0 for v in alleles)
    return dict(profile=label,figures=len(loci),metrics=len(metrics),reported_allele_depths=len(alleles),phasing_candidates=len(phases),identical_original_files=files,zero_depth_alleles=alleles.count(0),svg_elements=sum(int(x["svg_elements"]) for x in figures))
def main(r,jar,digest,source_results=None):
    assert sha(jar)==digest
    def one(profile):return evaluate(r,jar,profile,args(r,profile),LOCI,direct(r,profile),"plot")
    with ThreadPoolExecutor(3) as ex:res=list(ex.map(one,PROFILES))
    extra=[]
    if source_results:
        source_results.mkdir(parents=True,exist_ok=True)
        for locus,sample in [("JPH3","HG00277"),("BEAN1","HG02561")]:
            src=r/"source/reviewer/tests/inputs";key=f"{locus}_{sample}"
            opts=dict(reads=src/"bamlets"/(key+".bam"),vcf=src/"vcfs"/(sample+".vcf"),reference=src/"genomes/HG38_chr16.fa",catalog=src/"catalogs/stranger_variant_catalog_hg38_chr16.json",locus=locus)
            prefix=source_results/key
            if not Path(str(prefix)+".metrics.tsv").exists():
                cmd=[EXE,"--output-prefix",prefix]
                for k,v in opts.items():cmd.extend(["--"+k,str(v)])
                with (source_results/(key+".caller.log")).open("wb") as f:sp.run(cmd,stdout=f,stderr=sp.STDOUT,check=True)
            result=evaluate(r,jar,"tagged-"+key,opts,[locus],source_results,key)
            deposited=r/"source/reviewer/tests/frozen_outputs/images"/(key+"."+locus+".svg")
            rendered=source_results/deposited.name
            result["submitted_svg_byte_identical_to_release_binary"]=sha(deposited)==sha(rendered)
            result["submitted_svg_elements"]=sum(1 for _ in ET.parse(deposited).getroot().iter())
            result["release_svg_elements"]=sum(1 for _ in ET.parse(rendered).getroot().iter())
            extra.append(result)
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=digest,real_HG002_profiles=len(res),deposited_release_controls=len(extra),profiles=res+extra,figures=sum(x["figures"] for x in res+extra),metrics=sum(x["metrics"] for x in res+extra),phasing_candidates=sum(x["phasing_candidates"] for x in res+extra),allele_depths=sum(x["reported_allele_depths"] for x in res+extra),identical_original_files=sum(x["identical_original_files"] for x in res+extra),scope="Five profiles of one NIST HG002 genome, using actual ExpansionHunter graph BAMs and VCFs. Two tagged release samples provide additional independent input cases. Matched every SVG, phasing and allele-depth file byte-for-byte and checked graphic element, candidate and allele counts."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3],Path(sys.argv[4]).resolve() if len(sys.argv)>4 else None)
