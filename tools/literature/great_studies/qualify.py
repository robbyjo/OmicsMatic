"""Compare native GREAT domains with original C, region hits with BEDTools and p-values with R."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess as sp


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["data","out","jar","great-domains"]:
        parser.add_argument("--"+key, required=True, type=lambda p: Path(p).resolve())
    a = parser.parse_args()
    a.out.mkdir()
    d, out = a.data, a.out
    def java(op,dest,genome,*args,code=0):
        r = sp.run(["java","-Xmx3g","-jar",str(a.jar),"great",op,"--out",str(dest),"--assembly",genome,*map(str,args)],
                   capture_output=True,text=True)
        if r.returncode != code:
            raise RuntimeError(r.stdout+r.stderr)
        return r.stderr
    def intersect(points,domains,output):
        with output.open("w") as f:
            sp.run(["bedtools","intersect","-a",points,"-b",domains,"-wa","-wb"],stdout=f,check=True)
    def domains_for_intersect(src,dest):
        with src.open() as inp,dest.open("w") as fo:
            for line in inp:
                _,start,end,*_ = line.split()
                if int(end)>int(start):
                    fo.write(line)
    result = {}
    symbols = {}
    for genome in ["hg38","mm9"]:
        tss = out/(genome+".tss")
        sizes = d/(genome+".chrom.sizes")
        with gzip.open(d/(genome+".genes.tsv.gz"),"rt") as source,tss.open("w") as f:
            for row in csv.DictReader(source,delimiter="\t"):
                gene=row["#Gene_IDs"]
                if gene == "NA":
                    gene = "symbol/" + row["Symbol"]
                f.write("\t".join([row["CHROM"],row["POS"],row["STRAND"],gene])+"\n")
                if genome=="hg38":
                    assert gene not in symbols or symbols[gene]==row["Symbol"]
                    symbols[gene]=row["Symbol"]
        for rule in ["oneClosest","twoClosest","basalPlusExtension"]:
            label=genome+"-"+rule
            c=out/(label+".bed")
            sp.run([a.great_domains,tss,sizes,rule,c],check=True)
            java("domains",out/label,genome,"--sizes",sizes,"--tss",tss,"--rule",rule)
            assert (out/label/"domains.bed").read_bytes()==c.read_bytes()
            result[label]={"sha256":sha(c),"domains":len(c.read_text().splitlines())}
    mouse = d/"mouse-peaks.bed"
    java("associate",out/"mouse","mm9","--sizes",d/"mm9.chrom.sizes","--domains",out/"mm9-oneClosest.bed","--regions",mouse)
    expected = {}
    points = out/"mouse-points.bed"
    with mouse.open() as f,points.open("w") as po:
        for line in f:
            chrom,s,e,name,*_ = line.split()
            mid=(int(s)+int(e)-1)//2
            assert name not in expected
            expected[name]=("NONE","NA")
            po.write(f"{chrom}\t{mid}\t{mid+1}\t{name}\n")
    dom=out/"mouse-nonempty.bed"
    domains_for_intersect(out/"mm9-oneClosest.bed",dom)
    hits=out/"mouse-hits.bed"
    intersect(points,dom,hits)
    with hits.open() as f:
        for line in f:
            chrom,start,end,name,_,_,_,gene,pos,strand=line.split()
            assert expected[name]==("NONE","NA")
            dist=int(start)-int(pos)
            expected[name]=(gene,str(dist if strand=="+" else -dist))
    got=table(out/"mouse/associations.tsv")
    assert len(got)==len(expected) and all(expected[r["region"]]==(r["gene"],r["signed_tss_distance"]) for r in got)
    result["mouse"]={"peaks":len(got),"unassigned":sum(r["gene"]=="NONE" for r in got)}
    hg=out/"hg38-symbols.bed"
    with (out/"hg38-basalPlusExtension.bed").open() as f,hg.open("w") as fo:
        for line in f:
            fields=line.rstrip().split("\t")
            fields[3]=symbols[fields[3]]
            fo.write("\t".join(fields)+"\n")
    java("enrich",out/"liver","hg38","--sizes",d/"hg38.chrom.sizes","--domains",hg,
         "--background",d/"liver-peaks.bed.gz","--foreground",d/"nk-matched.bed","--gmt",d/"go-bp-2025.gmt")
    selected={line.split()[3] for line in (d/"nk-matched.bed").read_text().splitlines()}
    features={}
    with gzip.open(d/"liver-peaks.bed.gz","rt") as f,(out/"liver-points.bed").open("w") as fo:
        for line in f:
            chrom,start,end,name,*_=line.split()
            assert name not in features
            features[name]=None
            mid=(int(start)+int(end)-1)//2
            fo.write(f"{chrom}\t{mid}\t{mid+1}\t{name}\n")
    domains_for_intersect(hg,out/"human-nonempty.bed")
    intersect(out/"liver-points.bed",out/"human-nonempty.bed",out/"liver-hits.bed")
    terms=defaultdict(set)
    counts={}
    with (d/"go-bp-2025.gmt").open() as f:
        for line in f:
            term,_,*genes=line.rstrip().split("\t")
            counts[term]=[0,0]
            for gene in genes:
                terms[gene].add(term)
    # BEDTools emits contiguous hits per input feature. Count the union of annotations across its genes.
    from itertools import groupby
    with (out/"liver-hits.bed").open() as f:
        for name,group in groupby((s.rstrip().split("\t") for s in f),key=lambda r:r[3]):
            assigned=set().union(*(terms[r[7]] for r in group))
            for term in assigned:
                counts[term][0]+=1
                counts[term][1]+=int(name in selected)
    enriched=table(out/"liver/enrichment.tsv")
    assert set(counts)=={r["term"] for r in enriched}
    for r in enriched:
        assert list(map(int,[r["background_hits"],r["foreground_hits"]]))==counts[r["term"]]
        assert int(r["background"])==len(features) and int(r["foreground"])==len(selected)
    java("test-counts",out/"paper","hg38","--counts",d/"study-counts.tsv")
    replay=table(out/"paper/enrichment.tsv")
    published=table(d/"published.tsv")
    errors={k:max(abs(float(row[k])/float(ref[k])-1) for row,ref in zip(replay,published,strict=True))
            for k in ("p","fold")}
    errors["coverage"]=max(abs(float(row["region_set_coverage"])/float(ref["coverage"])-1)
                           for row,ref in zip(replay,published,strict=True))
    assert max(errors.values())<5e-6 and all(r["q_bh"]=="NA" for r in replay)
    rcode="""a=commandArgs(TRUE);x=read.delim(a[1]); p=with(x,phyper(foreground_hits-1,background_hits,background-background_hits,foreground,lower.tail=FALSE)); stopifnot(max(abs(p-x$p))<1e-10); if(any(!is.na(x$q_bh)))stopifnot(max(abs(p.adjust(p,"BH")-x$q_bh))<1e-10);"""
    for report in ["liver","paper"]:
        sp.run(["Rscript","--vanilla","-e",rcode,out/report/"enrichment.tsv"],check=True)
    bad=out/"mismatch.bed"
    bad.write_text((d/"nk-matched.bed").read_text().splitlines()[0]+"\tdifferent\n")
    warning=java("enrich",out/"invalid","hg38","--sizes",d/"hg38.chrom.sizes","--domains",hg,"--background",d/"nk-matched.bed",
                 "--foreground",bad,"--gmt",d/"go-bp-2025.gmt",code=2)
    assert "exact subset" in warning and not (out/"invalid").exists()
    result["liver"]={"full_depth_regions":len(features),"matched_nk_t_markers":len(selected),"compared_terms":len(enriched),
                     "all_bedtools_counts_and_r_probabilities_agree":True}
    result["paper"]={"rows":len(replay),"groups":sorted({r["group"] for r in replay}),"inferred_background":254979,
                     "maximum_relative_difference_from_printed":errors,"full_fdr_unavailable":True}
    result["controls"]={"different_optional_bed_field":"exit 2; no results published"}
    result["jar_sha256"]=sha(a.jar)
    (out/"QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:result[k] for k in ["mouse","liver","paper"]}))


if __name__=="__main__":
    main()
