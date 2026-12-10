"""Compare native P011 author-mode strand tracks with the independent published BEDTools workflow."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import pyBigWig

LOCUS=("chr8",127433703,129010006)


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file,"sha256").hexdigest()


def f32(x):
    return struct.unpack(">f",struct.pack(">f",float(x)))[0]


def add(rows,chrom,start,end,value):
    if end<=start:
        return
    records=rows.setdefault(chrom,[])
    if records and records[-1][1]==start and records[-1][2]==value:
        records[-1]=(records[-1][0],end,value)
    else:
        records.append((start,end,value))


def read_bedgraph(path,region):
    rows={}
    with path.open() as file:
        for line in file:
            chrom,start,end,value=line.split()
            start,end=int(start),int(end)
            if region:
                if chrom!=region[0]:continue
                start,end=max(start,region[1]),min(end,region[2])
            add(rows,chrom,start,end,f32(value))
    return rows


def read_bw(path):
    rows={}
    with pyBigWig.open(str(path)) as bw:
        if not bw.isBigWig():raise ValueError("Expected bigWig: "+str(path))
        for chrom in bw.chroms():
            for s,e,v in bw.intervals(chrom) or ():
                add(rows,chrom,s,e,v)
    return rows


def summarize(rows):
    total=inside=0
    integral=localized=0.0
    state=hashlib.sha256()
    for chrom,intervals in sorted(rows.items()):
        for start,end,value in intervals:
            total+=end-start
            integral+=(end-start)*value
            local=max(0,min(end,LOCUS[2])-max(start,LOCUS[1])) if chrom==LOCUS[0] else 0
            inside+=local;localized+=local*value
            state.update(chrom.encode()+b"\0"+struct.pack(">iif",start,end,value))
    return dict(intervals=sum(map(len,rows.values())),signal_bases=total,signal_integral=integral,
                ecDNA_region_signal_bases=inside,ecDNA_region_signal_integral=localized,signal_sha256=state.hexdigest())


def mismatch(expected,actual):
    for chrom in sorted(set(expected)|set(actual)):
        a,b=expected.get(chrom,[]),actual.get(chrom,[])
        for i in range(min(len(a),len(b))):
            if a[i]!=b[i]:
                return dict(chrom=chrom,record=i,expected=a[i],native=b[i])
        if len(a)!=len(b):return dict(chrom=chrom,expected_count=len(a),native_count=len(b))
    return None

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--sample",choices=["first250k","whole"],required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();root=a.root.resolve();sample=root/a.sample;out=a.out.resolve()
    guard=json.loads((sample/"filter.json").read_bytes())
    if guard["status"]!="PASS" or not guard["author_bed_filter_equals_bam_filter"]:
        raise ValueError("Complete the independent BAM/BED filtering comparison first")
    source=sample/"source.bed"
    if sha(source)!=guard["bed_sha256"]:raise ValueError("Changed filtered source BED")
    out.mkdir()
    count=guard["retained_records"]
    # The original code prints N/1e6 at six decimal places, then uses GNU bc -l to take its reciprocal.
    divisor=f"{count/1e6:.6f}"
    scale=subprocess.check_output(["bc","-l"],input="1/"+divisor+"\n",text=True).strip()
    region=LOCUS if a.sample=="whole" else None
    bed=source
    if region:
        bed=out/"overlapping.bed"
        with source.open() as f,bed.open("x") as reduced:
            for line in f:
                chrom,s,e,*_=line.split()
                if chrom==region[0] and int(s)<region[2] and int(e)>region[1]:
                    reduced.write(line)
    expected={}
    for strand,name in [("+","positive"),("-","negative")]:
        output=out/(name+".bdg")
        with output.open("xb") as f,(out/(name+"-genomecov.log")).open("xb") as log:
            subprocess.run(["bedtools","genomecov","-bg","-scale",scale,"-strand",strand,
                            "-i",bed,"-g",root/"inputs/hg19.chrom.sizes.txt"],stdout=f,stderr=log,check=True)
        expected[name]=read_bedgraph(output,region)
    package=out/"native"
    cmd=["java","-Xmx4g","-jar",a.jar,"bamscale","endseq","--bam",sample/"aligned.sorted.bam","--mode","author",
         "--blacklist",root/"inputs/hg19.BLACKLISTED.MERGED.bed","--out",package]
    if region:cmd+=["--region",f"{region[0]}:{region[1]}-{region[2]}"]
    with (out/"package.log").open("xb") as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    with (package/"summary.tsv").open() as f:
        summary={r["metric"]:r["value"] for r in csv.DictReader(f,delimiter="\t")}
    count_matches=(int(summary["retained"])==count and int(summary["positive_reads"])==guard["strands"]["+"]
                   and int(summary["negative_reads"])==guard["strands"]["-"])
    compared={}
    for name,baseline in expected.items():
        observed=read_bw(package/(name+".bw"))
        compared[name]=dict(expected=summarize(baseline),native=summarize(observed),
                            first_difference=mismatch(baseline,observed),bigwig_sha256=sha(package/(name+".bw")))
    status="PASS" if count_matches and all(x["first_difference"] is None for x in compared.values()) else "DIFFERENCES"
    result=dict(status=status,accession=guard["accession"],sample=a.sample,region=region,jar_sha256=sha(a.jar),
                input_sha256=sha(sample/"aligned.sorted.bam"),retained_read_counts_match=count_matches,
                filtered_bed_sha256=guard["bed_sha256"],retained_records=count,strands=guard["strands"],rpm_factor_bc=scale,
                tool=subprocess.check_output(["bedtools","--version"],text=True).strip(),tracks=compared,
                upstream_role="Author Snakefile positive and negative BEDTools genomecov tracks. The authors' exact BAMscale release and flags are unknown.",
                whole_study_output_reproduction=False)
    (out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(status,count,[(k,q["first_difference"],q["expected"]["signal_bases"]) for k,q in compared.items()],flush=True)
    return int(status!="PASS")


if __name__=="__main__":
    raise SystemExit(main())
