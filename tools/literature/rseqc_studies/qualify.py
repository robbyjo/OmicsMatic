"""Compare native RSeQC reports to the original 3.0.1 and 4.0.0 scripts.

Restore the four BAMs and GTF named in docs/literature/rmats/REFERENCE-GCS.json to inputs/.
Place the two extracted PyPI sdists, an isolated deps/ directory and omicsmatic.jar in the
working directory. See docs/rseqc-studies.md for package names and source digests.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

VERSIONS = ("3.0.1","4.0.0")
STATS = ("total_records","qc_failed","duplicate","secondary","unmapped","below_mapq","unique","read1","read2",
         "forward","reverse","non_splice","splice","proper_pair","proper_pair_diff_chrom")
SCRIPTS = {"bam-stat":"bam_stat.py","infer-experiment":"infer_experiment.py","read-distribution":"read_distribution.py"}
ROOT = Path.cwd()
INPUT = ROOT/"inputs"
JAR = ROOT/"omicsmatic.jar"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def convert_gtf(gtf,bed):
    """Construct BED12 on the input coordinates, using exons and the CDS bounds."""
    transcripts = {}
    for line in gtf.read_text().splitlines():
        if line.startswith("#"):
            continue
        chrom,_,feature,start,end,_,strand,_,info=line.split("\t")
        if feature not in ("exon","CDS"):
            continue
        name=re.search(r'transcript_id "([^"]+)"',info)[1]
        row=transcripts.setdefault(name,dict(chrom=chrom,strand=strand,exon=[],CDS=[]))
        assert row["chrom"]==chrom and row["strand"]==strand
        row[feature].append((int(start)-1,int(end)))
    with bed.open("w") as f:
        for name,r in sorted(transcripts.items()):
            exons=sorted(r["exon"])
            start,end=exons[0][0],exons[-1][1]
            cds_start=min(a for a,b in r["CDS"]) if r["CDS"] else end
            cds_end=max(b for a,b in r["CDS"]) if r["CDS"] else end
            print(r["chrom"],start,end,name,0,r["strand"],cds_start,cds_end,0,len(exons),
                  ",".join(str(b-a) for a,b in exons),",".join(str(a-start) for a,b in exons),sep="\t",file=f)
    return len(transcripts)


def original(version,method,bam,bed,extra):
    home=ROOT/("RSeQC-"+version)
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,(ROOT/"deps",home/"lib"))))
    args=[sys.executable,str(home/"scripts"/SCRIPTS[method]),"-i",str(bam)]
    if method!="bam-stat":
        args+=["-r",str(bed)]
    args+=list(extra)
    r=subprocess.run(args,text=True,capture_output=True,check=True,env=env)
    return r.stdout,r.stderr


def native(method,bam,bed,extra=()):
    opts={"-q":"--mapq","-s":"--sample-size"}
    args=["java","-jar",str(JAR),"rseqc",method,"--input",str(bam)]
    if method!="bam-stat":
        args+=["--bed",str(bed)]
    for key,val in zip(extra[::2],extra[1::2]):
        args += [opts[key],val]
    if method=="infer-experiment":
        args+=["--fail-above","0.30"]
    r=subprocess.run(args,text=True,capture_output=True,check=True)
    return [x.split("\t") for x in r.stdout.splitlines()[1:]]


def compare(method,rows,text,log):
    if method=="bam-stat":
        java={k:int(v) for k,v in rows}
        counts=[int(s) for s in re.findall(r"(?m)^\S.*?(?::\s*|[ \t]+)(\d+)[ \t]*$",text)]
        assert list(java)==list(STATS) and list(java.values())==counts,(java,counts)
        return java
    if method=="infer-experiment":
        java=dict(rows)
        match=re.search(r'Total (\d+) usable reads',log)
        assert int(java["usable"])==int(match[1])
        layout="single" if "SingleEnd Data" in text else "paired" if "PairEnd Data" in text else "unknown"
        assert java["layout"]==layout
        for k,u in zip(("failed_fraction","first_fraction","second_fraction"),re.findall(r'Fraction of reads[^\n]*: ([\d.]+)',text),strict=layout!="unknown"):
            assert f"{float(java[k]):.4f}"==u,(k,java[k],u)
        if layout=="unknown":
            assert java["failed_fraction"]==java["exceeds_threshold"]=="NA"
        else:
            assert (java["exceeds_threshold"]=="true")==(10*int(java["ambiguous_overlaps"])>3*int(java["usable"]))
        return java
    totals=dict(rows[:3])
    expected=re.findall(r"(?m)^Total (?:Reads|Tags|Assigned Tags)\s+(\d+)$",text)
    assert list(totals.values())==expected
    upstream=[s.split() for s in text.splitlines() if re.match(r"^(CDS_|[35]'UTR_|Introns|TSS_|TES_)",s)]
    assert len(upstream)==10 and rows[3]==["group","total_bases","tag_count","tags_per_kb"]
    for row,u in zip(rows[4:],upstream,strict=True):
        assert row[:3]==u[:3] and f"{float(row[3]):.2f}"==u[3],(row,u)
    return dict(totals=totals,feature_bases_and_tag_counts={r[0]:[int(r[1]),int(r[2])] for r in rows[4:]})


def verify_case(bam,bed,methods):
    result={}
    for method,extra in methods:
        rows=native(method,bam,bed,extra)
        for v in VERSIONS:
            ref,log=original(v,method,bam,bed,extra)
            data=compare(method,rows,ref,log)
        result[" ".join((method,*extra))]=data
    return result


def controls(work):
    bed=work/"dual.bed"
    bed.write_text("chr1\t100\t250\tplus\t0\t+\t110\t240\t0\t2\t50,50,\t0,100,\n"
                   "chr1\t155\t180\tminus\t0\t-\t160\t175\t0\t1\t25,\t0,\n")
    with bed.open("a") as f:
        f.write("CHR1\t130\t235\tcase_sensitive_chr\t0\t-\t130\t235\t0\t1\t105,\t0,\n")
    methods=[(m,()) for m in SCRIPTS]
    out={}
    for name,flags in [("single",[0,16,0,0,0,0]),("paired",[65,129,81,145,65,129]),("mixed",[0,65,0,129,0,65]),
                       ("no-usable",[256]*6)]:
        path=work/(name+".sam")
        with path.open("w") as f:
            print("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:5000",file=f)
            for i,(pos,cigar,flag) in enumerate(zip((99,105,156,201,125,150),("3S5M25N5M","6M2I3M","5M","3=2X","2M3D6M","1M"),flags)):
                seq="A"*sum(int(n) for n,op in re.findall(r"(\d+)(\D)",cigar) if op in "MIS=X")
                print(f"q{i}",flag,"chr1",pos,35,cigar,"=" if flag&1 else "*",150 if flag&1 else 0,0,seq,"*",sep="\t",file=f)
        out[name]=verify_case(path,bed,methods+[("infer-experiment",("-s","2")),("bam-stat",("-q","36"))])
    return out


def main():
    work=ROOT/"checks"
    work.mkdir(exist_ok=True)
    bed=work/"chrX.bed"
    n=convert_gtf(INPUT/"genes_chrX.gtf",bed)
    result={}
    for bam in sorted(INPUT.glob("*.bam")):
        result[bam.name]=verify_case(bam,bed,[(m,()) for m in SCRIPTS]+[("infer-experiment",("-s","1000","-q","0"))])
    assert len(result)==4
    controls_result=controls(work)
    report=dict(versions=VERSIONS,sdist_sha256={v:digest(ROOT/("RSeQC-"+v+".tar.gz")) for v in VERSIONS},
                packaged_jar_sha256=digest(JAR),reference_bed_sha256=digest(bed),reference_transcripts=n,
                public_samples=result,controls=controls_result,
                public_report_comparisons=len(VERSIONS)*4*4,controlled_report_comparisons=len(VERSIONS)*4*5)
    (ROOT/"QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print("Compared",report["public_report_comparisons"],"public-sample reports and",report["controlled_report_comparisons"],"control reports.")


if __name__=="__main__":
    main()
