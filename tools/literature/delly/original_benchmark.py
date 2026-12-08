"""Compare upstream DELLY 0.7.6 with OmicsMatic on public HCC1954 tumor/normal reads."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp

def run(argv,log):
    with log.open("w") as out:
        sp.run([str(s) for s in argv],stdout=out,stderr=sp.STDOUT,check=True)

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def scenarios(r):
    h=r/"human";ref=r/"references/chr21.fa"
    bams=[h/(s+"_WGS_210.chr21.bam") for s in ["HCC1954T","HCC1954N"]]
    d=r/"direct";d.mkdir(exist_ok=True)
    for i,b in enumerate(bams):
        (h/("single-"+str(i)+".tsv")).write_text("sample_id\tbam\n"+["HCC1954T","HCC1954N"][i]+"\t"+b.name+"\n")
    (h/"merge.tsv").write_text("path\n../direct/tumor-del.bcf\n../direct/normal-del.bcf\n")
    profiles=[]
    def add(name,op,typ,original,packaged,deps=()):
        profiles.append((name,op,typ,original,packaged,deps))
    for typ in ["DEL","DUP","INV","TRA","INS"]:
        add("paired-"+typ.lower(),"call",typ,["-g",ref,"-q","15","-n",*bams],["--reference",ref,"--bams",h/"bams.tsv","--min-mapq","15","--no-indels","true"])
    add("paired-del-indels","call","DEL",["-g",ref,"-q","15",*bams],["--reference",ref,"--bams",h/"bams.tsv","--min-mapq","15"])
    add("paired-del-mad","call","DEL",["-g",ref,"-q","15","-n","-s","3",*bams],["--reference",ref,"--bams",h/"bams.tsv","--min-mapq","15","--mad-cutoff","3","--no-indels","true"])
    for i,name in enumerate(["tumor-del","normal-del"]):
        add(name,"call","DEL",["-g",ref,"-q","15",bams[i]],["--reference",ref,"--bams",h/("single-"+str(i)+".tsv"),"--min-mapq","15"])
    paired=d/"paired-del-indels.bcf"
    for name,mode,opts,choices in [
        ("somatic-default","somatic",[],[]),
        ("somatic-regional","somatic",["-m","0","-a","0.1","-c","0.05","-v","5"],["--min-size","0","--min-alt-fraction","0.1","--max-control-fraction","0.05","--min-coverage","5"]),
        ("germline","germline",["-m","0"],["--min-size","0"])]:
        rawroles=["-s",h/"roles.tsv"] if mode=="somatic" else []
        pkgroles=["--samples",h/"roles.tsv"] if mode=="somatic" else []
        add(name,"filter","DEL",["-f",mode,*rawroles,*opts,paired],["--filter",mode,*pkgroles,*choices,"--input",paired],["paired-del-indels"])
    add("two-sample-merge","merge","DEL",["-p","-c","-b","450","-r","0.75",d/"tumor-del.bcf",d/"normal-del.bcf"],["--inputs",h/"merge.tsv","--precise-only","true","--pass-only","true","--bp-offset","450","--reciprocal-overlap","0.75"],["tumor-del","normal-del"])
    add("joint-genotype","genotype","DEL",["-g",ref,"-v",d/"two-sample-merge.bcf","-u","5",*bams],["--reference",ref,"--bams",h/"bams.tsv","--geno-mapq","5","--sites",d/"two-sample-merge.bcf"],["two-sample-merge"])
    if (h/"producer-sites.bcf").exists():
        add("producer-genotype","genotype","DEL",["-g",ref,"-v",h/"producer-sites.bcf",*bams],["--reference",ref,"--bams",h/"bams.tsv","--sites",h/"producer-sites.bcf"])
    return profiles

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("phase",choices=["direct","packaged","compare"]);a.add_argument("--jar",type=Path);a.add_argument("--jar-sha")
    a.add_argument("--jobs",type=int,default=2);o=a.parse_args()
    os.umask(0o077);r=o.root.resolve();exe=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly";d=r/"direct"
    assert sha(exe)=="5648c442354b3274e0c8af330409d90d1e6d1b0cce5fed46b321169e9aa6157b"
    profiles=scenarios(r);suite=r/"packaged";suite.mkdir(exist_ok=True)
    if o.phase=="packaged":assert o.jar and o.jar_sha and sha(o.jar)==o.jar_sha
    def act(p):
        n,op,typ,orig,pkg,deps=p;out=suite/n
        if o.phase=="direct":
            log=d/(n+".log")
            if not (log.exists() and "Done." in log.read_text()):run([exe,"call" if op=="genotype" else op,"-t",typ,"-o",d/(n+".bcf"),*orig],log)
        elif o.phase=="packaged":
            if not (out/"analysis-status.json").exists():run(["java","-jar",o.jar,"delly","original-"+op,"--type",typ,"--executable",exe,"--out",out,*pkg],suite/(n+".terminal.log"))
    if o.phase!="compare":
        completed=set();remaining=profiles[:]
        while remaining:
            ready=[p for p in remaining if set(p[-1])<=completed]
            assert ready
            with concurrent.futures.ThreadPoolExecutor(o.jobs) as pool:list(pool.map(act,ready))
            for p in ready:completed.add(p[0]);remaining.remove(p)
        return
    rows=[]
    for name,operation,typ,orig,pkg,deps in profiles:
        out=suite/name;b=d/(name+".bcf");v=out/"original.bcf"
        summary=next(csv.DictReader((out/"summary.tsv").open(),delimiter="\t"))
        assert b.exists()==v.exists()==(summary["source_bcf_emitted"]=="true")
        if b.exists():
            compare=["bcftools","view","--no-version","-Ov"]
            left=sp.check_output([*compare,b]);right=sp.check_output([*compare,v]);assert left==right==(out/"original.vcf").read_bytes(),name
            scientific=b"\n".join(l for l in left.splitlines() if not l.startswith(b"#"))
            n=len(scientific.splitlines())
            samples=sp.check_output(["bcftools","query","-l",b]).decode().splitlines()
            assert n==int(summary["records"])
            dig=hashlib.sha256(scientific).hexdigest()
        else:
            log=(d/(name+".log")).read_text();assert "No structural variants found!" in log and "Done." in log
            n=0;dig=None;samples=[]
        rows.append(dict(profile=name,operation=operation,source_bcf=b.exists(),records=n,samples=samples,decoded_equal=True if b.exists() else None,record_sha256=dig))
    assert sum(x["records"] for x in rows)>30 and any(x["records"]>0 for x in rows if x["operation"]=="filter")
    report=dict(status="PASS",jar_sha256=sha(o.jar),unmodified_delly_sha256=sha(exe),dataset="Human HCC1954 tumor and matched HCC1954BL; five hg19 chr21 intervals",profiles=rows,
                note="Compared complete decoded headers, INFO, FORMAT, genotypes and record order. Positive source calls are regional candidates. Empty original BCF and completed no-file outcomes are distinct.")
    (r/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
