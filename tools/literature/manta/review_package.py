"""Check each packaged Manta locus decision against independent VCF parsing and BEDTools."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()

def table(path):
    with path.open() as source:
        return list(csv.DictReader(source,delimiter="\t"))

def verify_profile(job):
    root,jar,stage,rep,key=job
    width,coord,mode,fil=key.split("-")
    bed=root/"refs"/("truth-"+width+".bed")
    vcf=root/"VCF"/("tumor.illumina.manta."+rep+".sites.vcf")
    out=stage/rep/key
    out.parent.mkdir(exist_ok=True,parents=True)
    if out.exists():raise FileExistsError(out)
    cmd=["java","-Xmx256m","-jar",str(jar),"manta","review-loci","--vcf",str(vcf),"--targets",str(bed),"--out",str(out),"--filter",fil,"--coordinates",coord,"--match",mode]
    p=subprocess.run(cmd,capture_output=True,text=True)
    if p.returncode:raise ValueError((rep,key,p.returncode,p.stderr[-1000:]))
    source=json.loads((root/"independent"/rep/"adjacencies.json").read_text())
    with gzip.open(root/"independent"/rep/(key+".tsv.gz"),"rt") as stream:
        labels={row[0]:(row[1],json.loads(row[2])) for row in csv.reader(stream,delimiter="\t")}
    targets={}
    for line in bed.read_text().splitlines():
        c,start,end,name=line.split("\t");targets[name]=(c,start,end)
    evidence=table(out/"evidence.tsv")
    assert len(evidence)==len(source)==len(labels)
    expected_hits=set();selected=set();counts=Counter()
    for a,r in zip(source,evidence,strict=True):
        ident=a["id1"]
        decision,hits=labels[ident];counts[decision]+=1
        expect={k:a[k] for k in ("id1","id2","svtype","side1","side2","filter1","filter2")}
        expect.update(pair_status="single_record" if a["pair_status"]=="single" else a["pair_status"],decision=decision,target_count=str(len(hits)))
        for i,pos in enumerate((a["a"],a["b"]),1):
            c,p,lo,hi=pos
            expect.update({f"chrom{i}":c,f"pos{i}":str(p),f"ci{i}_low":str(lo),f"ci{i}_high":str(hi)})
        assert all(r[k]==v for k,v in expect.items()),(rep,key,ident,{k:(r[k],v) for k,v in expect.items() if r[k]!=v})
        if decision=="SELECTED":
            selected.add(ident)
            if a["id2"]!=".":selected.add(a["id2"])
            for name,hit in hits.items():
                expected_hits.add((ident,a["id2"],name,*targets[name],hit))
    observed=table(out/"matches.tsv")
    got={tuple(r[k] for k in ("id1","id2","target","chrom","start0","end0","hit")) for r in observed}
    assert len(got)==len(observed) and got==expected_hits,(rep,key,"overlap",len(got),len(expected_hits))
    expected_vcf=[l for l in vcf.read_text().splitlines() if l.startswith("#") or l.split("\t",3)[2] in selected]
    assert (out/"candidates.vcf").read_text().splitlines()==expected_vcf,(rep,key,"VCF")
    assert len(table(out/"support.tsv"))==0
    summary=table(out/"summary.tsv");assert len(summary)==1
    summary=summary[0]
    for n,x in counts.items():assert int(summary[n.lower()])==x
    assert int(summary["adjacencies"])==len(source) and int(summary["selected_records"])==len(selected)
    return rep,key,dict(decisions=dict(counts),evidence_rows=len(evidence),target_matches=len(got),candidate_vcf_records=len(selected))

def main(a):
    root=a.root.resolve();jar=a.jar.resolve()
    assert digest(jar)==a.sha256
    stage=root/a.stage;stage.mkdir(exist_ok=False)
    control=json.loads((root/"REVIEW-INDEPENDENT.json").read_text())
    jobs=[(root,jar,stage,r,k) for r,v in control["replicates"].items() for k in v["profiles"]]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        results={}
        for rep,k,v in pool.map(verify_profile,jobs):results.setdefault(rep,{})[k]=v
    totals=Counter()
    for z in results.values():
        for v in z.values():
            for k in ("evidence_rows","target_matches","candidate_vcf_records"):totals[k]+=v[k]
    guards={}
    for f in sorted((root/"VCF").glob("*.vcf.gz")):
        rep=f.name.split(".")[3];out=stage/rep/"unaltered-source-check"
        p=subprocess.run(["java","-Xmx256m","-jar",str(jar),"manta","review-loci","--vcf",str(f),"--targets",str(root/"refs/truth-w0.bed"),"--out",str(out)],capture_output=True,text=True)
        report=p.stderr+p.stdout
        for m in out.glob("*"):
            if m.suffix in (".yaml",".log",".txt"):report+=m.read_text()
        assert p.returncode==2 and "columns" in report and "sites-only" in report and not (out/"candidates.vcf").exists(),(rep,p.returncode,report[-1200:])
        guards[rep]=dict(exit_code=p.returncode,sample_axis_diagnostic=True,partial_candidate_output=False)
    assert len(guards)==11 and len(jobs)==176
    product=dict(status="PASS",jar_sha256=a.sha256,profiles=len(jobs),totals=dict(totals),raw_sample_header_controls=guards,
      checked_fields=["id1","id2","svtype","chrom1","pos1","side1","chrom2","pos2","side2","filter1","filter2","pair_status","decision","target_count","ci1_low","ci1_high","ci2_low","ci2_high"],
      scope="All candidate records, all named endpoint matches, all adjudications and ranges checked independently over eleven technical replicates of one paired human tumor and normal cell line. Site-only projection preserves source VCF columns 1–8 verbatim; no FORMAT/sample assignments.",replicates=results)
    (root/a.receipt).write_text(json.dumps(product,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256")
    p.add_argument("--stage",default="package");p.add_argument("--receipt",default="REVIEW-PACKAGE.json");p.add_argument("--workers",type=int,default=4)
    main(p.parse_args())
