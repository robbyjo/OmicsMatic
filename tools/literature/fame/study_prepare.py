"""Check P242/HS mouse panel provenance, write one-hot annotations and fixed Boost probes."""
import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
SOURCE="b595f6721505aa22f541d06131bc3cc7807989e6f16345d5bd6e8c48e4e99f0c"
EPOCH=946684800

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True);p.add_argument("--trace-exporter",type=Path,required=True)
    a=p.parse_args();st=a.stage.resolve()
    if sha(st/"archive.zip")!="09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36":raise ValueError("Study archive changed")
    with zipfile.ZipFile(st/"archive.zip") as z:raw=z.read("jdstamp-sme-supplementary-38d6b5d/FAME-cfdd03f.zip")
    if hashlib.sha256(raw).hexdigest()!=SOURCE:raise ValueError("Historical FAME source differs")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        prefix="FAME-cfdd03f/example/";source_identity={}
        for orig,f in [("small.bed","test.bed"),("small.bim","test.bim"),("small.fam","test.fam"),("h2_0.5.pheno","test_h2_0.5.pheno")]:
            data=z.read(prefix+orig)
            if (st/"fixture"/f).read_bytes()!=data:raise ValueError("Study SME and FAME examples differ")
            source_identity[orig]=hashlib.sha256(data).hexdigest()
        for file,out in [("single-bin/single.annot.small.txt","one.annot"),("multi-bin/multi-annot.txt","two.annot"),
                         ("single-bin/small.single.results","archive-single.results"),("multi-bin/small.multi.results","archive-multi.results")]:
            (st/"fixture"/out).write_bytes(z.read(prefix+file))
    mouse=st/"mouse";loci=[l.split() for l in (mouse/"mcv.bim").read_text().splitlines()]
    if len(loci)!=78 or any(r[0]!="19" for r in loci):raise ValueError("Measured chr19 panel differs")
    (mouse/"one.annot").write_text("1\n"*78);(mouse/"two.annot").write_text("1 0\n"*39+"0 1\n"*39)
    cases=[];panels={}
    for k,f,ph,key in [("simulation","test","test_h2_0.5.pheno","fid"),("mouse","mcv","mcv.pheno","fid-iid")]:
        folder=st/("fixture" if k=="simulation" else "mouse")
        bim=[l.split() for l in (folder/(f+".bim")).read_text().splitlines()]
        fam=[l.split() for l in (folder/(f+".fam")).read_text().splitlines()]
        focus=(folder/"focals.txt").read_text().splitlines();ix={r[1]:i+1 for i,r in enumerate(bim)};valid=[ix[r] for r in focus]
        ann={}
        for n in ["one","two"]:
            t=[[int(x) for x in l.split()] for l in (folder/(n+".annot")).read_text().splitlines()]
            if len(t)!=len(bim) or any(sum(x)!=1 or min(x)<0 or max(x)>1 for x in t):raise ValueError("Invalid 1-of-K partition")
            ann[n]=dict(sha256=sha(folder/(n+".annot")),counts=dict(Counter(v.index(1) for v in t)))
        vectors={}
        for epoch,n in [(EPOCH,100),(EPOCH+1,100)]+([(EPOCH,10)] if k=="simulation" else []):
            path=folder/("probes-"+str(epoch)+"-"+str(n)+".tsv")
            with path.open("x") as out:subprocess.run([a.trace_exporter,folder/(f+".fam"),str(epoch),str(n)],stdout=out,check=True)
            vectors[path.name]=sha(path)
        panels[k]=dict(prefix=f,phenotype=ph,sample_key=key,samples=len(fam),variants=len(bim),annotations=ann,focus_ids=focus,
                       vector_sha256=vectors,input_sha256={n:sha(folder/n) for n in [f+".bed",f+".bim",f+".fam",ph]})
        def add(j,an,b,epoch=EPOCH,draws=100,role="source-panel"):
            name=f"{k}-{an}-{b}-{j}-{draws}-{epoch}"
            cases.append(dict(name=name,panel=k,variant=bim[j-1][1],index=j,chromosome=bim[j-1][0],position=bim[j-1][3],
                              annotation=an,gxg_bin=b,random_vectors=draws,seed=epoch,jackknife_blocks=10,role=role))
        for j in range(1,len(bim)+1) if k=="simulation" else valid:add(j,"one",0)
        for j in valid:
            for b in (0,1):add(j,"two",b)
        add(valid[0],"one",0,EPOCH+1,role="fixed-seed sensitivity")
        if k=="simulation":
            add(10,"one",0,draws=10,role="archived example flags");add(10,"two",1,draws=10,role="archived example flags")
    assert len(cases)==154 and len({x["name"] for x in cases})==len(cases)
    receipt=dict(status="PASS",fame_archive_sha256=SOURCE,identical_study_example_files=source_identity,panels=panels,case_count=len(cases),cases=cases)
    with (st/"STUDY-PANELS.json").open("x",encoding="utf8") as out:json.dump(receipt,out,indent=2);out.write("\n")

if __name__=="__main__":main()
