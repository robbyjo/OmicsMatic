"""Restore the public GRCh37 reference, panel and 10-ng human cell-line mixtures used here."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

GIT="https://raw.githubusercontent.com/cclab-brca/NGTAS_pipeline/894b421474a98929c992605f36b441776529ec98/"
BEDS=("NGTAS_377amplicons_0based.bed","NGTAS_377amplicons_no_primers_0based.bed")
ANNOTATION="NGTAS_NA12878_10ng_fastq_annotation_file.txt"

def get(row):
    place,url,md5,size=row
    if not place.is_file():
        tmp=place.with_suffix(place.suffix+".partial")
        subprocess.run(["curl","--fail","--silent","--show-error","--location","--retry","4",url,"-o",str(tmp)],check=True)
        if tmp.stat().st_size!=size or hashfile(tmp,"md5")!=md5:
            raise ValueError("Incomplete input "+place.name)
        tmp.rename(place)
    if place.stat().st_size!=size or hashfile(place,"md5")!=md5: raise ValueError("Mismatched public input "+place.name)
    return {"name":place.name,"url":url,"bytes":size,"md5":md5,"sha256":hashfile(place,"sha256")}

def hashfile(p,alg):
    with p.open("rb") as stream:return hashlib.file_digest(stream,alg).hexdigest()

def panel(refs,out):
    sets=[]
    for n in BEDS:
        with (refs/n).open() as stream:
            records=[line.rstrip().split("\t") for line in stream if line.strip() and not line.startswith("#")]
        sets.append(records)
    with out.open("x") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["ID","Chromosome","AmpliconStart","AmpliconEnd","TargetStart","TargetEnd"])
        for a,b in zip(*sets,strict=True):
            assert a[0]==b[0] and a[3:]==b[3:] and int(a[1])<=int(b[1])<int(b[2])<=int(a[2])
            w.writerow([a[3],a[0],int(a[1])+1,a[2],int(b[1])+1,b[2]])
    assert len({r[3] for r in sets[0]})==len(sets[0])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--refs",required=True,type=Path)
    p.add_argument("--reads",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.refs.mkdir(parents=True,exist_ok=True);a.reads.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=False)
    for n in (*BEDS,"NGTAS_377amplicons_no_primers_0based_b37.intervals"):
        if not (a.refs/n).exists():subprocess.run(["curl","-fsSL","--retry","3",GIT+n,"-o",a.refs/n],check=True)
    panel(a.refs,a.out/"amplicons.tsv")
    with urllib.request.urlopen("https://api.figshare.com/v2/articles/7387370/versions/3") as stream:article=json.load(stream)
    names={f["name"]:f for f in article["files"]}
    def job(folder,n):
        x=names[n];return (folder/n,x["download_url"],x["computed_md5"],x["size"])
    annotation=get(job(a.refs,ANNOTATION))
    with (a.refs/ANNOTATION).open() as f: rows=[r for r in csv.DictReader(f,delimiter="\t") if r["perc_DNA"] in {"100","80","40","0"}]
    assert len(rows)==12
    jobs=[]
    for r in rows:
        for mate in (1,2):
            n=f"{r['Pool']}.{r['Barcode']}.{r['Run']}.s_{r['Lane']}.r_{mate}.fq.gz";jobs.append(job(a.reads,n))
    jobs.extend([(a.refs/"hs37d5.fa.gz","https://s3.amazonaws.com/1000genomes/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz","a07c7647c4f2e78977068e9a4a31af15",901788727),
                 (a.refs/"hs37d5.bwa_index.tgz","https://zenodo.org/api/records/8045374/files/hs37d5.bwa_index.tgz/content","72b5073ba6843a56e78a84999b09d30b",3484022191)])
    with ThreadPoolExecutor(max_workers=7) as pool: results=list(pool.map(get,jobs))
    (a.out/"input-lock.json").write_text(json.dumps([annotation,*results],indent=2)+"\n")
    print("Verified",len(results),"files;",len(rows),"libraries")

if __name__=="__main__":main()
