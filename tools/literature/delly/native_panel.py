"""Extract matched-build public normal windows for HCC1954 DELLY validation."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import requests
from collections import Counter

BASE = "https://s3.amazonaws.com/1000genomes"
PED = "integrated_call_samples.20130502.ALL.ped"
PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
WINDOWS = [(10830000,11070000),(27850000,28190000),(40440000,40570000),
           (46640000,46765000),(46870000,46990000)]

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def download(url,path):
    if path.exists():
        return
    response = requests.get(url,timeout=90)
    response.raise_for_status()
    tmp=path.with_suffix(path.suffix+".part")
    tmp.write_bytes(response.content)
    tmp.replace(path)

def choose(root):
    public=root/"public"
    public.mkdir(exist_ok=True)
    for name in [PED,PANEL]:
        download(BASE+"/release/20130502/"+name,public/name)
    with (public/PED).open() as f:
        ped={r["Individual ID"]:r for r in csv.DictReader(f,delimiter="\t")}
    with (public/PANEL).open() as f:
        samples=sorted(csv.DictReader(f,delimiter="\t"),key=lambda x:x["sample"])
    families=set()
    selected=[]
    counts=Counter()
    for s in samples:
        name,group=s["sample"],s["super_pop"]
        if group not in ("AFR","AMR","EAS","EUR","SAS") or counts[group]>=4:continue
        fam=ped.get(name,{})
        if fam.get("Paternal ID")!="0" or fam.get("Maternal ID")!="0" or fam["Family ID"] in families:continue
        prefix=f"phase3/data/{name}/alignment/{name}.mapped."
        response=requests.get(BASE,params={"list-type":"2","prefix":prefix},timeout=45)
        response.raise_for_status()
        keys=[x.text for x in ET.fromstring(response.content).findall(".//{*}Key")]
        bam=sorted(k for k in keys if k.endswith(".bam") and ".low_coverage." in k and k+".bai" in keys)
        if not bam:continue
        selected.append(dict(sample=name,super_population=group,family=fam["Family ID"],url=f"{BASE}/{bam[0]}"))
        counts[group]+=1;families.add(fam["Family ID"])
        if len(selected)==20:break
    if len(selected)!=20:raise ValueError(dict(counts))
    return selected

def extract(row,root,reference_md5):
    name=row["sample"];out=root/"panel";out.mkdir(exist_ok=True)
    bam=out/(name+".bam"); meta=out/(name+".json")
    if meta.exists() and bam.is_file():
        record=json.loads(meta.read_bytes())
        if record["bam_sha256"]!=sha(bam):raise ValueError("Existing panel BAM changed")
        return record
    with requests.Session() as session:
        raw=session.head(row["url"],timeout=45);raw.raise_for_status()
        idx=out/(name+".source.bai")
        download(row["url"]+".bai",idx)
    sam=out/(name+".sam")
    source_regions=[f"21:{lo}-{hi}" for lo,hi in WINDOWS]
    with sam.open("wb") as stream:
        subprocess.run(["samtools","view","--no-PG","-h","-X",row["url"],str(idx),*source_regions],
                        stdout=stream,check=True,timeout=270)
    contig=None; kept=dropped=0;groups=set()
    local=out/(name+".chr21.sam")
    with sam.open() as lines, local.open("w") as target:
        for line in lines:
            fields=line.rstrip("\n").split("\t")
            if line.startswith("@"):
                if fields[0]=="@SQ":
                    tags=dict(val.split(":",1) for val in fields[1:])
                    if tags["SN"]!="21":continue
                    if tags.get("M5")!=reference_md5 or int(tags["LN"])!=48129895:
                        raise ValueError(f"{name}: reference MD5 or length mismatched")
                    contig=tags["M5"]
                    fields[fields.index("SN:21")]="SN:chr21"
                elif fields[0]=="@RG":
                    groups.add(dict(val.split(":",1) for val in fields[1:]).get("SM"))
            else:
                if fields[2]!="21" or fields[6] not in ("21","=","*"):
                    dropped+=1;continue
                fields[2]="chr21"
                if fields[6]=="21":fields[6]="chr21"
                kept+=1
            target.write("\t".join(fields)+"\n")
    if contig!=reference_md5 or groups!={name} or not kept:
        raise ValueError(f"Invalid alignment, sample identity, or reference in {name}")
    subprocess.run(["samtools","view","--no-PG","-b","-o",str(bam),str(local)],check=True)
    subprocess.run(["samtools","index",str(bam)],check=True)
    subprocess.run(["samtools","quickcheck","-v",str(bam)],check=True)
    result=dict(row,source_etag=raw.headers.get("ETag"),source_bytes=int(raw.headers["Content-Length"]),
                index_sha256=sha(idx),reference_md5=contig,reads_kept=kept,cross_contig_mates_removed=dropped,
                bam_sha256=sha(bam),bai_sha256=sha(Path(str(bam)+".bai")))
    meta.write_text(json.dumps(result,indent=2)+"\n")
    # Exact selected reads survive in indexed BAM. Text intermediates and remote indices can be fetched again.
    for p in [sam,local,idx]:p.unlink()
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("fasta",type=Path)
    args=p.parse_args();root=args.root
    ref=hashlib.md5()
    with args.fasta.open() as f:
        if f.readline().split()[0]!=">chr21":raise ValueError("Expected single chr21 FASTA")
        for line in f:
            if line.startswith(">"):raise ValueError("Expected single-contig FASTA")
            ref.update(line.strip().upper().encode())
    chosen=root/"normal-panel-selection.json"
    if not chosen.exists():chosen.write_text(json.dumps(choose(root),indent=2)+"\n")
    rows=json.loads(chosen.read_bytes())
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        records=list(pool.map(lambda r:extract(r,root,ref.hexdigest()),rows))
    (root/"normal-panel-samples.txt").write_text("".join(r["sample"]+"\n" for r in records))
    result={"selection":"First four lexicographic public low-coverage samples per superpopulation with both parents unlisted and distinct family IDs",
            "windows_chr21_grch37_1based":WINDOWS,"reference_fasta_sha256":sha(args.fasta),
            "public_sample_panel_sha256":sha(root/"public"/PANEL),"public_pedigree_sha256":sha(root/"public"/PED),
            "normal_alignments":records}
    (root/"normal-panel-provenance.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Eligible normal samples",len(records),"measured retained read windows",sum(r["reads_kept"] for r in records),flush=True)
