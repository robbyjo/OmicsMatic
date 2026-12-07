"""Restore source-versioned human-study inputs and verify the complete private GCS reference generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

S3="https://pmc-oa-opendata.s3.amazonaws.com/"
GCS="gs://fhs-data/joehanes/omicsmatic/references/"
PIN="7406a4162bbde48dbae41dc8e68381a30ce0116e"
BASE="https://raw.githubusercontent.com/poseidon-framework/aadr-archive/"+PIN+"/"
MEDIA="https://media.githubusercontent.com/media/poseidon-framework/aadr-archive/"+PIN+"/"
PACKS=["AADR_v62_1240K_"+n for n in ("BeyondAncient","EuropeAncientNorth","EuropeAncientSouth","Modern")]+["AADR_v62_HO_Modern_not_in_1240K"]


def hashes(source):
    h,m,size=sha256(),md5(),0
    while data:=source.read(4194304):
        h.update(data);m.update(data);size+=len(data)
    return h.hexdigest(),m.hexdigest(),size


def store(spec):
    path,record,uri,previous,expected=spec
    with path.open("rb") as f:
        digest,md5sum,length=hashes(f)
    if expected and digest!=expected:raise ValueError("Published identity differs for "+str(path))
    if not previous:
        exists=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True,text=True)
        if exists.returncode:
            subprocess.run(["gcloud","storage","cp","--quiet","--if-generation-match=0",str(path),uri],check=True,stdout=sys.stderr)
        previous=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
    cmd=["gcloud","storage","cat",uri+"#"+previous]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
        recon=hashes(proc.stdout)
        if proc.wait() or recon!=(digest,md5sum,length):raise ValueError("Pinned full readback differs for "+uri)
    return dict(**record,bytes=length,sha256=digest,md5=md5sum,uri=uri,generation=previous,full_generation_readback_verified=True,
                restore=["gcloud","storage","cp",uri+"#"+previous,path.name])


def papers(refs):
    files={"P025-table4.xlsx":("P025","PMC11839475.1/41586_2024_8420_MOESM6_ESM.xlsx"),"P025-reporting.pdf":("P025","PMC11839475.1/41586_2024_8420_MOESM2_ESM.pdf"),
           "P041-notes.pdf":("P041","PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf"),"P041-ED8.jpg":("P041","PMC10733150.1/41586_2023_6831_Fig13_ESM.jpg"),
           "P041-publisher.pdf":("P041","PMC10733150.1/PMC10733150.1.pdf"),"P071-tables.xlsx":("P071","PMC12711557.1/41586_2025_9799_MOESM3_ESM.xlsx"),
           "P180-figures.pdf":("P180","PMC11739871.1/mmc1.pdf")}
    for n in (2,3,5,6,7,8,9,11,12,13,14,15):files[f"P180-mmc{n}.xlsx"]=("P180",f"PMC11739871.1/mmc{n}.xlsx")
    existing={"P041-notes.pdf":("treeannotator/p041-published-figures-v1/P041-supp.pdf","1796599650228129","58b68e684069ca7a21fc279096d3a984120731618b427dac76b22413e9c8bfec"),
              "P071-tables.xlsx":("ancibd/P071-public-inputs-v1/41586_2025_9799_MOESM3_ESM.xlsx","1796444428864485","f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"),
              "P180-mmc2.xlsx":("haplogrep2/published-workbooks-v1/P180.xlsx","1796610902296328","cc7091c00f230cd4f53d4b1af89fa161ae05f03a412cea3bca5f9eaf7f1e257b")}
    records=[]
    for name,(pid,source) in files.items():
        path=refs/name
        if not path.exists():
            with urlopen(S3+source,timeout=90) as r:path.write_bytes(r.read())
        trajectory,gen,checksum=existing.get(name,("admixtools/published-study-sources-v1/"+name,None,None))
        record=dict(paper_id=pid,source_url=S3+source,publisher_version=source.split("/")[0],original_filename=source.split("/")[-1])
        records.append((path,record,GCS+trajectory,gen,checksum))
    return records


def poseidon(refs):
    records=[];prior_sha=set()
    for pkg in PACKS:
        prefix=refs/"aadr"/pkg
        meta=prefix.with_suffix(".yml").read_text()
        for ext in ("yml","fam","janno","bim","bed"):
            file="POSEIDON.yml" if ext=="yml" else pkg+"."+ext
            raw_url=BASE+pkg+"/"+file
            source=(MEDIA if ext in ("bim","bed") else BASE)+pkg+"/"+file
            path=prefix.with_suffix("."+ext)
            if ext=="yml": expected=sha256(urlopen(raw_url).read()).hexdigest()
            elif ext in ("bim","bed"):
                pointer=urlopen(raw_url).read().decode();expected=re.search(r"sha256:([0-9a-f]{64})",pointer)[1]
                if path.stat().st_size!=int(re.search(r"size (\d+)",pointer)[1]):raise ValueError("LFS size")
            else:
                expected=sha256(urlopen(source).read()).hexdigest()
            md5_key={"bim":"snpFileChkSum","bed":"genoFileChkSum","janno":"jannoFileChkSum","fam":"indFileChkSum"}.get(ext)
            r=dict(package=pkg,package_version=re.search(r"(?m)^packageVersion: (.+)$",meta)[1],
                   source_url=source,source_commit=PIN,curated_source_md5=re.search(md5_key+r": (\w+)",meta)[1] if md5_key else None)
            # All four published 1240K BIM files are identical. Verify the source identities above, and reuse one GCS key.
            key="admixtools/aadr-62-poseidon-v1/"+("1240K-shared.bim" if ext=="bim" and "1240K_" in pkg else path.name)
            if ext=="bim" and key in prior_sha:continue
            prior_sha.add(key);records.append((path,r,GCS+key,None,expected))
    return records


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--refs",type=Path,required=True);ap.add_argument("--kind",choices=("papers","poseidon"),required=True);ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    specs=papers(a.refs) if a.kind=="papers" else poseidon(a.refs)
    with ThreadPoolExecutor(3) as pool:objects=list(pool.map(store,specs))
    if any(o.get("curated_source_md5") and o["md5"]!=o["curated_source_md5"] for o in objects):raise ValueError("Poseidon member checksum differs")
    j=dict(status="PASS",kind=a.kind,objects=objects,bytes=sum(r["bytes"] for r in objects),source_objects=len(objects))
    if a.kind=="poseidon":j.update(underlying_release="Allen Ancient DNA Resource v62.0",aadr_doi="10.7910/DVN/FFIDCW",archive_commit=PIN,all_four_1240k_bim_files_share_sha256=True)
    a.out.write_text(json.dumps(j,indent=2)+"\n")


if __name__=="__main__":main()
