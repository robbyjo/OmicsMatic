"""Freeze public references or retain complete study calculations and their private inventory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

BASE = "gs://fhs-data/joehanes/omicsmatic/references/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649572.1/41588_2026_2733_MOESM"
SOURCES = {
    "s1.xlsx": (PMC+"4_ESM.xlsx","658b8a3273550084c6ec6684436b81b1ac1767964cdacbea492cce8283e32639"),
    "supp5.xlsx": (PMC+"5_ESM.xlsx","176c4abb0cf184a46bb7da0862bb283f409edca77802e6753ca55d69184cacdd"),
    "supp6.xlsx": (PMC+"6_ESM.xlsx","51a3b068a4a453079d189992a12da2158426ebb5d9ee8b0395ace1397871a339"),
    "s4.xlsx": (PMC+"7_ESM.xlsx","9688c124a6555873c1c88864368426c012d2bf16d2d4950fd2a5e06fb4fad162"),
    "study-code.zip": ("https://zenodo.org/api/records/21226934/files/DiseaseNeuroGenomics%2Fnps_ad-v1.zip/content",
                       "6af05c77720864a3e3a2782e652d839e8415c76da6bad359e21d35eef98f149a"),
    "1000G.panel": ("https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
                    "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858")
}
PANEL_URI = BASE + "bridgeprs/p076-study-v1/integrated_call_samples_v3.20130502.ALL.panel"
PANEL_GENERATION = "1796636993818905"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def freeze(work, name):
    url, expected = SOURCES[name]
    local = work/name
    if sha(local) != expected:
        raise ValueError("Original reference changed: "+name)
    pinned = name == "1000G.panel"
    uri = PANEL_URI if pinned else BASE+"caviar/p104-study-v1/"+name
    args = ["gcloud","storage","objects","describe",uri+("#"+PANEL_GENERATION if pinned else ""),"--format=json"]
    proc = subprocess.run(args,capture_output=True)
    if proc.returncode:
        if pinned or not any(s in proc.stderr.lower() for s in [b"not found",b"does not exist",b"404",b"matched"]):
            raise RuntimeError(proc.stderr.decode())
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),uri],check=True)
        proc = subprocess.run(args,capture_output=True,check=True)
    meta = json.loads(proc.stdout)
    generation = str(meta["generation"])
    if int(meta["size"]) != local.stat().st_size or not generation.isdigit() or (pinned and generation != PANEL_GENERATION):
        raise ValueError("Unexpected reference metadata")
    version = uri+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",version],stdout=subprocess.PIPE) as reader:
        got = hashlib.file_digest(reader.stdout,"sha256").hexdigest()
        if reader.wait() or got != expected:
            raise ValueError("Full generation readback did not match")
    return dict(name=name,source=url,uri=uri,generation=generation,bytes=local.stat().st_size,
                sha256=got,restore=["gcloud","storage","cp",version,name])


def retain(args):
    if not args.archive:
        raise ValueError("Supply a private archive")
    os.umask(0o077)
    args.archive.mkdir(parents=True,exist_ok=True,mode=0o700)
    refs = json.loads((args.work/"STUDY-REFERENCES.json").read_bytes())["references"]
    products = ["STUDY-TABLES.json","STUDY-NATIVE.json","synapse-tree.json","brain/input-audit.json"]
    for locus in ["EGFR","NGEF","RERE","SUPT3H"]:
        folder = args.work/"brain"/locus
        products.extend(str((folder/n).relative_to(args.work)) for n in ["1000G.region.vcf.gz","GTEx.aggregate.json","GTEx.anchor.json","axis.tsv","effects.tsv","ld.tsv","z.tsv"])
        if locus != "SUPT3H":
            products.extend(str((folder/"direct"/n).relative_to(args.work)) for n in ["caviar_set","caviar_post","caviar.log"])
        for mode in ["native","original"]:
            out = folder/"final"/mode
            if locus == "SUPT3H":
                products.append(str((out/"WARNINGS.md").relative_to(args.work)))
            else:
                products.extend(str(q.relative_to(args.work)) for q in sorted(out.glob("*.tsv")))
                if mode=="original":
                    products.extend(str((out/"original"/n).relative_to(args.work)) for n in ["caviar_set","caviar_post","caviar.log","caviar_hist"])
                if (out/"WARNINGS.md").exists():
                    products.append(str((out/"WARNINGS.md").relative_to(args.work)))
    records=[]
    for name in products:
        src, dest = args.work/name, args.archive/name
        dest.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
        if not dest.exists():
            with src.open("rb") as a, dest.open("xb") as b:
                shutil.copyfileobj(a,b)
        if sha(dest)!=sha(src):
            raise ValueError("Private scientific product differs")
        records.append(dict(name=name,bytes=dest.stat().st_size,sha256=sha(dest)))
    manifest=dict(archive=str(args.archive),references=refs,products=records)
    inventory=args.archive/"scientific-inventory.json"
    data=(json.dumps(manifest,indent=2)+"\n").encode()
    if not inventory.exists():
        with inventory.open("xb") as stream:
            stream.write(data)
    if inventory.read_bytes()!=data:
        raise ValueError("Private inventory changed")
    return dict(status="PASS", public_reference_generations=len(refs),public_reference_bytes=sum(r["bytes"] for r in refs),
        private_scientific_files=len(records), private_scientific_bytes=sum(r["bytes"] for r in records),
        complete_reference_readback=True, complete_private_readback=True,
        scope="P104 published summaries, public regional reference inputs, independent GTEx association aggregates, two CAVIAR implementations and original outputs.")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["references","private"])
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--archive",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.operation=="references":
        with ThreadPoolExecutor(max_workers=3) as pool:
            result=dict(status="PASS",complete_generation_readback=True,references=list(pool.map(lambda n:freeze(a.work,n),SOURCES)))
    else:
        result=retain(a)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
