"""Verify source assembly bounds, archive public reference index and privately retain measured outputs."""
import argparse
import base64
from pathlib import Path
import hashlib
import json
import os
import sqlite3
import subprocess
import tarfile
import tempfile
from collections import Counter
from urllib.parse import quote
import requests

from review_acquire import get_exact
from review_source import sha

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/expansionhunter/public-human-benchmark/"
INDEX="hg38/ref/hg38.fa.fai"

def source_metadata(root):
    inv=json.loads((root/"source-inventory.json").read_bytes())
    assert len(inv)==587 and all(len(r["sha256"])==64 and r["generation"].isdigit() and r["publisher_crc32c_base64"] for r in inv)
    return dict(status="PASS",source_objects=len(inv),source_bytes=sum(r["bytes"] for r in inv),all_crc32c_and_generations_verified=True,
        groups=dict(Counter(r["group"] for r in inv)),source_inventory_sha256=sha(root/"source-inventory.json"),
        data_sources=["gs://str-truth-set/hg38/tool_results/expansion_hunter/IlluminaExpansionHunter/","gs://str-truth-set/hg38/combined.results.variants.tsv.gz",
        "gs://str-truth-set-v2/tool_results/HG002/illumina/IlluminaEHv5/31x_coverage/"],
        scope="Original Illumina EHv5 outputs and investigators' matched numerical comparison tables. Positive and negative are two catalog panels for the same CHM1/CHM13 diploid mixture.")

def reference(root):
    meta=get_exact("str-truth-set",INDEX);r=requests.get(meta["mediaLink"],timeout=45);r.raise_for_status()
    f=root/"hg38.fa.fai";b=r.content;f.write_bytes(b)
    assert len(b)==int(meta["size"]) and base64.b64encode(hashlib.md5(b).digest()).decode()==meta["md5Hash"]
    lengths={s.split("\t")[0]:int(s.split("\t")[1]) for s in b.decode().splitlines()}
    db=sqlite3.connect("file:"+str(root/"source.sqlite")+"?mode=ro",uri=True)
    spans=Counter()
    for grp,raw in db.execute("select grp,fields from raw"):
        fields=json.loads(raw);c,s,e=fields[3:6]
        assert 0<=s<=e<=lengths[c];spans[grp]+=1
    db.close()
    uri=PREFIX+"GRCh38-str-truth-set.fa.fai"
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),uri],capture_output=True,text=True)
    if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):raise ValueError(cp.stderr)
    gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip();assert gen.isdigit()
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha(f) and proc.wait()==0
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",source_fai="gs://str-truth-set/"+INDEX,source_generation=meta["generation"],source_md5=meta["md5Hash"],rows_within_reference_bounds=dict(spans),
        reference=dict(uri=uri,generation=gen,bytes=len(b),sha256=sha(f),complete_readback=True,restore=["gcloud","storage","cp",uri+"#"+gen,f.name])),indent=2)+"\n")
    (root/"REVIEW-SOURCES.json").write_text(json.dumps(source_metadata(root),indent=2)+"\n")

def private(root,destination):
    os.umask(0o077);destination.mkdir(parents=True,exist_ok=True)
    inventory=json.loads((root/"source-inventory.json").read_bytes())
    keep=[root/r["path"] for r in inventory];keep+=list(root.glob("*.list"))+list((root/"paired").glob("genotypes.*"))
    keep+=list((root/"package").glob("*/repeats.tsv"))+list((root/"package").glob("*/histograms.tsv"))+list((root/"package").glob("*/small-variants.tsv"))+list((root/"package").glob("*/summary.tsv"))
    keep+=list(root.glob("REVIEW-*.json"))+[root/"source-inventory.json"]
    keep=sorted(set(p for p in keep if p.name!="REVIEW-RETENTION.json"))
    assert len(inventory)==587 and (root/"REVIEW-PACKAGE.json") in keep
    hashes={p.relative_to(root).as_posix():sha(p) for p in keep}
    archive=destination/"source-data-and-genotype-reviews.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=destination,delete=False) as fp:temp=Path(fp.name)
        try:
            with tarfile.open(temp,"w:gz",compresslevel=1) as f:
                for p in keep:f.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(temp,archive)
        finally:temp.unlink(missing_ok=True)
    actual={}
    with tarfile.open(archive,"r|gz") as stream:
        for member in stream:
            assert member.isfile() and member.name not in actual
            with stream.extractfile(member) as f:actual[member.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert actual==hashes
    (destination/"inventory.json").write_text(json.dumps(dict(members=hashes,archive_sha256=sha(archive)),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(dict(status="PASS",archive_sha256=sha(archive),scientific_files=len(hashes),logical_bytes=sum(p.stat().st_size for p in keep),archive_bytes=archive.stat().st_size,all_members_fully_reread=True,
        scope="Private original benchmark files, study tables, matched source JSON/VCF, native scientific matrices, source manifest and aggregate measurements."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["reference","private"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path)
    a=p.parse_args()
    if a.action=="reference":reference(a.root.resolve())
    elif a.destination:private(a.root.resolve(),a.destination.expanduser())
    else:p.error("private requires --destination")
