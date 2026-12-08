"""Pin reusable GWAS releases and privately retain the independent scientific fits with full restoration checks."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

def checksum(p):
    with p.open("rb") as r:
        return hashlib.file_digest(r,"sha256").hexdigest()

def pin(task):
    path,entry,dest=task
    sha=checksum(path)
    assert sha==entry["sha256"]
    c=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),dest],capture_output=True,text=True)
    if c.returncode and not any(s in c.stderr.lower() for s in ["412","precondition","conditionnotmet"]):
        raise RuntimeError(c.stderr)
    g=subprocess.check_output(["gcloud","storage","objects","describe",dest,"--format=value(generation)"],text=True).strip()
    assert g.isdigit()
    pinned=dest+"#"+g
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha and proc.wait()==0
    return dict(**entry,uri=dest,generation=g,full_readback=True,restore=["gcloud","storage","cp",pinned,path.name])

def refs(root):
    data=root/"refs"
    inventory=json.loads((data/"source-inventory.json").read_bytes());tasks=[]
    for obj in inventory:
        if obj.get("license")=="CC BY 4.0":
            tasks.append((data/obj["file"],obj,"gs://fhs-data/joehanes/omicsmatic/references/lcv/morrison-3351659/"+obj["file"]))
    assert len(tasks)==4
    p=data/"published-LDL-CAD-merged.RDS"
    h=hashlib.sha1(b"blob "+str(p.stat().st_size).encode()+b"\0"+p.read_bytes()).hexdigest()
    assert h=="6c91606be3c26ba49e969366f080cffa2d96fbbe"
    obj=dict(file=p.name,sha256=checksum(p),bytes=p.stat().st_size,git_blob=h,
             url="https://github.com/jean997/cause/blob/6257e6c66e6c1518c8750d1e4d2b4d6e42644fa5/example_data/LDL_CAD_merged.RDS",
             source_terms="The authors' analysis links this matched RDS as an alternative to manual preparation. Their analysis site states CC BY-SA 4.0.",
             source_terms_url="https://jean997.github.io/cause/license.html")
    tasks.append((p,obj,"gs://fhs-data/joehanes/omicsmatic/references/lcv/morrison-published/"+p.name))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(pin,tasks))
    record=dict(status="PASS",objects=records,shared_ld_reference="ORIGINAL-REFERENCES.json",
                publication_tables=[dict(file=x["file"],url=x["url"],sha256=x["sha256"]) for x in inventory if not x.get("license")])
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(record,indent=2)+"\n")

def retain(root,dest):
    os.umask(0o077);dest.mkdir(parents=True,exist_ok=True)
    files=[]
    for directory in ["prepared","original","intake","intake-quoted","qualified","final"]:
        files.extend(p for p in (root/directory).rglob("*") if p.is_file() and p.suffix!=".log")
    files.extend(root/"publication"/name for name in ["article","morrison.xml","morrison_lcv.R","format_data.R","merge_data.R","R_gwas_format.R","R_gwas_merge.R","pipeline_code_config.yaml","pipeline_code_gwas_pairs.csv"])
    files.extend(p for p in (root/"refs").glob("*") if p.suffix in (".pdf",".xlsx",".json"))
    files.extend(root.glob("REVIEW-*.json"));files=[p for p in files if p.name!="REVIEW-RETENTION.json"]
    names={p.relative_to(root).as_posix():checksum(p) for p in files}
    assert len(names)==len(files) and set(["qualified/harmonize-raw/manifest.yaml","REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json"]).issubset(names)
    archive=dest/"lipid-coronary-validation.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as fp: tmp=Path(fp.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=2) as t:
                for name in sorted(names):t.add(root/name,arcname=name,recursive=False)
            os.link(tmp,archive)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(archive,"r|gz") as t:
        check={m.name:hashlib.file_digest(t.extractfile(m),"sha256").hexdigest() for m in t}
    assert check==names
    h=checksum(archive)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=h,members=names),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(dict(status="PASS",full_member_readback=True,archive_sha256=h,
            archived_files=len(names),archive_bytes=archive.stat().st_size,logical_bytes=sum(p.stat().st_size for p in files),
            scope="Private scientific fits, cohorts, both intake forms, observed historical diagnostic, independent table audits and validation"),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["references","archive"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path)
    args=p.parse_args()
    if args.operation=="references":refs(args.root.resolve())
    elif args.destination:retain(args.root.resolve(),args.destination.expanduser())
    else:p.error("archive requires --destination")
