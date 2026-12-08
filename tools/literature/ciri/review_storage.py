"""Keep immutable public documents and an independently hash-verified private scientific archive."""
import argparse,hashlib,json,os,subprocess,tarfile,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def pack(target,items):
    expected={k:sha(v) for k,v in sorted(items.items())}
    if not target.exists():
        with tempfile.NamedTemporaryFile(dir=target.parent,delete=False) as f:tmp=Path(f.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=3) as tar:
                for k,v in sorted(items.items()):tar.add(v,arcname=k,recursive=False)
            os.link(tmp,target)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(target,"r|gz") as tar:
        obs={m.name:hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest() for m in tar}
    assert obs==expected,"Retained scientific archive differs"
    return expected

def references(root):
    records=json.loads((root/"source-files.json").read_bytes())
    private={"13059_2015_690_MOESM15_ESM.csv","heart.csv.gz","cells-12-02578-s001.zip","heart-gene-counts.gz"}
    def pin(x):
        p=root/"refs"/x["name"];assert sha(p)==x["sha256"]
        uri="gs://fhs-data/joehanes/omicsmatic/references/ciri/published-evaluation/"+x["name"]
        ret=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
        if ret.returncode and not any(v in ret.stderr.lower() for v in ("412","precondition","conditionnotmet")):raise RuntimeError(ret.stderr)
        gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        assert gen.isdigit();qualified=uri+"#"+gen
        with subprocess.Popen(["gcloud","storage","cat",qualified],stdout=subprocess.PIPE) as r:
            assert hashlib.file_digest(r.stdout,"sha256").hexdigest()==x["sha256"] and r.wait()==0
        return dict(x,uri=uri,generation=gen,full_readback=True,restore=["gcloud","storage","cp",qualified,p.name])
    with ThreadPoolExecutor(max_workers=5) as pool:objects=list(pool.map(pin,[x for x in records if x["name"] not in private]))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=objects,public_scientific_inputs_retained_privately=[x for x in records if x["name"] in private]),indent=2)+"\n")

def archive(root,dest):
    os.umask(0o077);dest.mkdir(parents=True,exist_ok=True);items={}
    def add(path):
        if path.is_file():items[path.relative_to(root).as_posix()]=path
    for sub in ("data","gtfs","direct-matrix"):
        for path in (root/sub).rglob("*"):add(path)
    for sub in ("native-heart","native-matrix","final-science"):
        for path in (root/sub).glob("*/*"):
            if path.suffix in (".tsv",".csv"):add(path)
    for s in ("REVIEW-CARDIAC.json","REVIEW-PUBLISHED.json","REVIEW-REFERENCES.json","REVIEW-MATRIX.json","REVIEW-COHORT.json","REVIEW-HEART-PUBLISHED.json","source-files.json","refs/13059_2015_690_MOESM15_ESM.csv","refs/heart.csv.gz","refs/cells-12-02578-s001.zip","refs/heart-gene-counts.gz","REVIEW-FINAL.json"):
        p=root/s;assert p.is_file(),p;add(p)
    for pattern in ("review_*.py","review_*.R"):
        for path in root.glob(pattern):add(path)
    target=dest/"observational-ciri-qualification.tar.gz";members=pack(target,items)
    manifest=dict(archive_sha256=sha(target),members=members);(dest/"inventory.json").write_text(json.dumps(manifest,indent=2)+"\n")
    doc=dict(status="PASS",archive_sha256=manifest["archive_sha256"],archive_bytes=target.stat().st_size,archived_members=len(members),logical_bytes=sum(p.stat().st_size for p in items.values()),all_members_fully_reread=True,private_archive=str(target),restoration="Verify the private archive checksum, verify each member with inventory.json, and restore the original immutable reference objects in REVIEW-REFERENCES.json.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(doc,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("op",choices=["archive","references"]);a.add_argument("root",type=Path);a.add_argument("--destination",type=Path);p=a.parse_args()
    if p.op=="references":references(p.root.resolve())
    elif p.destination:archive(p.root.resolve(),p.destination.expanduser())
    else:a.error("archive requires --destination")
