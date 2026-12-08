"""Full readback of versioned reusable mouse references and numerical comparisons."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile


def filehash(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def reference(root):
    inputs=json.loads((root/"source-inventory.json").read_text())
    def keep(pair):
        name,meta=pair
        path=root/"refs"/name
        assert filehash(path)==meta["sha256"]
        uri="gs://fhs-data/joehanes/omicsmatic/references/popv/tabula-muris-senis/"+name
        up=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],capture_output=True,text=True)
        if up.returncode and not any(k in up.stderr.lower() for k in ("412","conditionnotmet","precondition")):raise ValueError(up.stderr)
        gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        assert gen.isdigit()
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL) as p:
            assert hashlib.file_digest(p.stdout,"sha256").hexdigest()==meta["sha256"] and p.wait()==0
        return dict(filename=name,uri=uri,generation=gen,restore=["gcloud","storage","cp",uri+"#"+gen,name],full_readback=True,**meta)
    assets=sorted((n,m) for n,m in inputs.items() if n.split("/")[0] in ("Lung","Spleen","Bone_Marrow"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool: refs=list(pool.map(keep,assets))
    assert len(refs)==15
    record=dict(status="PASS",taxon="Mus musculus",objects=refs,source_software={k:v for k,v in inputs.items() if k not in dict(assets)},
                scope="Three CC-BY-4.0 mouse hubs, each with original query predictions, reference AnnData, metadata, release notes and scoring tables. Original popV ontology GCS custody accompanies the original runtime. Public wheel URLs and checksums restore the isolated source evaluator.")
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(record,indent=2)+"\n")


def archive(root,destination):
    os.umask(0o077);destination.mkdir(parents=True,exist_ok=True)
    files=[root/name for name in ("labels.tsv","oracle.tsv.gz","source-inventory.json","source-summary.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json")]
    if (root/"REVIEW-PILOT.json").exists():
        files.append(root/"REVIEW-PILOT.json")
        for early in (root/"pilot").glob("*/*.tsv"):
            final=root/"packaged"/early.relative_to(root/"pilot")
            assert filehash(early)==filehash(final)
    files.extend(sorted((root/"work").glob("*/predictions-and-truth.tsv")))
    files.extend(sorted((root/"packaged").glob("**/*.tsv")))
    assert all(p.is_file() for p in files)
    expected={p.relative_to(root).as_posix():filehash(p) for p in files};assert len(expected)==len(files)
    archive=destination/"tabula-muris-ontology-review.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=destination,delete=False) as t:tmp=Path(t.name)
        try:
            with tarfile.open(tmp,"w:gz") as w:
                for p in files:w.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(tmp,archive)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(archive,"r|gz") as reader:
        actual={m.name:hashlib.file_digest(reader.extractfile(m),"sha256").hexdigest() for m in reader}
    assert expected==actual
    (destination/"inventory.json").write_text(json.dumps(dict(archive_sha256=filehash(archive),members=expected),indent=2)+"\n")
    record=dict(status="PASS",archive_sha256=filehash(archive),files=len(files),logical_bytes=sum(p.stat().st_size for p in files),
                archive_bytes=archive.stat().st_size,all_members_fully_reread=True,scope="Nonhuman deposited-model cell labels and predictions, unmodified original accuracy results and independently verified package output.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["reference","archive"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path);a=p.parse_args()
    if a.mode=="reference":reference(a.root.resolve())
    elif a.destination:archive(a.root.resolve(),a.destination.expanduser())
    else:p.error("archive needs --destination")
