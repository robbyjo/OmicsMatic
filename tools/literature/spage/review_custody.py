"""Store and verify original method-paper metadata and the nonhuman benchmark results."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

def filehash(p):
    with p.open("rb") as inp:return hashlib.file_digest(inp,"sha256").hexdigest()

def reference(root):
    p=root/"paper.xml";digest=filehash(p);record=json.loads((root/"REVIEW-PUBLISHED.json").read_bytes())
    assert record["xml_sha256"]==digest
    uri="gs://fhs-data/joehanes/omicsmatic/references/spage/PMC7544237.xml"
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
    if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):raise ValueError(cp.stderr)
    gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip();assert gen.isdigit()
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as get:
        assert hashlib.file_digest(get.stdout,"sha256").hexdigest()==digest and get.wait()==0
    d=dict(status="PASS",objects=[dict(source=record["source"],uri=uri,generation=gen,bytes=p.stat().st_size,sha256=digest,
                                       full_readback=True,restore=["gcloud","storage","cp",uri+"#"+gen,"PMC7544237.xml"])],
           shared_data_archive=dict(receipt="ORIGINAL-REFERENCES.json",uri="gs://fhs-data/joehanes/omicsmatic/references/spage/SpaGE-Datasets.zip",
                                    generation="1796732726166170",bytes=1173368797,sha256="71489104a7d5b40347121d917cf8f85cef9610ab7e30560465795a97a49dbb50",
                                    publisher_md5="891426762915829766dfafd341bf13c3"))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(d,indent=2)+"\n")

def archive(root,dest):
    os.umask(0o077);dest.mkdir(exist_ok=True,parents=True)
    inputs=[p for d in ("panels","primary","compact") for p in (root/d).rglob("*") if p.is_file()]
    inputs.extend(root.glob("REVIEW-*.json"));inputs=[p for p in inputs if p.name not in {"REVIEW-RETENTION.json","REVIEW-CLEANUP.json"}]
    for d in ("package","package-qualified","paper-sized"):
        inputs.extend((root/d).rglob("*.tsv"));inputs.extend((root/d).rglob("WARNINGS.md"))
    named={p.relative_to(root).as_posix():filehash(p) for p in inputs}
    assert len(named)==len(inputs) and len(named)>50 and (root/"REVIEW-COMPARISON.json").is_file()
    a=dest/"mouse-spatial-benchmarks.tar.gz"
    if not a.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as tmp:tmp_path=Path(tmp.name)
        try:
            with tarfile.open(tmp_path,"w:gz",compresslevel=2) as t:
                for name in sorted(named):t.add(root/name,arcname=name,recursive=False)
            os.link(tmp_path,a)
        finally:tmp_path.unlink(missing_ok=True)
    with tarfile.open(a,"r|gz") as t:readback={m.name:hashlib.file_digest(t.extractfile(m),"sha256").hexdigest() for m in t}
    assert named==readback
    result=dict(status="PASS",jar_sha256=json.loads((root/("REVIEW-RELEASE.json" if (root/"REVIEW-RELEASE.json").is_file() else "REVIEW-COMPARISON.json")).read_bytes())["jar_sha256"],
                scope="Original and native mouse benchmark matrices, gene holdouts, measurements, predictions, scientific results and warnings.",
                archived_files=len(named),logical_bytes=sum(p.stat().st_size for p in inputs),archive_sha256=filehash(a),full_member_readback=True)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=result["archive_sha256"],members=named),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(result,indent=2)+"\n")
    print({k:v for k,v in result.items() if k!="scope"})

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["reference","archive"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path);a=p.parse_args()
    if a.mode=="reference":reference(a.root.resolve())
    elif a.destination:archive(a.root.resolve(),a.destination.expanduser())
    else:p.error("Specify --destination")
