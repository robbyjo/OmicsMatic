"""Retain measured hapROH data privately and verify all archived bytes before retiring staging."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile

def filehash(path):
    digest=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20), b""):digest.update(chunk)
    return digest.hexdigest()

def main(stage, archive_dir, final_digest):
    os.umask(0o077)
    stage=stage.resolve()
    run=stage/("native-"+final_digest[:12])
    final=json.loads((run/"METHOD-COMPARISON.json").read_bytes())
    original=json.loads((stage/"METHOD-COMPARISON.json").read_bytes())
    assert final["status"]==original["status"]=="PASS" and final["runner_sha256"]==final_digest
    assert final["runner_sha256"]!=original["runner_sha256"]
    # Preserve original and final scientific outputs; scratch environments and validation logs are disposable.
    selected=[stage/"all.tsv",stage/"vignette.tsv",stage/"oracle-summary.json",stage/"METHOD-COMPARISON.json",
              run/"METHOD-COMPARISON.json",stage/"native/source-wrapper/roh-classes-001.pdf"]
    selected+=list((stage/"oracle").glob("*.csv"))+list((stage/"oracle").glob("*.tsv"))
    selected+=list((stage/"direct").rglob("*.csv"))
    selected+=[p for p in run.rglob("*") if p.suffix in (".csv",".tsv",".pdf")]
    selected=sorted(set(selected))
    paths={p.relative_to(stage).as_posix():{"bytes":p.stat().st_size,"sha256":filehash(p)} for p in selected}
    ref=json.loads((stage/"METHOD-REFERENCES.json").read_bytes())
    archive_dir.mkdir(parents=True,exist_ok=True)
    archive=archive_dir/("lev-chl-"+final_digest[:16]+".tar.gz")
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=archive_dir,delete=False) as temp:
            provisional=Path(temp.name)
        try:
            with tarfile.open(provisional,"w:gz") as tar:
                for p in selected:tar.add(p,arcname=p.relative_to(stage).as_posix(),recursive=False)
            os.link(provisional,archive)
        finally:
            provisional.unlink(missing_ok=True)
    with tarfile.open(archive,"r:gz") as tar:
        assert len(tar.getmembers())==len(paths) and set(tar.getnames())==set(paths)
        for member in tar:
            obj=paths[member.name];assert member.isfile() and member.size==obj["bytes"]
            assert hashlib.sha256(tar.extractfile(member).read()).hexdigest()==obj["sha256"]
    index=archive.with_suffix(".members.json")
    report=json.dumps(paths,indent=2)+"\n"
    if index.exists(): assert index.read_text()==report
    else:
        with index.open("x") as f:f.write(report)
    receipt={"status":"PASS","archive":str(archive),"bytes":archive.stat().st_size,"archive_sha256":filehash(archive),
          "member_index":str(index),"member_index_sha256":filehash(index),"members":len(paths),"all_members_fully_read":True,
          "initial_jar_sha256":original["runner_sha256"],"final_jar_sha256":final_digest,
          "initial_plot_sha256":original["plotted_expectations"]["pdf_sha256"],"final_plot_sha256":final["plotted_expectations"]["pdf_sha256"],
          "reusable_public_vignette":{"uri":ref["uri"],"generation":ref["generation"],"sha256":ref["sha256"]},
          "restore":"Verify the archive SHA-256 and extract privately into a new directory. Check the SHA-256 and size of each extracted file against the separate member index. Restore the public source vignette using METHOD-REFERENCES.json."}
    (stage/"METHOD-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path);p.add_argument("archive_dir",type=Path);p.add_argument("final_jar_sha256")
    a=p.parse_args();main(a.stage,a.archive_dir,a.final_jar_sha256)
