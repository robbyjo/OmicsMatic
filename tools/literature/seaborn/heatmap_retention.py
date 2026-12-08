"""Archive measured scientific source tables, plot data and figures privately with full per-file readback."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def retain(work,comparison):
    receipt=json.loads((comparison/"comparison.json").read_text())
    assert receipt["status"]=="PASS" and len(receipt["profiles"])==23
    measured=[case for case in receipt["profiles"] if not case.startswith("tied-") and case!="masked"]
    files=set()
    for case in measured:
        for name in ("matrix.tsv","heatmap.png","row-linkage.tsv","col-linkage.tsv"):
            files.update([work/"original"/case/name, comparison/case/name])
        for axis in ("row","col"):
            files.update([work/"original"/case/(axis+"-order.json"),comparison/case/(axis+"-order.tsv")])
    for name in ("s8.tsv","group-means.tsv","statistics.tsv","proteomics.tsv","proteomics100.tsv","source25.tsv"):
        files.add(work/"inputs"/name)
    names={str(p.relative_to(work)):p for p in sorted(files)}
    digests={name:sha(p) for name,p in names.items()}
    vault=Path.home()/".local/share/omicsmatic/seaborn/heatmaps"
    vault.mkdir(mode=0o700,parents=True,exist_ok=True)
    final=vault/("study-plots-"+receipt["jar_sha256"][:16]+".tar.gz")
    if not final.exists():
        stage=vault/(final.name+"."+str(os.getpid())+".partial")
        try:
            with tarfile.open(stage,"x:gz",compresslevel=6) as tar:
                for name,p in names.items():
                    tar.add(p,arcname=name,recursive=False)
            stage.chmod(0o600)
            os.link(stage,final)
        finally:
            stage.unlink(missing_ok=True)
    with tarfile.open(final,"r:gz") as tar:
        assert tar.getnames()==list(names)
        for member in tar:
            with tar.extractfile(member) as src:
                assert hashlib.file_digest(src,"sha256").hexdigest()==digests[member.name]
    inventory=final.with_suffix(".members.json")
    if not inventory.exists():
        with inventory.open("x") as f: json.dump(digests,f,indent=2)
        inventory.chmod(0o600)
    assert json.loads(inventory.read_text())==digests
    aggregate=dict(status="PASS",jar_sha256=receipt["jar_sha256"],measured_profiles=len(measured),
                   private_files=len(names),uncompressed_bytes=sum(p.stat().st_size for p in names.values()),
                   compressed_bytes=final.stat().st_size,archive_sha256=sha(final),full_member_readback=True)
    (work/"HEATMAP-RETENTION.json").write_text(json.dumps(aggregate,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--comparison-dir",type=Path,required=True)
    a=p.parse_args()
    retain(a.work.resolve(),a.comparison_dir.resolve())
