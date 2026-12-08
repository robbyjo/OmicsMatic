"""Preserve and read back mouse-only model outputs separately from human study data."""
import json
from pathlib import Path
import sys
import tarfile
from original_retain import verify
from original_runtime import save,sha

def main(r):
    gate=json.loads((r/"ORIGINAL-MOUSE.json").read_text());assert gate["status"]=="PASS"
    m=r/"mouse";files=[m/"Spleen_facs_annotation.csv"]
    for scale in ("counts","proportions"):
        files.extend([m/(scale+".tsv"),m/("comparison-"+scale+".tsv"),m/("native-"+scale)/"tests.tsv"])
        d=m/("direct-"+scale);p=m/("packaged-"+scale)
        files.extend([d/"test.rds",d/"source-test.tsv"]);files.extend(d.rglob("*.csv"))
        files.extend(p.glob("*.tsv"));files.extend([p/"posterior-draws.tsv.gz",p/"WARNINGS.md"])
        files.extend((p/"original").rglob("*.csv"));files.extend((p/"original"/f) for f in ["fit.rds","restore.R","stan-files.tsv"])
    inv={str(p.relative_to(m)):sha(p) for p in sorted(set(files))}
    dest=Path.home()/".local/share/omicsmatic/sccomp/tabula-muris"
    dest.mkdir(parents=True,exist_ok=True,mode=0o700)
    target=dest/("mouse-spleen-"+gate["jar_sha256"][:16]+".tar.gz")
    index=target.with_name(target.name+".inventory.json")
    if not target.exists():
        with tarfile.open(target,"x:gz",compresslevel=2) as ar:
            for name in inv:ar.add(m/name,arcname=name,recursive=False)
        save(index,inv)
    assert inv==json.loads(index.read_text());verify(target,inv)
    save(r/"ORIGINAL-MOUSE-RETENTION.json",dict(status="PASS",taxon=gate["taxon"],jar_sha256=gate["jar_sha256"],
         archive="$HOME/"+str(target.relative_to(Path.home())),archive_sha256=sha(target),inventory_sha256=sha(index),
         fully_reread_members=len(inv),archive_bytes=target.stat().st_size,reference_generation=gate["reference"]["generation"]))
if __name__=="__main__":main(Path(sys.argv[1]))
