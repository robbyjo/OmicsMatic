"""Privately retain and reread actual mouse observations, learned parameters and predictions."""
import hashlib
import json
from pathlib import Path
import sys
import tarfile
from original_qualify import PROFILES
from original_references import save,sha

def verify(bundle,inventory):
    with tarfile.open(bundle,"r:gz") as archive:
        assert set(archive.getnames())==set(inventory)
        for member in archive:
            assert member.isfile()
            assert hashlib.file_digest(archive.extractfile(member),"sha256").hexdigest()==inventory[member.name]

def main(d):
    qual=d/"qualification"
    result=json.loads((qual/"ORIGINAL-COMPARISON.json").read_text())
    assert result["status"]=="PASS" and set(result["profiles"])==set(PROFILES)
    hold=Path.home()/".local/share/omicsmatic/popv/mouse-annotation"
    hold.mkdir(mode=0o700,parents=True,exist_ok=True)
    paths=set(d/key for key in ("cells.tsv","mouse-reference.h5ad","mouse-query.h5ad","mouse-query-truth.tsv"))
    for name in PROFILES:
        direct=d/("direct-"+name)
        paths.update(direct.glob("*.tsv"))
        # The final qualification's posterior labels, probabilities and method membership
        # are retained. Preserve learned original parameters from the direct source run.
        paths.update(p for p in (direct/"models").rglob("*") if p.is_file())
        paths.update((qual/name)/key for key in ("predictions.tsv","query-status.tsv","methods.tsv","runtime.tsv"))
    paths.add(d/"diagnostics/filtered-query/query-status.tsv")
    paths.update([qual/"ORIGINAL-COMPARISON.json",d/"diagnostics/ORIGINAL-DIAGNOSTICS.json",
                  d/"ORIGINAL-REFERENCES.json",d/"ORIGINAL-RUNTIME.json"])
    inventory={str(p.relative_to(d)):sha(p) for p in sorted(paths)}
    arc=hold/("zeisel-"+result["jar_sha256"][:16]+".tar.gz")
    if not arc.exists():
        with tarfile.open(arc,"x:gz",compresslevel=3,dereference=True) as t:
            for name in inventory:t.add(d/name,arcname=name,recursive=False)
    verify(arc,inventory)
    adjacent=arc.with_name(arc.name+".inventory.json")
    if adjacent.exists():
        assert json.loads(adjacent.read_text())==inventory
    else:save(adjacent,inventory)
    save(d/"ORIGINAL-RETENTION.json",dict(status="PASS",scope="Mouse-only scientific results",jar_sha256=result["jar_sha256"],
        private_archive="$HOME/.local/share/omicsmatic/popv/mouse-annotation/"+arc.name,
        bytes=arc.stat().st_size,sha256=sha(arc),inventory_sha256=sha(adjacent),members=len(inventory),
        all_scientific_members_reread=True,reference_index="ORIGINAL-REFERENCES.json",
        runtime="$HOME/.local/opt/omicsmatic/popv/0.2.2"))
if __name__=="__main__":main(Path(sys.argv[1]))
