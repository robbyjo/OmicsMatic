"""Retain privately the observed ATC2 data, independent original fits and unique packaged scientific products."""
import json
import hashlib
import os
from pathlib import Path
import sys
import tarfile
from original_runtime import save,sha

def verify_archive(archive,inventory):
    with tarfile.open(archive) as ar:
        assert sorted(ar.getnames())==sorted(inventory)
        for m in ar:
            assert m.isfile()
            with ar.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inventory[m.name]
def main(r):
    c=json.loads((r/"ORIGINAL-COMPARISON.json").read_text())
    d=json.loads((r/"ORIGINAL-DIAGNOSTICS.json").read_text())
    assert c["status"]==d["status"]=="PASS" and c["jar_sha256"]==d["jar_sha256"]
    publication=json.loads((r/"ORIGINAL-PUBLICATION.json").read_text())
    assert publication["status"]=="PASS" and c["jar_sha256"]==publication["primary_scientific_jar_sha256"]
    numeric=json.loads((r/"ORIGINAL-NUMERICAL-RELEASE.json").read_text())
    assert numeric["status"]=="PASS" and c["final_full_jar_sha256"]==numeric["publication_jar_sha256"]
    files=[r/"input-counts.tsv",r/"data/count_mat_ATC2.rda",r/"data/df_allele_ATC2.rda"]
    files.extend((r/"inputs").glob("*.rds"))
    pairs=0
    for profile in c["profiles"]:
        case=profile["profile"]
        direct=r/("direct-"+case);pack=r/("qualified-full" if case=="full" else "packaged-"+case)
        for p in sorted(direct.iterdir()):
            if p.is_file() and p.name!="log.txt":
                files.append(p)
                other=pack/"original"/p.name
                if other.is_file() and sha(other)!=sha(p):
                    files.append(other);pairs+=1
        files.extend([pack/"fit-status.tsv",r/("graphs-"+case+".tsv")])
    diag=r/"diagnostics/real-tsv"
    files.extend([diag/"fit-status.tsv",diag/"original/clone_post_1.tsv",diag/"original/segs_consensus_1.tsv",
        diag/"original/joint_post_1.tsv",diag/"original/tree_final_1.rds",diag/"original/bulk_clones_final.tsv.gz"])
    native=r/"native-iteration1"
    if native.exists():
        listed=native/"RETAIN-FILES.json"
        for name in json.loads(listed.read_text()):
            p=(native/name).resolve()
            assert not Path(name).is_absolute() and ".." not in Path(name).parts and p.is_relative_to(native) and p.is_file()
            files.append(p)
        files.append(listed)
    for entry in publication["profiles"]:
        case=entry["profile"];current=r/("final-"+case)
        previous=r/("packaged-"+case) if case!="real-tsv" else diag
        files.extend([current/"fit-status.tsv",r/("final-graphs-"+case+".tsv")])
        for p in sorted((current/"original").iterdir()):
            if p.is_file() and p.name!="log.txt" and sha(p)!=sha(previous/"original"/p.name):files.append(p)
    files.extend([r/"bounds.tsv",r/"packaged-full/analysis-status.json",r/"packaged-full/WARNINGS.md",
        r/"packaged-full/failed-upstream.log",r/"qualified-full/WARNINGS.md"])
    for entry in numeric["profiles"]:
        case=entry["case"];current=r/("qualified-"+case);previous=r/("final-"+case)
        files.extend([current/"fit-status.tsv",r/("qualified-graphs-"+case+".tsv")])
        for p in sorted((current/"original").iterdir()):
            if p.is_file() and p.name!="log.txt" and sha(p)!=sha(previous/"original"/p.name):files.append(p)
    inventory={str(p.relative_to(r)):sha(p) for p in files}
    assert len(inventory)==len(files)
    dest=Path.home()/".local/share/omicsmatic/study-results/numbat/original-20261208"
    dest.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=dest/("atc2-"+numeric["publication_jar_sha256"][:16]+".tar")
    if not archive.exists():
        partial=archive.with_suffix(".partial")
        with tarfile.open(partial,"w") as ar:
            for p in files:ar.add(p,arcname=str(p.relative_to(r)),recursive=False)
        verify_archive(partial,inventory);partial.rename(archive)
    verify_archive(archive,inventory)
    ix=archive.with_suffix(".inventory.json")
    if ix.exists():assert json.loads(ix.read_text())==inventory
    else:save(ix,inventory)
    save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=c["jar_sha256"],warning_jar_sha256=publication["publication_jar_sha256"],publication_jar_sha256=numeric["publication_jar_sha256"],archive="$HOME/"+str(archive.relative_to(Path.home())),
        bytes=archive.stat().st_size,archive_sha256=sha(archive),inventory_sha256=sha(ix),fully_reread_members=len(inventory),
        differing_serialized_counterparts_retained=pairs,scope="Private ATC2 measured inputs, original complete and no-result fits, all distinct packaged scientific serializations and measured compressed-TSV sensitivity. Identical packaged products are reconstructible from their direct counterparts. The published reports contain aggregate counts."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
