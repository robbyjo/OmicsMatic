"""Archive only the two measured WGBS count datasets' additional scientific products on the authorized host."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile


def digest(f):
    return hashlib.file_digest(f,"sha256").hexdigest()


def file_digest(path):
    with path.open("rb") as f:
        return digest(f)


def retain(root,products):
    paths=[]
    comparison=json.loads((root/"NATIVE-COMPARISON.json").read_bytes())
    assert comparison["status"]=="PASS"
    for chrom in ("chr1","chr21"):
        inp=root/"inputs"/chrom
        for ctx in ("Cg","Chg","Chh","mixed"):
            context={"Cg":"CpG","Chg":"CHG","Chh":"CHH","mixed":"mixed"}[ctx]
            direct=inp/("observed-"+context+".bedGraph")
            got=root/products/(chrom+"-"+context)/"merged.bedGraph"
            assert file_digest(got)==file_digest(direct)==comparison["merge_profiles"][chrom+"-"+context]["sha256"]
        paths.extend(inp/name for name in ("calls_mixed.bedGraph","observed-mixed.bedGraph","intervals.bed"))
    for label,stats in comparison["regional_profiles"].items():
        path=root/products/label/"regions.tsv"
        assert file_digest(path)==stats["region_results_sha256"]
        paths.append(path)
    members={str(p.relative_to(root)):file_digest(p) for p in paths}
    inventory_hash=hashlib.sha256(json.dumps(members,sort_keys=True).encode()).hexdigest()
    private=Path.home()/".local/share/omicsmatic/methyldackel/native"
    private.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=private/("human-wgbs-counts-"+inventory_hash[:16]+".tar.gz")
    if not archive.exists():
        with tarfile.open(archive,"x:gz") as out:
            for path in paths:out.add(path,str(path.relative_to(root)),recursive=False)
        archive.chmod(0o600)
    with tarfile.open(archive) as source:
        assert {m.name:digest(source.extractfile(m)) for m in source.getmembers()}==members
    result=dict(status="PASS",source_jar_sha256=comparison["jar_sha256"],private_archive=archive.name,
        files=len(paths),logical_bytes=sum(p.stat().st_size for p in paths),compressed_bytes=archive.stat().st_size,
        private_member_inventory_sha256=inventory_hash,archive_sha256=file_digest(archive),full_member_readback=True,
        scope="Original mixed-context calls, exact merged counts, interval definitions and independently verified regional summaries for the two measured WGBS controls. All six context-specific direct merges are covered by original runtime retention.")
    (root/"NATIVE-RETENTION.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("products");a=p.parse_args();retain(a.root,a.products)
