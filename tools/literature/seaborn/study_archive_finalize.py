"""Finalize aggregate private evidence after verifying exact cloud generations and restored input content."""
import argparse,gzip,hashlib,json,shutil,subprocess
from pathlib import Path
from study_references import check,sha

def finish(root,dest):
    refs=json.loads((root/"STUDY-REFERENCES.json").read_bytes());assert refs["status"]=="PASS"
    gw=next(i for i in refs["references"] if i["relative"]=="P072/GCST90275127.tsv.gz")
    assert all(i["complete_generation_readback"] for i in refs["references"])
    # Decode a fresh read of the exact remote generation before retiring any duplicate full GWAS file.
    with subprocess.Popen(["gcloud","storage","cat",gw["uri"]+"#"+gw["generation"]],stdout=subprocess.PIPE) as proc:
        with gzip.GzipFile(fileobj=proc.stdout,mode="rb") as z:
            digest=hashlib.file_digest(z,"sha256").hexdigest()
        assert proc.wait()==0 and digest==refs["source_GWAS_uncompressed"]["sha256"]
    manifest=dest/"PRIVATE-INVENTORY.json"
    saved=json.loads(manifest.read_bytes())
    assert all((dest/x["relative"]).is_file() and check(dest/x["relative"])==dict(bytes=x["bytes"],sha256=x["sha256"]) for x in saved)
    originals={i["relative"]:dict(bytes=i["bytes"],sha256=i["sha256"]) for i in refs["references"]}
    originals["P072/GCST90275127.tsv"]=refs["source_GWAS_uncompressed"]
    archive_names={i["relative"] for i in saved}
    verified=[(dest / rel,rel) for rel in sorted(archive_names.intersection(originals))]
    for path,rel in verified:
        assert dest in path.resolve().parents and not path.is_symlink() and check(path)==originals[rel]
    for path,rel in verified:path.unlink()
    records={x["relative"]:x for x in saved if x["relative"] not in originals}
    for rel in ["STUDY-SOURCES.json","STUDY-FIGURES.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","P250/milton-figures.json"]:
        dst=dest/rel;src=root/rel
        if not dst.exists() or sha(dst)!=sha(src):shutil.copyfile(src,dst);dst.chmod(0o600)
        records[rel]=dict(relative=rel,**check(src))
    recovery=dest/"PUBLIC-GENERATION-RECOVERY.json"
    recovery.write_text(json.dumps(dict(references=refs["references"],original_GWAS_uncompressed=refs["source_GWAS_uncompressed"]),indent=2)+"\n")
    recovery.chmod(0o600);records[recovery.name]=dict(relative=recovery.name,**check(recovery))
    inventory=sorted(records.values(),key=lambda x:x["relative"])
    assert all(check(dest/x["relative"])==dict(bytes=x["bytes"],sha256=x["sha256"]) for x in inventory)
    manifest.write_text(json.dumps(inventory,indent=2)+"\n");manifest.chmod(0o600)
    result=dict(status="PASS",files=len(inventory),bytes=sum(x["bytes"] for x in inventory),second_full_readback=True,
       private_bundle=dest.name,private_inventory_sha256=sha(manifest),private_restore="Use the named bundle under the authorized host's study-results/seaborn directory and verify PRIVATE-INVENTORY.json.",
       source_GWAS_generation=gw["generation"],expanded_source_GWAS_sha256=digest,expanded_GCS_generation_full_readback=True,
       full_public_GWAS_retained_only_in_verified_cloud_generation=True,
       scope="Study plots, derived numeric results, original figure documents and aggregate provenance remain in private research custody. Reusable public source inputs restore from their exact GCS generations.")
    (root/"STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("private_bundle",type=Path);a=p.parse_args();finish(a.root.resolve(),a.private_bundle.resolve())
