"""Requalify a new JAR against both source measurements and previously retained scientific tables."""
import argparse,json
from pathlib import Path
from study_qualify import qualify,digest

def compare(root,jar,sha,prior):
    expected=json.loads((prior/"BENCHMARK-COMPARISON.json").read_bytes())
    assert expected["jar_sha256"]!=sha
    prefix="qualified-final";receipt_file="BENCHMARK-FINAL.json"
    qualify(root,jar,sha,prefix,receipt_file)
    receipt=json.loads((root/receipt_file).read_bytes());runs=prior/"qualified";fresh=root/prefix
    tables=sorted(p.relative_to(runs) for p in runs.rglob("*.tsv"))
    assert len(tables)==15 and set(tables)==set(p.relative_to(fresh) for p in fresh.rglob("*.tsv"))
    records=[]
    for item in tables:
        assert digest(runs/item)==digest(fresh/item)
        records.append(dict(table=str(item),bytes=(fresh/item).stat().st_size,sha256=digest(fresh/item)))
    assert {k:v for k,v in expected.items() if k!="jar_sha256"}=={k:v for k,v in receipt.items() if k!="jar_sha256"}
    receipt["prior_package"]=dict(sha256=expected["jar_sha256"],byte_identical_scientific_tables=len(tables),independent_results_identical=True)
    (root/receipt_file).write_text(json.dumps(receipt,indent=2)+"\n")
    dest=prior.with_name(prior.name+"-final-qualification");dest.mkdir(mode=0o700)
    (dest/"BENCHMARK-COMPARISON.json").write_bytes((root/receipt_file).read_bytes())
    (dest/"TABLE-CHECKSUMS.json").write_text(json.dumps(records,indent=2)+"\n")
    for p in dest.iterdir():p.chmod(0o600)
    assert digest(dest/"BENCHMARK-COMPARISON.json")==digest(root/receipt_file)
    for record in json.loads((dest/"TABLE-CHECKSUMS.json").read_bytes()):
        assert digest(runs/record["table"])==record["sha256"] and digest(fresh/record["table"])==record["sha256"]
    old=json.loads((root/"STUDY-PRIVATE-RETENTION.json").read_bytes())
    assert digest(prior/"PRIVATE-INVENTORY.json")==old["private_inventory_sha256"]
    old["final_qualification"]=dict(bundle=dest.name,files=2,bytes=sum(p.stat().st_size for p in dest.iterdir()),table_checksums_sha256=digest(dest/"TABLE-CHECKSUMS.json"),
        comparison_sha256=digest(dest/"BENCHMARK-COMPARISON.json"),byte_identical_tables=len(records),
        recovery="Recover the numeric tables in the first bundle and check them against the second bundle's TABLE-CHECKSUMS.json.")
    (root/"STUDY-PRIVATE-RETENTION-FINAL.json").write_text(json.dumps(old,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");p.add_argument("prior_bundle",type=Path)
    a=p.parse_args();compare(a.root,a.jar,a.sha256,a.prior_bundle)
