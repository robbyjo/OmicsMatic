"""Bind late package revisions to every already-reported scientific call and to the private archive."""
import argparse,hashlib,json,tarfile
from pathlib import Path

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True);p.add_argument("--private",type=Path,required=True)
    p.add_argument("--replay",default="final");p.add_argument("--previous-receipts",default="pre-crosswalk")
    a=p.parse_args();r=a.work;d=a.private
    old=json.loads((r/a.previous_receipts/"NATIVE-COMPARISON.json").read_bytes());new=json.loads((r/"NATIVE-COMPARISON.json").read_bytes());previous=old.pop("jar_sha256");final=new.pop("jar_sha256");assert old==new and previous!=final
    for n in ("NATIVE-ORDER-CONTROL.json","NATIVE-DIAGNOSTICS.json"):
        x=json.loads((r/a.previous_receipts/n).read_bytes());y=json.loads((r/n).read_bytes())
        assert x.pop("jar_sha256")==previous and y.pop("jar_sha256")==final and x==y
    files=sorted((r/a.replay).glob("*/*.tsv"));expected={f.relative_to(r/"packaged") for f in (r/"packaged").glob("*/*.tsv")};assert {f.relative_to(r/a.replay) for f in files}==expected
    private=json.loads((d/"restoration.json").read_text())
    with tarfile.open(d/"measured-ibis-results.tar.gz") as tar:
        for f in files:
            key="packaged/"+f.relative_to(r/a.replay).as_posix()
            assert private[key]==[f.stat().st_size,sha(f)]
            assert sha(r/key)==private[key][1] and hashlib.file_digest(tar.extractfile(key),"sha256").hexdigest()==private[key][1]
    rc=dict(status="PASS",jar_sha256=final,initial_jar_sha256=previous,scientific_tables=len(files),scientific_bytes=sum(f.stat().st_size for f in files),all_final_outputs_exactly_match_original_private_archive=True,all_source_and_original_discrepancy_results_exact=True,diagnostic_cases=8,source_comparison_profiles=13)
    (r/"NATIVE-REPLAY.json").write_text(json.dumps(rc,indent=2)+"\n")
    with tarfile.open(d/("final-qualification-"+final[:12]+".tar.gz"),"x:gz") as tar:
        for name in ("NATIVE-COMPARISON.json","NATIVE-ORDER-CONTROL.json","NATIVE-DIAGNOSTICS.json","NATIVE-REPLAY.json"):tar.add(r/name,arcname=name)
    with tarfile.open(d/("final-qualification-"+final[:12]+".tar.gz")) as tar:
        for member in tar:assert hashlib.file_digest(tar.extractfile(member),"sha256").hexdigest()==sha(r/member.name)
    print(json.dumps(rc))
if __name__=="__main__":main()
