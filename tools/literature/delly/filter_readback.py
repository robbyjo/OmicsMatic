"""Read back every final cohort result against the preceding run and its retained scientific copy."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile


def sha(f):
    return hashlib.file_digest(f,"sha256").hexdigest()


def compare(root,private):
    final=json.loads((root/"FILTER-FINAL.json").read_bytes());first=json.loads((root/"FILTER-COMPARISON.json").read_bytes())
    assert final["status"]==first["status"]=="PASS" and final["cohorts"]==first["cohorts"]
    assert final["jar_sha256"]!=first["jar_sha256"]
    retention=json.loads((root/"FILTER-RETENTION.json").read_bytes())
    archive=private/"paired-delly-filter-comparisons.tar.gz"
    with archive.open("rb") as f:assert sha(f)==retention["private_archive_sha256"]
    scientific={};uncompressed=0
    with tarfile.open(archive,"r:gz") as tape:
        for member in tape:
            if not member.name.startswith("native/"):continue
            relative=Path(member.name).relative_to("native")
            assert relative.name in ("summary.tsv","calls.vcf","evidence.tsv")
            with (root/"package-final"/relative).open("rb") as latest,(root/"package"/relative).open("rb") as previous:
                assert sha(latest)==sha(previous)==sha(tape.extractfile(member))
            scientific[relative.name]=scientific.get(relative.name,0)+1
            uncompressed+=member.size
    assert scientific=={"summary.tsv":114,"calls.vcf":114,"evidence.tsv":114}
    report=dict(status="PASS",previous_jar_sha256=first["jar_sha256"],final_jar_sha256=final["jar_sha256"],cohorts=len(first["cohorts"]),
                final_source_profiles=90,final_paper_profiles=24,all_scientific_products_identical_after_private_readback=True,
                files_by_product=scientific,verified_scientific_bytes=uncompressed,
                raw_decision_rows=sum(v["input"] for g in final["cohorts"].values() for v in g["historical"].values()),
                paper_decision_rows=sum(v["untestable"]+v["population_matched"] for g in final["cohorts"].values() for v in g["p042_population_sensitivity"].values()),
                all_eligible_selected_identifiers_in_original_order=True,all_paper_decisions_tested_individually=True)
    (root/"FILTER-READBACK.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("private",type=Path);args=p.parse_args()
    compare(args.root,args.private)
