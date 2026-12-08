"""Compare the independent 5 Mb paired-end-only sensitivity with the packaged caller."""
import argparse
import csv
import json
from pathlib import Path
from original_benchmark import run,sha
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("jar",type=Path);a.add_argument("sha");o=a.parse_args()
    assert sha(o.jar)==o.sha
    r=o.root.resolve();ex=r/"extended";rows=[]
    for typ in ["DEL","DUP","INV"]:
        src=ex/(typ+".log")
        assert "No structural variants found!" in src.read_text() and "Done." in src.read_text() and not (ex/(typ+".bcf")).exists()
        dest=ex/("packaged-"+typ)
        if not dest.exists():run(["java","-jar",o.jar,"delly","original-call","--bams",ex/"human/bams.tsv","--reference",r/"references/chr21.fa","--min-mapq","15","--no-indels","true","--type",typ,"--out",dest],ex/(typ+".terminal.log"))
        result=next(csv.DictReader((dest/"summary.tsv").open(),delimiter="\t"));assert result["records"]=="0" and result["source_bcf_emitted"]=="false"
        assert "DELLY found zero" in (dest/"WARNINGS.md").read_text()
        rows.append(dict(type=typ,original_records=0,packaged_records=0,original_file_emitted=False,packaged_file_emitted=False,warning=True))
    metadata=json.loads((ex/"input-summary.json").read_text())
    report=dict(status="PASS",jar_sha256=o.sha,window=metadata["window"],samples=metadata["samples"],covered_bp=5000000,settings={"minimum_read_mapping_quality":15,"disable_small_indels":True},profiles=rows)
    (r/"ORIGINAL-EXTENDED.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
