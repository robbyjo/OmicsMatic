"""Compare P008 donor consensus regions from historical preprocessing to the public Java command."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576), b""): h.update(block)
    return h.hexdigest()


def compare(args):
    source, run = args.study.resolve(), args.out.resolve()
    preparation=json.loads((source/"study-preparation.json").read_bytes())
    if sha(source/"consensus.bed")!=preparation["bed_sha256"] or sha(source/"consensus.tsv")!=preparation["table_sha256"]:
        raise ValueError("Historical consensus files changed")
    subprocess.run(["java","-jar",str(args.jar.resolve()),"pycistopic","consensus","--peaks",str(source/"group-peaks.tsv"),
                    "--chromsizes",str(args.references.resolve()/"p008.hg38.chrom.sizes"),
                    "--blacklist",str(args.references.resolve()/"hg38-blacklist.v2.bed"),"--half-width","250",
                    "--python",str(args.python.absolute()),"--out",str(run)],check=True)
    direct=(source/"consensus.bed").read_text().splitlines()
    actual=(run/"results/consensus.bed").read_text().splitlines()
    direct_set, actual_set=Counter(direct),Counter(actual)
    result=dict(status="PASS" if direct_set==actual_set else "DISCREPANCY", jar_sha256=sha(args.jar), tissue=preparation["tissue"],
                historical_pycistopic_version=preparation["pycistopic"],
                adapter_pycistopic_version=json.loads((run/"results/summary.json").read_bytes())["pycistopic_version"],
                direct_bed_rows=len(direct), adapter_bed_rows=len(actual), common_coordinates=sum((direct_set&actual_set).values()),
                missing_coordinates=sum((direct_set-actual_set).values()), extra_coordinates=sum((actual_set-direct_set).values()),
                list_order_matches=direct==actual, direct_bed_sha256=sha(source/"consensus.bed"),
                packaged_bed_sha256=sha(run/"results/consensus.bed"), historical_table_sha256=sha(source/"consensus.tsv"),
                packaged_table_sha256=sha(run/"results/consensus.tsv"),
                all_table_bytes_match=sha(source/"consensus.tsv")==sha(run/"results/consensus.tsv"),
                peak_group_fingerprints=preparation["narrowpeak_sha256"], driver_sha256=sha(Path(__file__)))
    with args.receipt.open("x") as f: json.dump(result,f,indent=2);f.write("\n")
    if result["status"]!="PASS": raise ValueError(f"Consensus coordinate differences recorded in {args.receipt}")
    print(json.dumps({k:result[k] for k in ("tissue","direct_bed_rows","common_coordinates","all_table_bytes_match")}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("study","out","jar","references","python","receipt"): p.add_argument("--"+k,type=Path,required=True)
    compare(p.parse_args())
