"""Repeat the ten public HGDP fits with the separately built, unmodified 2.0.1 source edition."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from time import monotonic, sleep

from verifybamid2_hgdp import sha
from verifybamid2_hgdp_compare import filter_list, tsv

SOURCE_BINARY_SHA = "2d1e9e6a31100f4a871be366100ebabcaac94997ac1976873575f14c88c1faba"


def one(a, cram):
    donor = cram.name.split(".")[0]
    historical = a.stage / "direct" / donor
    limit = monotonic() + 3600
    while not any((historical / f).exists() for f in ["completed.json", "failed.json"]):
        if monotonic() > limit:
            raise TimeoutError("Missing original asset terminal state for " + donor)
        sleep(4)
    asset_ok = (historical / "completed.json").exists()
    directory = a.output / donor
    directory.mkdir()
    bam = historical / "reads.bam"
    fasta = a.stage / "reference/Homo_sapiens_assembly38.fasta"
    panel = a.stage / "reference/1000g.phase3.100k.b38.vcf.gz.dat"
    original = [str(a.stock),"--BamFile",str(bam),"--Reference",str(fasta),"--SVDPrefix",str(panel),"--Output",
                str(directory/"fit"),"--NumPC","4","--NumThread","1","--Seed","12345","--OutputPileup"]
    with (directory/"original.log").open("wb") as log:
        rc = subprocess.run(original,stdout=log,stderr=log).returncode
    case = dict(donor=donor,stock_asset_succeeded=asset_ok,source_returncode=rc,source_bam_sha256=sha(bam),status="source-failed")
    if rc:
        return case
    run = ["java","-Xmx1g","-jar",str(a.jar),"verifybamid2","estimate-original","--bam",str(bam),"--reference",str(fasta),
           "--svd-prefix",str(panel),"--out",str(directory/"adapter"),"--num-pc","4","--threads","1","--seed","12345",
           "--output-pileup","true","--executable",str(a.stock),"--runtime-version","2.0.1","--no-config","--no-log"]
    with (directory/"adapter.log").open("wb") as log:
        adapter_rc = subprocess.run(run,stdout=log,stderr=log).returncode
    case["adapter_returncode"] = adapter_rc
    if adapter_rc:
        case["status"] = "source-ok-adapter-failed"
        if list((directory/"adapter").glob("result.*")) or not (directory/"adapter/WARNINGS.md").is_file():
            raise ValueError("Unaccepted output was exposed or failure diagnostics are missing")
        return case
    comparisons = {}
    for ext in ["selfSM", "Ancestry", "Pileup"]:
        raw = directory/("fit."+ext)
        packaged = directory/"adapter"/("result."+ext)
        if sha(raw) != sha(packaged):
            raise ValueError("Source and packaged numerical output differs: " + donor + " " + ext)
        comparisons[ext] = sha(raw)
    row, = tsv(directory/"fit.selfSM")
    if row["#SEQ_ID"] != donor or int(row["#READS"]) <= 0:
        raise ValueError("Incorrect donor or no usable observations")
    case.update(status="verified",comparisons=comparisons,observations=int(row["#READS"]),freemix=row["FREEMIX"])
    if asset_ok:
        previous = json.loads((historical/"completed.json").read_text())["reported"]
        case["stock_asset_freemix"] = previous["FREEMIX"]
        case["stock_asset_read_count"] = int(previous["#READS"])
    return case


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ["stage","stock","jar","output"]:
        p.add_argument("--"+flag,type=Path,required=True)
    a=p.parse_args()
    if sha(a.stock) != SOURCE_BINARY_SHA:
        raise ValueError("Wrong source-built executable")
    a.output.mkdir(parents=True,exist_ok=False)
    crams=sorted((a.stage/"input").glob("*.cram"))
    if len(crams) != 10:
        raise ValueError("Incomplete public sample roster")
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(lambda c:one(a,c),crams))
    accepted=[a.output/r["donor"]/"adapter/result.selfSM" for r in rows if r["status"]=="verified"]
    result=dict(jar_sha256=sha(a.jar),source_binary_sha256=SOURCE_BINARY_SHA,source_tag="2.0.1",
                outcomes=rows,counts=dict(Counter(r["status"] for r in rows)),
                filter=filter_list(a,accepted,"source-build") if accepted else None)
    (a.output/"source-sensitivity.private.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
