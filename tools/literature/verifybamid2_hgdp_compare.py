"""Validate packaged VerifyBamID2 on ten public HGDP controls using the INTERVAL screening rule."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import csv
import json
from pathlib import Path
import subprocess
from time import monotonic, sleep

from verifybamid2_hgdp import sha


def tsv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def run_one(args, cram):
    donor = cram.name.split(".")[0]
    direct = args.stage/"direct"/donor
    limit = monotonic() + 3600
    while not any((direct/f).exists() for f in ["completed.json","failed.json"]):
        if monotonic() > limit:
            raise TimeoutError("Awaiting an original fit for " + donor)
        sleep(4)
    if (direct/"failed.json").exists():
        fail = json.loads((direct/"failed.json").read_text())
        return dict(donor=donor,status="original-failed",code=fail["upstream_returncode"],files_rejected=len(fail["partial_files"]))
    original = json.loads((direct/"completed.json").read_text())
    out = args.output/donor
    cmd = ["java","-Xmx1g","-jar",str(args.jar),"verifybamid2","estimate-original","--bam",str(direct/"reads.bam"),
           "--reference",str(args.stage/"reference/Homo_sapiens_assembly38.fasta"),"--svd-prefix",
           str(args.stage/"reference/1000g.phase3.100k.b38.vcf.gz.dat"),"--out",str(out),"--num-pc","4",
           "--threads","1","--seed","12345","--output-pileup","true","--executable",str(args.stock),
           "--runtime-version","2.0.1","--no-log","--no-config"]
    with (args.output/(donor+".log")).open("wb") as f:
        status = subprocess.run(cmd,stdout=f,stderr=f).returncode
    if status:
        visible = [f.name for f in out.glob("result.*") if f.is_file()]
        if visible or not (out/"WARNINGS.md").is_file():
            raise ValueError("A failed run exposed incomplete output or omitted its warning")
        return dict(donor=donor,status="adapter-failed",code=status,warnings_sha256=sha(out/"WARNINGS.md"))
    checks = {}
    for ext in ["selfSM","Ancestry","Pileup"]:
        stock = direct/("fit."+ext)
        if sha(stock) != original["tables"][stock.name]:
            raise ValueError("Original scientific table changed: "+str(stock))
        emitted = out/("result."+ext)
        if sha(emitted) != sha(stock):
            raise ValueError("Packaged " + ext + " differs from the original for " + donor)
        checks[ext] = sha(emitted)
    row, = tsv(out/"result.selfSM")
    if row["#SEQ_ID"] != donor or int(row["#READS"]) <= 0:
        raise ValueError("Wrong donor identity or empty result table")
    return dict(donor=donor,status="verified",tables=checks,score=row["FREEMIX"],observations=int(row["#READS"]))


def filter_list(args, inputs, tag):
    roster = args.output/(tag+".list")
    roster.write_text("".join(str(p)+"\n" for p in inputs))
    dest = args.output/(tag+"-filter")
    cmd = ["java","-jar",str(args.jar),"verifybamid2","filter","--list",str(roster),"--out",str(dest),"--no-log","--no-config"]
    subprocess.run(cmd,capture_output=True,check=True)
    expected = {}
    for p in inputs:
        r, = tsv(p)
        expected[r["#SEQ_ID"]] = "exclude" if Decimal(r["FREEMIX"]) > Decimal(".03") else "retain"
    observed = tsv(dest/"decisions.tsv")
    if len(observed) != len(inputs) or {r["sample"]:r["decision"] for r in observed} != expected:
        raise ValueError("Packaged decisions differ from the independent strict decimal comparison")
    summary, = tsv(dest/"summary.tsv")
    return dict(samples=int(summary["samples"]),retain=int(summary["retain"]),exclude=int(summary["exclude"]),
                unavailable=int(summary["unavailable"]),threshold=summary["threshold"],decision_sha256=sha(dest/"decisions.tsv"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ["stage","stock","jar","output"]:
        p.add_argument("--"+flag,type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    crams=sorted((a.stage/"input").glob("*.cram"))
    if len(crams) != 10:
        raise ValueError("Incomplete WGS sample roster")
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(lambda c:run_one(a,c),crams))
    upstream=[a.stage/"direct"/r["donor"]/"fit.selfSM" for r in rows if r["status"]!="original-failed"]
    accepted=[a.output/r["donor"]/"result.selfSM" for r in rows if r["status"]=="verified"]
    outputs = {"direct":filter_list(a,upstream,"direct"),"adapter":filter_list(a,accepted,"adapter")}
    result=dict(jar_sha256=sha(a.jar),stock_sha256=sha(a.stock),outcomes=rows,filter=outputs,
                initial_inputs=len(crams),verified_tables=3*len(accepted))
    (a.output/"cohort.private.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
