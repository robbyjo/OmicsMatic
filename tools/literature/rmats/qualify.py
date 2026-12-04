"""Compare packaged rMATS on four public human BAMs and P027's ten GEO tables."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

EVENTS = ("SE","MXE","A3SS","A5SS","RI")
MODES = ("JC","JCEC")


def read(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return [line.rstrip("\r\n") for line in handle]


def expected(table):
    header, *rows = read(table)
    cols = header.split("\t")
    pi = cols.index("PValue")
    di = cols.index("IncLevelDifference")
    selected = []
    missing = 0
    for row in rows:
        v = row.split("\t")
        if v[pi] == "NA" or v[di] == "NA":
            missing += 1
        elif Decimal(v[pi]) < Decimal("0.05") and abs(Decimal(v[di])) >= Decimal("0.05"):
            selected.append(row)
    return [header, *selected], dict(rows=len(rows), selected=len(selected), unassessable=missing)


def main(jar, runtime, reference, root):
    root.mkdir()
    def cli(name, options, status=0):
        out = root / name
        with (root/(name+".log")).open("w") as log:
            run = subprocess.run(["java","-jar",str(jar),"rmats",*map(str,options),"--out",str(out),"--no-config"],
                                 stdout=log,stderr=subprocess.STDOUT)
        if run.returncode != status:
            raise ValueError(f"{name} returned {run.returncode}. Inspect {name}.log")
        if status:
            assert not (out/"selected").exists() and (out/"WARNINGS.md").is_file()
            assert "result_admitted: false" in (out/"manifest.yaml").read_text()
        return out

    sheet = reference/"samples.tsv"
    gtf = reference/"genes_chrX.gtf"
    annotated = ["--method","fit","--runtime",runtime,"--samples",sheet,"--group1","GBR","--group2","YRI",
                 "--gtf",gtf,"--layout","paired","--strand","fr-unstranded","--read-length"]
    fit = cli("fit", [*annotated,"75"])
    direct = root/"direct"
    direct.mkdir()
    with sheet.open() as handle:
        samples = list(csv.DictReader(handle,delimiter="\t"))
    for group, name in (("GBR","group1"),("YRI","group2")):
        data = [str((reference/r["bam"]).resolve()) for r in samples if r["group"]==group]
        (direct/name).write_text(",".join(data)+"\n")
    env = dict(os.environ, PATH=str(runtime/"bin")+os.pathsep+os.environ["PATH"], OPENBLAS_NUM_THREADS="1",
               PYTHONNOUSERSITE="1")
    with (direct/"run.log").open("w") as log:
        subprocess.run([str(runtime/"bin/rmats.py"),"--b1","group1","--b2","group2","--gtf",str(gtf),"--od","output",
                        "--tmp","work","-t","paired","--readLength","75","--nthread","1","--tstat","1",
                        "--libType","fr-unstranded","--cstat","0.0001"],cwd=direct,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert next((direct/"work").glob("*read_outcomes_by_bam.txt")).read_bytes() == next((fit/"working").glob("*read_outcomes_by_bam.txt")).read_bytes()
    with (fit/"read-outcomes.tsv").open() as handle:
        used = [int(r["USED"]) for r in csv.DictReader(handle,delimiter="\t")]
    assert len(used)==4 and min(used)>0
    manifest = root/"deposited.tsv"
    with manifest.open("w") as handle:
        handle.write("event\tmode\tpath\n")
        for event in EVENTS:
            for mode in MODES:
                original, = reference.glob(f"GSM*_{event}.MATS.{mode}.txt.gz")
                handle.write(f"{event}\t{mode}\t{original}\n")
    imported = cli("deposited",["--method","select","--tables",manifest,"--group1-size","3","--group2-size","3"])
    metrics = {"human":{}, "deposited":{}}
    direct_files = [p for p in (direct/"output").iterdir() if p.is_file()]
    for original in direct_files:
        candidate = (fit/"results"/original.name)
        assert candidate.is_file() and candidate.read_bytes()==original.read_bytes(), original.name
    for event in EVENTS:
        for mode in MODES:
            fname = f"{event}.MATS.{mode}.txt"
            geo, = reference.glob("GSM*_"+fname+".gz")
            for kind, source, output in (("human",direct/"output"/fname,fit), ("deposited",geo,imported)):
                selected, counts = expected(source)
                assert selected==read(output/"selected"/fname), (kind, fname)
                metrics[kind][event+"-"+mode] = counts
    # GEO's separate upstream summary reports totals and default FDR counts. Compare its totals only.
    summary, = reference.glob("GSM*_summary.txt.gz")
    with gzip.open(summary,"rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for mode in MODES:
                assert int(row["TotalEvents"+mode]) == metrics["deposited"][row["EventType"]+"-"+mode]["rows"]
    cli("skip",["--method","fit","--runtime",root/"missing"],3)
    invalid = cli("wrong-length",[*annotated,"97"],2)
    assert "No reads used" in (invalid/"WARNINGS.md").read_text()
    partial = root/"partial.tsv"
    partial.write_text("\n".join(manifest.read_text().splitlines()[:-1])+"\n")
    cli("incomplete",["--method","select","--tables",partial,"--group1-size","3","--group2-size","3"],2)
    result=dict(runtime="4.1.2",direct_output_files_exact=len(direct_files),read_outcomes_exact=True,
                reads_used_per_bam=used,event_tables=metrics,controls=dict(missing_runtime=3,zero_read_support=2,incomplete_tables=2),
                jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest())
    (root/"qualification.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:sum(v["rows"] for v in rows.values()) for k,rows in metrics.items()}))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","runtime","reference","output"):
        cli.add_argument(key,type=Path)
    args=cli.parse_args()
    main(*(x.resolve() for x in (args.jar,args.runtime,args.reference,args.output)))
