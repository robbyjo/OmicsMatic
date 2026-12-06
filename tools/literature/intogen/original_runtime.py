"""Record the original IntOGen versions and the complete process outcomes of two real public-example launches."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

REV = "ac28bb1326985aa49103914ef3c6b8474e063d89"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def scan(folder):
    with (folder / "trace.tsv").open() as f:
        traces = [{k: r[k] for k in ("process", "status", "exit")} for r in csv.DictReader(f, delimiter="\t")]
    return dict(engine_exit=int((folder / "exit.txt").read_text()), tasks=sorted(traces, key=lambda x:x["process"]),
                trace_sha256=sha(folder / "trace.tsv"), log_sha256=sha(folder / "run.log"),
                complete_drivers_artifact=bool(list((folder / "results").rglob("drivers.tsv"))))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "source", "python", "r-library", "out"):
        p.add_argument("--"+name, type=Path, required=True)
    a = p.parse_args()
    ref = a.root / "refs"
    if sha(ref/"intogen-v2023.tar.gz") != "10bc5f50ac7f6460f6b1b12467deb199be40522c16267ad2d8e51cd80ca0b7ee":
        raise ValueError("Unexpected upstream source archive")
    if sha(ref/"dndscv.tar.gz") != "c00bfd80ace2a1d5e38afa4031131ea44eecce9bb83f5502f0085dd2fe560db1":
        raise ValueError("Unexpected upstream LFS distribution")
    versions = json.loads(subprocess.check_output([a.python,"-c",
        "import sys,json,importlib.metadata as m;print(json.dumps(dict(python=sys.version.split()[0],packages={k:m.version(k) for k in ['intogen-combination','pandas','numpy','click','configobj','Cython','setuptools','scipy','statsmodels','packaging','patsy','python-dateutil','pytz','six','tzdata','wheel','pip']})))"]))
    expr = """.libPaths(c(commandArgs(TRUE)[1],.libPaths()));library(dndscv);cat(R.version.string,'\\n');for(n in c('dndscv','MASS','GenomicRanges','Rsamtools','Biostrings','IRanges','seqinr','segmented'))cat(n,'=',as.character(packageVersion(n)),'\\n',sep='')"""
    r = subprocess.check_output(["Rscript","--vanilla","-e", expr,str(a.r_library)],text=True).splitlines()
    stock, host = [scan(a.root/"work"/x) for x in ("nextexample","nexthost")]
    if stock["engine_exit"] == 0 or stock["tasks"] != [dict(process="ParseInput",status="FAILED",exit="127")]:
        raise ValueError("Unexpected original stock task status")
    expected = {"ParseInput","LoadGenome","LoadPlatform","LoadCancer","CohortCounts","CohortSummary"}
    if host["engine_exit"] != 0 or {x["process"] for x in host["tasks"] if x["status"]=="COMPLETED" and x["exit"]=="0"} != expected:
        raise ValueError("Unexpected no-container source control")
    if [r for r in host["tasks"] if r["status"]!="COMPLETED"] != [dict(process="ProcessVariants",status="FAILED",exit="127")]:
        raise ValueError("Expected ignored upstream ProcessVariants failure")
    if stock["complete_drivers_artifact"] or host["complete_drivers_artifact"]:
        raise ValueError("Inconsistent original outcome")
    stage = ["intogen.nf","nextflow.config","config/local.conf","config/bbglab.conf","config/annotations.txt",
             "core/intogen_core/formatters/dndscv.py","core/intogen_core/readers.py",
             "build/containers/dndscv/dndscv.R","build/containers/dndscv/Singularity","build/containers/combination/Singularity",
             "test/pipeline/input/cbioportal_prad_broad/metadata.yaml","test/pipeline/input/cbioportal_prad_broad/data_mutations_extended.txt"]
    record = dict(status="VERIFIED", source_tag="v2023", source_commit=REV,
        source_archive=dict(source="https://codeload.github.com/bbglab/intogen-plus/tar.gz/"+REV,sha256=sha(ref/"intogen-v2023.tar.gz"),bytes=(ref/"intogen-v2023.tar.gz").stat().st_size),
        dndscv_package=dict(source="https://media.githubusercontent.com/media/bbglab/intogen-plus/"+REV+"/build/containers/dndscv/dndscv.tar.gz",sha256=sha(ref/"dndscv.tar.gz"),bytes=(ref/"dndscv.tar.gz").stat().st_size),
        python=versions, R=dict(version=r[0].strip(),packages=dict(x.split("=") for x in r[1:])),
        original_files={s:dict(sha256=sha(a.source/s),bytes=(a.source/s).stat().st_size) for s in stage},
        open_variant="0.7.6", nextflow="21.04.1", original_stock_workflow=stock, original_host_processes=host,
        scope="Integrated release graph blocked by absent Singularity, missing installed 12-active-image/data bundle and separately licensed reference resources. A diagnostic host-PATH run retained all source processes and disabled containers; original ProcessVariants failed but its error policy permitted Nextflow to return zero.",
        configured_images=13, active_images=12, inactive_configured_image="mutrate.simg",
        action="Supply all release-matched containers and built datasets, including an authorized CGC installation and required method resources, and verify the driver outputs plus all trace statuses.")
    probe = a.root / "work/full-stock-probe.log"
    producer = a.root / "producer.jar"
    if probe.exists() and producer.is_file():
        text = probe.read_text()
        exits = int((a.root / "work/full-stock-probe.exit").read_text())
        images = ["intogen-core", "signature", "oncodrivefml", "oncodriveclustl", "vep", "dndscv",
                  "smregions", "cbase", "mutpanning", "hotmaps", "deconstructsigs", "intogen-combination"]
        if exits != 3 or "SKIP3" not in text or not all(x + ".simg" in text for x in images):
            raise ValueError("Packaged original runner did not identify its missing image dependencies")
        record["packaged_preflight"] = dict(exit=exits, jar_sha256=sha(producer), missing_active_images=images)
    with a.out.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
