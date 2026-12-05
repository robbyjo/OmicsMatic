"""Retain verified scientific outputs for each human melanoma direct and packaged fit on the authorized host."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import tempfile

from p039_run import COHORTS, sha


def original_outputs(base):
    files = []
    for p in sorted(base.rglob("*")):
        if p.is_symlink():
            raise ValueError("Unexpected link in scientific output: " + str(p))
        if not p.is_file():
            continue
        numbered = re.fullmatch(r"\d\d_.*\.infercnv_obj", p.name)
        if not numbered or p.name.startswith(("17_HMM_pred", "18_HMM_pred.Bayes_Net", "19_HMM_pred.repr_intensities")):
            files.append(p)
    if base / "run.final.infercnv_obj" not in files:
        raise ValueError("Missing original fitted object")
    return files


def copy_verified(source, target):
    target.parent.mkdir(parents=True,exist_ok=True)
    before = source.stat()
    fingerprint = sha(source)
    shutil.copyfile(source,target)
    after = source.stat()
    if (before.st_size,before.st_mtime_ns) != (after.st_size,after.st_mtime_ns) or sha(target)!=fingerprint:
        raise ValueError("Scientific product changed during retention: " + str(source))
    return dict(bytes=before.st_size,sha256=fingerprint)


def retain(work, destination):
    work=work.resolve(strict=True)
    if not destination.is_absolute() or destination.exists():
        raise ValueError("Choose a fresh absolute private directory")
    destination.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    if destination.parent != destination.parent.resolve():
        raise ValueError("Destination has a symbolic-link ancestor")
    evidence=work / "P039-STUDY.json"
    study=json.loads(evidence.read_bytes())
    if set(study["qualified_assays"])!=set(COHORTS):
        raise ValueError("Both assay comparisons must exist")
    stage=Path(tempfile.mkdtemp(prefix=".p039-retain-",dir=destination.parent))
    catalog={}
    for cohort in COHORTS:
        direct=work / (cohort+"-r40-direct")
        packed=work / (cohort+"-r40-delivery")
        for label,base in (("direct",direct),("packaged",packed / "results/upstream")):
            for source in original_outputs(base):
                rel=Path(cohort)/label/source.relative_to(base)
                catalog[rel.as_posix()]=copy_verified(source,stage/rel)
        for source in (work/(cohort+"-r40-comparison.json"),packed/"manifest.yaml",packed/"infercnv.log",
                       packed/"results/runtime.json",packed/"results/genes.tsv",packed/"results/cells.tsv",
                       work/(cohort+"-r40-direct.log"), work/(cohort+"-r40-delivery.execution.json"),
                       work/(cohort+"-r40-comparison.json.execution.json")):
            rel=Path(cohort)/"audit"/source.name
            catalog[rel.as_posix()]=copy_verified(source,stage/rel)
        note=packed/"WARNINGS.md"
        if note.is_file():
            rel=Path(cohort)/"audit"/note.name
            catalog[rel.as_posix()]=copy_verified(note,stage/rel)
    catalog[evidence.name]=copy_verified(evidence,stage/evidence.name)
    manifest=stage/"MANIFEST.json"
    manifest.write_text(json.dumps(catalog,indent=2)+"\n",encoding="utf-8")
    record=dict(scientific_results_path=str(destination),files=len(catalog),logical_bytes=sum(v["bytes"] for v in catalog.values()),
                manifest_sha256=sha(manifest),qualification_sha256=sha(evidence),
                retained="Both original and packaged fitted R objects, emissions, HMM and Bayesian results, per-cell memberships, per-gene genomic coordinates, comparison tables, original logs and hashes. Steps 17 through 19 preserve the unfiltered HMM state, Bayesian-filtered state and display intensities. Earlier numerical processing checkpoints are reconstructible from the verified inputs and runtime.",
                verification="Every scientific file was read in full at source and destination and remained stable through copying. Only the private authorized Linux host holds the individual-cell outputs.",
                restore="Use MANIFEST.json at the retained path to verify each file's size and SHA-256 before restoring the required relative paths.")
    os.rename(stage,destination)
    if sha(destination/"MANIFEST.json")!=record["manifest_sha256"] or (destination.stat().st_mode & 0o077):
        raise ValueError("Final private archive identity or permissions changed")
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--destination",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args()
    os.umask(0o077)
    if a.receipt.exists():
        p.error("Choose a new receipt")
    record=retain(a.work,a.destination)
    with a.receipt.open("x") as f:
        json.dump(record,f,indent=2)
        f.write("\n")
