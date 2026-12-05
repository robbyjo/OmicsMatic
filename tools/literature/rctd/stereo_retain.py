"""Verify and privately retain original/packaged scientific outputs from the three P117 Stereo-seq comparisons."""
import argparse
import json
import os
import shutil
import tempfile
from pathlib import Path

from stereo_run import DONORS, load, sha


def retain(work,destination):
    if not destination.is_absolute() or destination.exists():
        raise ValueError("Choose a new absolute private archive path")
    destination.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    if destination.parent!=destination.parent.resolve():
        raise ValueError("Unexpected archive path alias")
    evidence=load(work/"STEREO-FIRST-STAGE.json")
    if set(evidence["results_by_donor"])!=set(DONORS):
        raise ValueError("Incomplete study outcome register")
    paths={work/"STEREO-FIRST-STAGE.json",work/"reference-summary.json"}
    for name in ("inputs","objects"):
        paths.update((work/name).rglob("*"))
    for donor in DONORS:
        outcomes=evidence["results_by_donor"][donor]
        paths.add(work/(donor+"-comparison.json"))
        for phase,status in outcomes["exit_codes"].items():
            run=work/(donor+"-"+phase)
            receipt=work/(run.name+".execution.json")
            log=work/(run.name+".log")
            if load(receipt)["exit_code"]!=status or sha(log)!=load(receipt)["log_sha256"]:
                raise ValueError("Run receipt changed for "+run.name)
            paths.update([receipt,log])
            paths.update(run.rglob("*"))
            fitted=run/("fitted.rds" if phase=="direct" else "results/fitted.rds")
            if status==0 and not fitted.is_file(): raise ValueError("Successful run lacks "+str(fitted))
    stage=Path(tempfile.mkdtemp(prefix=".stereo-first-stage-",dir=destination.parent))
    files={}
    for path in sorted(paths):
        if path.is_symlink() or path.resolve()!=path:
            raise ValueError("Unexpected source link "+str(path))
        if path.is_dir(): continue
        rel=path.relative_to(work)
        target=stage/rel
        target.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
        before=path.stat()
        identity=sha(path)
        shutil.copyfile(path,target)
        after=path.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns) or sha(target)!=identity:
            raise ValueError("Scientific source changed: "+str(rel))
        files[rel.as_posix()]=dict(sha256=identity,bytes=before.st_size)
    manifest=stage/"MANIFEST.json"
    manifest.write_text(json.dumps(files,indent=2)+"\n")
    digest=sha(manifest)
    os.rename(stage,destination)
    if sha(destination/"MANIFEST.json")!=digest or destination.stat().st_mode&0o077:
        raise ValueError("Final archive readback or permissions differ")
    return dict(retained_on_authorized_linux_host=str(destination),manifest_sha256=digest,files=len(files),
                bytes=sum(x["bytes"] for x in files.values()),study_receipt_sha256=sha(destination/"STEREO-FIRST-STAGE.json"),
                recovery="Read MANIFEST.json from the private directory to verify each selected cell input, both authentic fitted objects per successful pair, per-cell weights and classifications, and diagnostic logs before restoring.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path);p.add_argument("destination",type=Path);p.add_argument("receipt",type=Path)
    args=p.parse_args();os.umask(0o077)
    if args.receipt.exists(): raise ValueError("Choose a new retention receipt")
    report=retain(args.work.resolve(strict=True),args.destination)
    with args.receipt.open("x") as f: json.dump(report,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
