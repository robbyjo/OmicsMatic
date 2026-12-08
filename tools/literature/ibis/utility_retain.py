"""Retain measured marker panels, native map output, coefficients and participant-level comparisons privately."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile


def sha(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def retain(work, archive, receipt):
    os.umask(0o077)
    q = json.loads((work / "UTILITIES-COMPARISON.json").read_text())
    if q["status"] != "PASS" or len(q["panel_density"]["paired_panels"]) != 3:
        raise ValueError("Complete the three panel comparisons first")
    paths = [work/"UTILITIES-COMPARISON.json", work/"reference-comparison/map-length.tsv",
             work/"packaged/mapped/mapped.bim", work/"packaged/mapped/outside-map.tsv",
             work/"packaged/length/map-length.tsv"]
    for panel in q["panel_density"]["paired_panels"]:
        frac = panel["thinning_probability"]
        base = work / "reference-comparison"
        paths.extend(base/("panel-"+frac+"."+ext) for ext in ["bed","bim","fam","seg"])
        paths.extend(work/"packaged"/("thin-"+frac)/table for table in ["metrics.tsv","matches.tsv"])
    for profile in q["kinship"]:
        name = profile["profile"]
        paths.extend([work/"packaged"/(name+".original.tsv"),work/"packaged"/name/"coefficients.tsv"])
    inventory = {}
    for p in paths:
        with p.open("rb") as stream:
            inventory[p.relative_to(work).as_posix()] = dict(bytes=p.stat().st_size, sha256=sha(stream))
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.exists():
        stage = archive.with_name(archive.name+".partial-"+str(os.getpid()))
        try:
            with tarfile.open(stage,"x:gz",compresslevel=1) as output:
                for name in sorted(inventory):
                    output.add(work/name, arcname=name, recursive=False)
            os.link(stage, archive)
        finally:
            stage.unlink(missing_ok=True)
    with tarfile.open(archive) as saved:
        if sorted(saved.getnames()) != sorted(inventory):
            raise ValueError("Archive member list differs")
        for name, rec in inventory.items():
            info=saved.getmember(name)
            with saved.extractfile(info) as stream:
                if info.size != rec["bytes"] or sha(stream) != rec["sha256"]:
                    raise ValueError("Archive content differs: "+name)
    index = Path(str(archive)+".sha256.json")
    if not index.exists():
        with index.open("x") as stream:
            json.dump(inventory,stream,indent=2)
    elif json.loads(index.read_text()) != inventory:
        raise ValueError("Inventory differs")
    with archive.open("rb") as stream:
        digest = sha(stream)
    restore = str(archive).replace(str(Path.home()),"~",1)
    result = dict(status="PASS", jar_sha256=q["jar_sha256"], archive_sha256=digest, archive_bytes=archive.stat().st_size,
                  uncompressed_bytes=sum(x["bytes"] for x in inventory.values()), fully_read_back_members=len(inventory),
                  restore="On the authorized Linux host, extract "+restore+" into a fresh directory and verify each file against the adjacent .sha256.json inventory.")
    receipt.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("work","archive","receipt"):
        ap.add_argument("--"+name,type=Path,required=True)
    a=ap.parse_args()
    retain(a.work,a.archive,a.receipt)
