"""Run the final JAR over declared study inputs and compare with direct API products."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def execute(cmd, log):
    with log.open("x") as out:
        proc = subprocess.run([str(arg) for arg in cmd], stdout=out, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{log.name}: exit {proc.returncode}, inspect the original diagnostic")
    return proc.returncode


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--jar",type=Path, required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--python",type=Path,required=True)
    p.add_argument("--sets",type=Path,required=True)
    p.add_argument("--tss",type=Path,required=True)
    p.add_argument("--annotations",type=Path,required=True)
    p.add_argument("--database",type=Path,required=True)
    p.add_argument("--method",choices=["dem","cistarget"],required=True)
    p.add_argument("--mode",choices=["all","without-promoters"],required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--rank-guard-json",type=Path)
    p.add_argument("--rank-request",type=Path)
    p.add_argument("--rank-cache-checker",type=Path)
    o=p.parse_args()
    if hashlib.file_digest(o.jar.open("rb"),"sha256").hexdigest() != o.jar_sha256:
        raise ValueError("Unexpected JAR digest")
    o.out.parent.mkdir(parents=True,exist_ok=True)
    if o.method=="cistarget":
        if not all([o.rank_guard_json,o.rank_request,o.rank_cache_checker]):
            raise ValueError("Qualification against a partial ranking cache requires the original lookup guard")
        guard=json.loads(o.rank_guard_json.read_text())
        required=o.rank_request.read_bytes()
        if hashlib.sha256(required).hexdigest()!=guard["verified_requested_regions_sha256"]:
            raise ValueError("The actual query-region roster has changed")
        execute([sys.executable,o.rank_cache_checker,"check","--directory",o.database.parent,
                 "--requested",o.rank_request], o.out.with_suffix(".rank-check.log"))
    execute(["java","-jar",o.jar,"pycistarget","original","--method",o.method,"--python",o.python,
             "--sets",o.sets,"--collection","Topics","--target","Topic1","--region-mode",o.mode,
             "--tss",o.tss,"--annotations",o.annotations,"--database",o.database,"--out",o.out,
             "--no-config","--no-log"], o.out.with_suffix(".log"))
    if o.method=="cistarget":
        import csv
        with (o.out/"mapping.tsv").open() as f:
            used={r["Query"] for r in csv.DictReader(f,delimiter="\t")}
        if used!=set(required.decode().splitlines()):
            raise ValueError("Observed rank queries differ from the verified range roster")
        if json.loads((o.out/"runtime.json").read_text())["database_region_universe"]!=guard["universe_regions"]:
            raise ValueError("cisTarget lost the original database universe size")
