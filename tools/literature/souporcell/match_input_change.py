"""Linux integration check for pre/post input identity during a native donor match."""
import argparse
import ctypes
import json
import os
from pathlib import Path
import select
import struct
import subprocess
import time

from match_compare import sha
from match_controls import experiment


def check(jar, out):
    out.mkdir(parents=True,exist_ok=False)
    a,b=out/"a",out/"b"
    for directory in (a,b):
        experiment(directory,[("1","1",".","A","C")],[("singlet",0),("singlet",1)], [[(8,0),(0,8)]])
    # Spend enough time reading the second run for the watcher to complete its controlled change.
    pairs=150000
    for filename,row in (("ref.mtx","1 1 8\n1 2 0\n"),("alt.mtx","1 1 0\n1 2 8\n")):
        (b/filename).write_text(f"%%MatrixMarket matrix coordinate integer general\n%\n1 2 {2*pairs}\n"+row*pairs,encoding="ascii")
    libc=ctypes.CDLL(None,use_errno=True)
    fd=libc.inotify_init1(os.O_NONBLOCK | os.O_CLOEXEC)
    if fd < 0: raise OSError(ctypes.get_errno(),"inotify_init1")
    try:
        # Watch CLOSE_NOWRITE: first occurrence finishes input hashing, second finishes reading cell assignments.
        if libc.inotify_add_watch(fd,os.fsencode(b/"clusters.tsv"),0x10) < 0:
            raise OSError(ctypes.get_errno(),"inotify_add_watch")
        cmd=["java","-jar",str(jar),"souporcell","match","--experiment1",str(a),"--experiment2",str(b),
             "--shared","1","--out",str(out/"packaged")]
        with (out/"run.log").open("w") as log, subprocess.Popen(cmd,stdout=log,stderr=log) as proc:
            closes=0
            expires=time.monotonic()+60
            while closes<2 and proc.poll() is None and time.monotonic()<expires:
                if not select.select([fd],[],[],0.2)[0]: continue
                events=os.read(fd,4096)
                for offset in range(0,len(events),16):
                    _,mask,_,length=struct.unpack_from("iIII",events,offset)
                    if length: raise RuntimeError("Unexpected named event watching one file")
                    if mask & 0x10: closes+=1
            if closes<2:
                raise RuntimeError("Did not observe both read phases")
            with (a/"common_variants_covered.vcf").open("a",encoding="ascii") as f:
                f.write("1\t2\t.\tA\tG\t.\tPASS\t.\n")
            rc=proc.wait(timeout=60)
    finally:
        os.close(fd)
    notes=(out/"packaged/WARNINGS.md").read_text()
    manifest=(out/"packaged/manifest.yaml").read_text()
    assert rc==2 and "changed during the run" in notes and "FAIL2" in notes and "analysis_status: failed" in manifest
    assert "input_sha256_after:" in manifest and not (out/"packaged/results").exists()
    result=dict(jar_sha256=sha(jar),changed_once_after_source_vcf_read=True,exit=rc,both_hash_snapshots_present=True,
                visible_warning=True,failed_manifest=True,scientific_results_absent=True)
    (out/"changed.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    check(args.jar,args.out)
