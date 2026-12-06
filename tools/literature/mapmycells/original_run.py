#!/usr/bin/env python3
"""Run the Allen mouse tutorial query against the 20240831 whole-brain reference."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

QUERY="wholemousebrain_ccn20230722_example_10kcells_550genes.h5ad"
STATS="precomputed_stats_ABC_revision_230821.h5"
MARKERS="mouse_markers_230821.json"
PINS={QUERY:"5272e8092d496ba2cc7862811b4d104233a0e55ed3f15c74e817e32536f65f83",
      STATS:"b21ca985652fb25f9608f99005139a40757133a76fbe845ae5b175c5c26a447b",
      MARKERS:"3e2a6a7beb9ab265ff545e9f8dc993b2c0ac6ae66b5e8825c42f8166a2f51035"}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def execute(a):
    for name,expected in PINS.items():
        if sha(a.refs/name)!=expected:
            raise ValueError("Official reference identity mismatch: "+name)
    a.out.mkdir(parents=True,exist_ok=False)
    q=a.refs/QUERY
    markers=a.refs/MARKERS
    stats=a.refs/STATS
    options=dict(bootstrap_iteration=100,bootstrap_factor=0.5,n_processors=4,rng_seed=11235813,
                 chunk_size=10000,n_runners_up=5,min_markers=10,normalization="log2CPM")
    if a.jar:
        dest=a.out/"mapping"
        cmd=["java","-jar",str(a.jar),"mapmycells","map","--python",str(a.python),
             "--query",str(q),"--reference",str(stats),"--markers",str(markers),"--out",str(dest),
             "--drop-level","CCN20230722_SUPT","--normalization","log2CPM","--processors","4",
             "--seed","11235813","--bootstrap-iterations","100","--bootstrap-factor","0.5",
             "--chunk-size","10000","--runners-up","5","--min-markers","10","--map-to-ensembl","true",
             "--verbose-csv","true"]
    else:
        dest=a.out/"mapping";dest.mkdir()
        tmp=a.out/"tmp";tmp.mkdir()
        cfg=dict(query_path=str(q),extended_result_path=str(dest/"mapping.json"),
                 csv_result_path=str(dest/"mapping.csv"),tmp_dir=str(tmp),drop_level="CCN20230722_SUPT",
                 map_to_ensembl=True,cloud_safe=False,query_markers={"serialized_lookup":str(markers)},
                 precomputed_stats={"path":str(stats)},type_assignment=options,verbose_csv=True)
        config=a.out/"config.json";config.write_text(json.dumps(cfg,indent=2)+"\n")
        cmd=[str(a.python),"-m","cell_type_mapper.cli.from_specified_markers","--input_json",str(config)]
    start=time.monotonic()
    with (a.out/"command.log").open("x") as f:
        rc=subprocess.run(cmd,env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
                                  "MKL_NUM_THREADS":"1","PYTHONDONTWRITEBYTECODE":"1"},stdout=f,stderr=subprocess.STDOUT).returncode
    record={"original_entrypoint":"cell_type_mapper.cli.from_specified_markers","exit":rc,
            "elapsed_seconds":time.monotonic()-start,"inputs":PINS,"options":options,
            "jar_sha256":sha(a.jar) if a.jar else None,"command_log_sha256":sha(a.out/"command.log")}
    with (a.out/"RUN.json").open("x") as f:json.dump(record,f,indent=2);f.write("\n")
    if rc:raise RuntimeError(f"Mapping exited {rc}. Inspect {a.out}/command.log and any runtime.log for the upstream diagnostic.")
    for name in ("mapping.json","mapping.csv"):
        if not (dest/name).is_file() or (dest/name).stat().st_size==0:
            raise ValueError("Missing original scientific result "+name)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("python","refs","out"):
        p.add_argument("--"+field,type=lambda s:Path(s).absolute(),required=True)
    p.add_argument("--jar",type=lambda s:Path(s).absolute())
    try:execute(p.parse_args())
    except (OSError,ValueError,RuntimeError) as e:
        skip=isinstance(e,(FileNotFoundError,PermissionError))
        print(("SKIP3: " if skip else "FAIL2: ")+str(e),file=sys.stderr)
        sys.exit(3 if skip else 2)
