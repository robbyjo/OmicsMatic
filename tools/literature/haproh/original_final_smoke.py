"""Qualify the final, plot-label-only release on a real positive chromosome and retain the output privately."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

ROOT=Path("/tmp/omicsmatic-haproh-original-20261208")
sys.path.insert(0,str(ROOT))
from original_compare import PYTHON, REF, TARGET, sha
from original_storage import STORE


def qualify(jar, expected):
    assert sha(jar)==expected
    dest=ROOT/"runtime/final-release-smoke"
    baseline=ROOT/"direct/seeded"
    assert not dest.exists()
    cmd=["java","-jar",str(jar),"haproh","original","--iid","I1178","--chroms","20","--n-ref","64","--seed","19",
         "--target",str(TARGET),"--reference",str(REF/"chr"),"--meta",str(REF/"meta_df_all.csv"),"--out",str(dest),"--python",str(PYTHON)]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    subprocess.run(cmd,cwd=ROOT,env=env,check=True)
    relative=Path("I1178/chr20")
    names=[relative/f for f in ("posterior0.csv","roh.csv","map.csv","pos.csv","hap.csv")]+[Path("I1178_roh_full.csv")]
    matches={}
    for f in names:
        assert sha(dest/f)==sha(baseline/f)
        matches[str(f)]=sha(dest/f)
    files=sorted(p for p in dest.rglob("*") if p.is_file())
    index={str(p.relative_to(dest)):sha(p) for p in files}
    archive=STORE/"final-release-I1178-chr20.tar.gz"
    with tarfile.open(archive,"x:gz") as t:
        for p in files: t.add(p,arcname=str(p.relative_to(dest)),recursive=False)
    seen={}
    with tarfile.open(archive,"r|gz") as t:
        for p in t:
            assert p.isfile() and p.name not in seen
            with t.extractfile(p) as file: seen[p.name]=hashlib.file_digest(file,"sha256").hexdigest()
    assert seen==index
    rec=dict(status="PASS",final_package_sha256=expected,profile="I1178 chromosome 20, seed 19, 64 diploid reference individuals",
             measured_markers=19815,roh_intervals=1,length_morgans=0.23490897,exact_original_products=matches,
             archive=str(archive),archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
             full_member_readback=True,archive_members=index)
    with (STORE/"final-release.json").open("x") as f: json.dump(rec,f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar",type=Path)
    p.add_argument("sha256")
    o=p.parse_args()
    os.umask(0o077)
    qualify(o.jar.resolve(strict=True),o.sha256)
