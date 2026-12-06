"""Record reused original MAPS runtimes, source identity and a CRAN-released formatter comparison."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
from original_compare import BED, PEAK, SET, digest
from original_references import OFFICIAL, EXAMPLE


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("refs","direct","work","stable-library","stable-source","out"):
        p.add_argument("--"+k, type=Path,required=True)
    p.add_argument("--python",required=True)
    p.add_argument("--rscript",default="/usr/bin/Rscript")
    a=p.parse_args()
    w=a.work.resolve()
    w.mkdir()
    expected_sha="f2846f45fbbdfe886f05fa7489314a56ae0f3352ae5bc1070b0cdd4f44ffa1f5"
    if digest(a.stable_source)!=expected_sha:raise ValueError("Stable data.table archive differs")
    R=a.rscript
    env=dict(os.environ, R_LIBS_USER=str(a.stable_library.resolve()))
    get=lambda cmd,**kw:subprocess.check_output(list(map(str,cmd)),text=True,**kw).strip()
    probe = 'cat("R\\t",as.character(getRversion()),"\\n",sep=""); for(x in c("VGAM","MASS","data.table")) cat(x,"\\t",packageDescription(x)$Version,"\\n",sep="")'
    core = dict(line.split("\t") for line in get([R,"--vanilla","-e",probe]).splitlines())
    versions=json.loads(get([a.python,"-c",'import json,sys,numpy,pandas;print(json.dumps(dict(python=sys.version.split()[0],numpy=numpy.__version__,pandas=pandas.__version__)))']))
    if get([R,"--vanilla","-e",'cat(packageDescription("data.table")$Version)'],env=env)!="1.18.6.1":raise ValueError("Stable package was not selected")
    alternate={}
    for name in ("pospoisson","negbinom-chr1-5","filtered-autosomes"):
        dest=w/name
        dest.mkdir()
        shutil.copyfile(a.direct/name/PEAK,dest/PEAK)
        cmd=[R,"--vanilla",str((a.refs/"source/MAPS_peak_formatting.r").resolve()),str(dest)+"/",SET,"2","10000"]
        with (dest/"format.log").open("xb") as f:
            subprocess.run(cmd,env=env,check=True,stdout=f,stderr=subprocess.STDOUT)
        if digest(dest/BED)!=digest(a.direct/name/BED):raise ValueError("Version-specific output difference")
        alternate[name]=dict(rows=len((dest/BED).read_text().splitlines())-1,bytes_identical=True)
    src=a.refs/"source"
    clean=lambda f:[s.strip() for s in f.read_text().splitlines() if s.strip() and not s.strip().startswith("#")]
    if clean(src/"MAPS_regression_and_peak_caller.r")!=clean(src/"ijuric-caller.r"):raise ValueError("Non-commented release code differs")
    manifest=dict(status="PASS",source_repository=OFFICIAL[0],source_revision=OFFICIAL[1],dataset_repository=EXAMPLE[0],
                  dataset_revision=EXAMPLE[1],source_license="GPL-3.0",source_sha256s={f.name:digest(f) for f in sorted(src.iterdir())},
                  author_regression_caller_identical_executable_lines=True,python_packages=versions,r_packages=core,
                  installed_python_sha256=digest(Path(a.python).resolve()),installed_rscript_sha256=digest(Path(R).resolve()),
                  source_archive_released_data_table=dict(version="1.18.6.1",source_archive_fallback="https://cran.r-project.org/src/contrib/Archive/data.table/data.table_1.18.6.1.tar.gz",earlier_attempt="CRAN data.table 1.17.8 failed to load under this R 4.6.2 (undefined symbol SETLENGTH).",source="https://cran.r-project.org/src/contrib/data.table_1.18.6.1.tar.gz",sha256=expected_sha,formatting=alternate),
                  runtime_scope="Used the existing compatible Linux Python and R installations. The separately compiled immutable CRAN data.table was checked on all three source model outputs. The pre-existing development data.table checkout did not record its source revision.")
    with a.out.open("x") as f:json.dump(manifest,f,indent=2)


if __name__=="__main__":
    main()
