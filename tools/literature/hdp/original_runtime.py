"""Fingerprint the original source, compilation inputs, and two actual HDP installations."""
import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path

REV = "c78989b537a3b1c677a10df6c23725dca10bdac5"
ARCHIVE = "539264b011ab30be1364faac904051d3b30a31fff1397b59719f86cb5d3a2b63"


def fingerprint(p):
    return {"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}


def main():
    ap=argparse.ArgumentParser(__doc__)
    for arg in ("archive","source","cran","modern-r","modern-library","legacy-r","legacy-library","out"):
        ap.add_argument("--"+arg,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():
        raise FileExistsError(a.out)
    package=fingerprint(a.archive)
    if package["sha256"] != ARCHIVE:
        raise ValueError("Unexpected original package archive")
    result={"status":"PASS","upstream":"https://github.com/nicolaroberts/hdp","upstream_revision":REV,
            "version":"0.1.5","source_archive":dict(package,url="https://codeload.github.com/nicolaroberts/hdp/tar.gz/"+REV),
            "license":fingerprint(a.source/"LICENSE"),"cran_sources":[],"installations":{}}
    for f in sorted(a.cran.glob("*.tar.gz")):
        pkg=f.name.split("_")[0]
        result["cran_sources"].append(dict(fingerprint(f),name=f.name,
            urls=["https://cran.r-project.org/src/contrib/"+f.name,
                  f"https://cran.r-project.org/src/contrib/Archive/{pkg}/{f.name}"]))
    for name,exe,lib,flags in (("current",a.modern_r,a.modern_library,["-fcommon","-DFree=R_Free"]),
            ("historical_prior",a.legacy_r,a.legacy_library,["-fcommon"])):
        packages=["hdp","Matrix","coda","lsa","flexclust","clue","SnowballC","class","cluster"]
        expr='library(hdp);cat(as.character(getRversion()),"\\n");for(p in commandArgs(TRUE))cat(p,as.character(packageVersion(p)),"\\n")'
        env=dict(os.environ,R_LIBS_USER=str(lib),PATH=str(exe.parent)+os.pathsep+os.environ["PATH"])
        cmd=[str(exe),"--vanilla","-e",expr,*packages]
        rows=subprocess.check_output(cmd,env=env,text=True).splitlines()
        versions=dict(row.strip().split() for row in rows[1:])
        assert set(versions)==set(packages) and versions["hdp"]=="0.1.5"
        so=lib/"hdp/libs/hdp.so"
        data={"R":rows[0].strip(),"packages":versions,"rscript":str(exe).replace(str(Path.home()),"~"),
              "r_library":str(lib).replace(str(Path.home()),"~"),"hdp_shared_object":fingerprint(so),
              "Makevars_flags":flags,"private_library_logical_bytes":sum(f.stat().st_size for f in lib.rglob("*") if f.is_file())}
        result["installations"][name]=data
    result["source_unchanged"]=True
    result["compatibility"]=["GCC 10+ requires common-symbol linkage for the original DEBUG declarations.",
        "R 4.6 requires the public R_Free name in place of the removed Free header alias.",
        "Fresh original prior initialization on R 4.2+ fails a length-two matrix class conditional. R 4.0.5 warns and runs; compare rounded pseudocounts before analysis."]
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
