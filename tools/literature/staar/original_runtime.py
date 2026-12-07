"""Restore authenticated source archives and qualify two isolated STAAR releases on Linux."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import requests

PINS={"0.9.6":"2f67fafec591a45e81a54eca24564b09ce90e252","0.9.8.2":"74fb0ee7003f42f7a5d45987efdb4857c8e26ae5"}
URL="https://codeload.github.com/li-lab-genetics/STAAR/tar.gz/"
SOURCES={
  "STAAR-0.9.6.tar.gz":(URL+PINS["0.9.6"],"66af7fd8038ad0dc8bdf5bf6d78d13f19714d5688d0e15bbe371c22781e3dd16"),
  "STAAR-0.9.8.2.tar.gz":(URL+PINS["0.9.8.2"],"25e7ad42182dc1f3c4a32b2435f4a90712d3c8df7862311cdee3421048070581"),
  "GeuvadisTranscriptExpr_1.40.0.tar.gz":("https://bioconductor.posit.co/packages/3.23/data/experiment/src/contrib/GeuvadisTranscriptExpr_1.40.0.tar.gz","619bf74ac7d9f226ffd8ccde218bb40bd32889f66336294ce91ac5fb9b845d6d"),
  "GMMAT_1.4.2.tar.gz":("https://cloud.r-project.org/src/contrib/Archive/GMMAT/GMMAT_1.4.2.tar.gz","be68948d61ddc4f18f46f0beed099fd55bdd54fdac446327d77526636b602b94"),
  "rje_1.12.1.tar.gz":("https://cloud.r-project.org/src/contrib/rje_1.12.1.tar.gz","10dcb0f1a6a617940f59fda1e989fc1124fe737dceb922a27b3ee95bece2411d")}
def sha(path):
    with path.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()
def source(root,name,destination):
    url,pin=SOURCES[name];path=root/"refs"/name;path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        r=requests.get(url,timeout=90)
        if r.status_code==404 and name.startswith("GMMAT_"):
            r=requests.get("https://cloud.r-project.org/src/contrib/"+name,timeout=90)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest()!=pin:raise ValueError("Unrecognized public source "+name)
        path.write_bytes(r.content)
    if sha(path)!=pin:raise ValueError("Reference mismatch "+name)
    with tarfile.open(path) as archive:
        if destination:
            destination.mkdir(parents=True,exist_ok=True);archive.extractall(destination,filter="data")
        desc=next(x for x in archive.getmembers() if x.name.count("/")==1 and x.name.endswith("/DESCRIPTION"))
        metadata=archive.extractfile(desc).read().decode()
    return {"name":name,"bytes":path.stat().st_size,"sha256":pin,"license":next(line[9:] for line in metadata.splitlines() if line.startswith("License: "))}
def run(root,prefix):
    allrefs=[]
    for name in SOURCES:
        if name.startswith("STAAR-"): dest=root/"src"/name[6:-7]
        elif name.startswith("Geuvadis"): dest=root/"src/geuvadis"
        else: dest=None
        allrefs.append(source(root,name,dest))
    out={}
    for ver in PINS:
        lib=prefix/ver/"library";lib.mkdir(parents=True,exist_ok=True)
        env=dict(os.environ,R_LIBS_USER=str(lib),MAKEFLAGS="-j2")
        def install(pkg):subprocess.run(["R","CMD","INSTALL","--library="+str(lib),str(pkg)],env=env,check=True)
        if not (lib/"GMMAT").exists():install(root/"refs/GMMAT_1.4.2.tar.gz")
        if ver=="0.9.6" and not (lib/"rje").exists():install(root/"refs/rje_1.12.1.tar.gz")
        src=root/"src"/ver/("STAAR-"+PINS[ver]);build=src
        original_wrapper=src/"src/RcppExports.cpp";pre=sha(original_wrapper)
        if ver=="0.9.6":
            # Current R headers removed PI; make its original C constant visible to the compiler.
            settings=root/"compat.Makevars";settings.write_text("CPPFLAGS += -DPI=M_PI\n");env["R_MAKEVARS_USER"]=str(settings)
            build_root=root/"build-source"
            with tarfile.open(root/"refs/STAAR-0.9.6.tar.gz") as t:t.extractall(build_root,filter="data")
            build=build_root/("STAAR-"+PINS[ver]);f=build/"src/RcppExports.cpp"
            text=f.read_bytes();old=b"Rf_error(CHAR(rcpp_msgSEXP_gen));"
            if text.count(old)!=7:raise ValueError("Unexpected generated Rcpp wrappers")
            f.write_bytes(text.replace(old,b'Rf_error("%s", CHAR(rcpp_msgSEXP_gen));'))
        if not (lib/"STAAR").is_dir():install(build)
        q="""suppressPackageStartupMessages(library(STAAR));n<-c('STAAR','GMMAT','Rcpp','RcppArmadillo','Matrix','GENESIS','kinship2','matrixStats','MASS');cat(jsonlite::toJSON(list(R=R.version.string,packages=setNames(lapply(n,function(k)as.character(packageVersion(k))),n)),auto_unbox=TRUE))"""
        context=json.loads(subprocess.check_output(["/usr/bin/Rscript","--vanilla","-e",q],env=env))
        if context["packages"]["STAAR"]!=ver or context["packages"]["GMMAT"]!="1.4.2":raise ValueError("Installed runtime version mismatch")
        names=[p.relative_to(src) for d in ("R","src") for p in (src/d).iterdir() if p.suffix in (".R",".cpp",".h")]
        scientific=[p for p in names if str(p)!="src/RcppExports.cpp"]
        if any(sha(src/p)!=sha(build/p) for p in scientific):raise ValueError("Modified original scientific source")
        required=["DESCRIPTION","NAMESPACE","libs/STAAR.so","R/STAAR.rdb","R/STAAR.rdx","data/Rdata.rdb"]
        out[ver]={"commit":PINS[ver],"source_functions_and_kernels_matched":len(scientific),"generated_wrapper_before":pre,
            "generated_wrapper_built":sha(build/"src/RcppExports.cpp"),"diagnostic_format_literal_changes":7 if ver=="0.9.6" else 0,
            "compiler_pi_alias":ver=="0.9.6","context":context,"installed":{p:sha(lib/"STAAR"/p) for p in required}}
    return dict(status="PASS",library="$STAAR_HOME/<release>/library",references=allrefs,releases=out)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",required=True,type=Path)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/staar");p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(run(a.root.resolve(),a.prefix.expanduser().absolute()),indent=2)+"\n")
