"""Install the two source-pinned original packages to distinct private R libraries."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

SOURCE={"RNOmni_1.0.1.2.tar.gz":"36cd206158bba16b77273938ba63fe511e16be5b04111534123b659d8acbe6aa",
        "AllelicSeries_0.1.1.2.tar.gz":"20108a358d2c198dde13e5f32fcb847f15d964b40f1eaf106c5b821ac6917b22",
        "AllelicSeries_0.1.1.5.tar.gz":"ebc39c95f08f9b30e4f1d2abee144294be27a5eacace1657b20870f80ba99cd7"}
VERSIONS=("0.1.1.2","0.1.1.5")
SCRIPTS={"0.1.1.2":"5f928beb03ec1a17a29a3620904df43bf094f868","0.1.1.5":"fe7d97435b9a1a8518237400da764750c7aa0f2c"}
AUTHOR={"0.1.1.2":"22d98b7fa1d5acd18b1f8eafa85566390ba26b76","0.1.1.5":"a30cb84609ed2761bef5bd5709acc1f749ae6b3e"}
DEFAULT=Path.home()/".local/opt/omicsmatic/allelicseries"

def sha(f):
    with f.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def main(refs, prefix, receipt):
    for name,expected in SOURCE.items():
        if sha(refs/name)!=expected:raise ValueError("Unexpected source: "+name)
    common=prefix/"common"
    common.mkdir(parents=True,exist_ok=True)
    if not (common/"RNOmni").is_dir():
        subprocess.run(["R","CMD","INSTALL","--library="+str(common),str(refs/"RNOmni_1.0.1.2.tar.gz")],check=True)
    rows=[]
    for version in VERSIONS:
        library=prefix/version/"library"
        library.mkdir(parents=True,exist_ok=True)
        dep=library/"RNOmni"
        if not dep.exists():dep.symlink_to("../../common/RNOmni",target_is_directory=True)
        if dep.resolve(strict=True)!=(common/"RNOmni").resolve(strict=True):raise ValueError("Unexpected RNOmni resolution")
        env=dict(os.environ,R_LIBS_USER=str(library),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        if not (library/"AllelicSeries").is_dir():
            subprocess.run(["R","CMD","INSTALL","--library="+str(library),str(refs/("AllelicSeries_"+version+".tar.gz"))],
                           check=True,env=env)
        probe="""suppressPackageStartupMessages(library(AllelicSeries)); p<-c('AllelicSeries','RNOmni','SKAT','CompQuadForm','glue','Rcpp','RcppArmadillo','Matrix'); cat(jsonlite::toJSON(list(R=R.version.string,versions=lapply(setNames(p,p),function(x)as.character(packageVersion(x))),exports=sort(getNamespaceExports('AllelicSeries'))),auto_unbox=TRUE))"""
        data=json.loads(subprocess.check_output(["Rscript","--vanilla","-e",probe],env=env))
        if data["versions"]["AllelicSeries"]!=version:raise ValueError("Wrong original package was loaded")
        signatures={}
        for pkg in ("RNOmni","AllelicSeries"):
            target=library/pkg
            for rel in ["DESCRIPTION","NAMESPACE","R/"+pkg+".rdb","R/"+pkg+".rdx","libs/"+pkg+".so"]:
                if (target/rel).is_file():signatures[pkg+"/"+rel]=sha(target/rel)
        rows.append(dict(version=version,cran_commit=SCRIPTS[version],author_commit=AUTHOR[version],
                         runtime="$ALLELICSERIES_HOME/"+version+"/library",package=data,package_files=signatures))
    receipt.write_text(json.dumps(dict(status="PASS",source_sha256=SOURCE,licenses={"AllelicSeries":"BSD-3-Clause","RNOmni":"GPL-3"},
                                      runtimes=rows),indent=2)+"\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",type=Path,required=True);parser.add_argument("--prefix",type=Path,default=DEFAULT)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args();main(a.refs.resolve(strict=True),a.prefix.absolute(),a.out)
