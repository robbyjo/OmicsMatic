"""Restore and build unmodified author single-trait CAVIAR versions for reproducible historical comparisons."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import requests

PINS={"1.0":"5231bb1cf30669f3d6eb2d9a5dc5084fdcca07d0","2.0":"3c97144cca75291557b9baa41639a8204dbd79f9","2.2":"135b58baffac92b5e9b45f8db78315a9b4d713bc"}
ARCHIVES={"1.0":"a831e0ec17216c92297690ec1b393790fa91123a711d598c93e94b9c147b4a71","2.0":"64ab4ba2869220d424a45774d40b37aab7b0b32de919e793fa5adcbcd4e1ae1f","2.2":"1cd0dea53a07ce59475de9d47c9e8e9f165c52798976d144e476b4e28a02e357"}
SOURCES={"CAVIAR-"+v+".tar.gz":("https://codeload.github.com/fhormoz/caviar/tar.gz/"+PINS[v],h) for v,h in ARCHIVES.items()}
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def prepare(root,prefix,gsl):
    lib=gsl/"lib/x86_64-linux-gnu";refs=root/"refs";refs.mkdir(exist_ok=True,parents=True)
    if not (gsl/"include/gsl/gsl_linalg.h").is_file():raise ValueError("GSL headers missing. Set --gsl-root to an installed GSL development prefix.")
    result={}
    for v,c in PINS.items():
        file=refs/("CAVIAR-"+v+".tar.gz");url,pin=SOURCES[file.name]
        if not file.exists():
            r=requests.get(url,timeout=90);r.raise_for_status()
            if hashlib.sha256(r.content).hexdigest()!=pin:raise ValueError("Original source changed")
            file.write_bytes(r.content)
        if sha(file)!=pin:raise ValueError("Source digest mismatch")
        source=root/"src"/v;source.mkdir(exist_ok=True,parents=True);tree=source/("caviar-"+c)
        with tarfile.open(file) as t:t.extractall(source,filter="data")
        base=tree/"CAVIAR-C++";binary=prefix/v/"bin/CAVIAR";binary.parent.mkdir(exist_ok=True,parents=True)
        if not binary.is_file():
            cmd=["g++","-std=gnu++11","caviar.cpp","PostCal.cpp","Util.cpp","TopKSNP.cpp","-Iarmadillo/include","-I"+str(gsl/"include"),"-L"+str(lib),
                 "-Wl,--disable-new-dtags,-rpath,"+str(lib),"-DARMA_DONT_USE_WRAPPER","-llapack","-lblas","-lgslcblas","-lgsl","-o",str(binary)]
            subprocess.run(cmd,cwd=base,check=True)
        version=subprocess.run([binary,"-v"],capture_output=True,text=True).stdout.splitlines()[0]
        if version!="version "+v+":":raise ValueError("Wrong upstream single-trait release")
        src=(base/"caviar.cpp").read_text()
        banner=re.search(r"\| CAVIAR!.*?v([.\d]+).*?\|\s*([0-9]+/[A-Za-z]+/[0-9]+)",src)
        if not banner or banner.group(1)!=v:raise ValueError("Runtime and driver release disagree")
        if "GNU Affero GPL" not in (tree/"README.md").read_text() or "GNU General Public License, v2" not in src:
            raise ValueError("Upstream license notices changed")
        files=["caviar.cpp","PostCal.cpp","PostCal.h","CaviarModel.h","Util.cpp","Util.h","TopKSNP.cpp","TopKSNP.h","armadillo/include/armadillo_bits/arma_version.hpp","Makefile"]
        linkage={}
        raw=subprocess.check_output(["ldd",binary],text=True)
        for line in raw.splitlines():
            match=re.match(r"\s*(lib(?:blas|lapack|gslcblas|gsl)\.so\.\d+) => (\S+)",line)
            if match:linkage[match.group(1)]=sha(Path(match.group(2)))
        if not {"libblas.so.3","liblapack.so.3","libgsl.so.27"}<=set(linkage):raise ValueError("Incomplete linear algebra runtime")
        result[v]={"source_commit":c,"source_archive_sha256":pin,"source_bytes":file.stat().st_size,"source_url":url,
            "original_single_trait_source":{k:sha(base/k) for k in files},"help_version":version,"execution_banner_version":banner.group(1),
            "banner_date":banner.group(2),"compiled_fixed_NCP":float(re.search(r"double NCP\s*=\s*([.\d]+);",src).group(1)),
            "executable_sha256":sha(binary),"linked_libraries_sha256":linkage}
    return dict(status="PASS",releases=result,installed_binary="$CAVIAR_HOME/<version>/bin/CAVIAR",cxx=subprocess.check_output(["g++","--version"],text=True).splitlines()[0],
        gsl="2.7.1",bundled_armadillo="6.600.5",compile_profile="GNU C++11, -DARMA_DONT_USE_WRAPPER, GSL and system BLAS/LAPACK. No scientific source edits.",
        author_license_notices={"repository_README":"GNU Affero GPL (no version specified)","program_banner":"GNU General Public License, v2"},
        historical_evidence={"last_commit_before_P104_script_path_date_2017_04_06":PINS["1.0"],"earliest_verified_v2_0":PINS["2.0"],
            "header_added_same_v2_0_banner":"c6aa70f946c5081ce0dfe96a57b3df1dba810a93",
            "march_commit_with_help_2_0_but_execution_banner_2_1":"9e2fc5691ba100bf5dfa6f98815a0fc60a3c83cd","no_upstream_release_tag":True})
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/caviar")
    p.add_argument("--gsl-root",type=Path,default=Path(os.environ.get("GSL_ROOT",str(Path.home()/".local/opt/omicsmatic/dreamlet/gsl-ubuntu/usr"))))
    a=p.parse_args();a.out.write_text(json.dumps(prepare(a.root.resolve(),a.prefix.absolute(),a.gsl_root.absolute()),indent=2)+"\n")
