"""Restore or fingerprint upstream CIRIquant 1.1.3 and the standalone GPL CIRI2 2.0.6."""
from pathlib import Path
import argparse
import hashlib
import io
import json
import os
import shlex
import shutil
import subprocess
import tarfile
import urllib.request
import zipfile
from original_resources import sha,save,STANDALONE,RUNTIME,CODE

PREFIX=Path.home()/".local/opt/omicsmatic/ciri/1.1.3"
CONDA_FILE="ciri2-2.0.6-pl5321hdfd78af_0.conda"
def retrieve(stage,name,url,expected):
    target=stage/name
    if not target.is_file():urllib.request.urlretrieve(url,target)
    assert sha(target)==expected
    return target
def conda_member(archive,kind,member):
    with zipfile.ZipFile(archive) as z:
        raw=subprocess.run(["zstd","-qd","-c"],input=z.read(next(x for x in z.namelist() if x.startswith(kind+"-") and x.endswith(".tar.zst"))),capture_output=True,check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(raw)) as tar:return tar.extractfile(member).read()
def restore(d,p,refs):
    p.mkdir(parents=True,exist_ok=False)
    records=refs["publisher_distributions"]
    env=retrieve(d,"CIRIquant-v1.1.3.tar.gz",RUNTIME,records["CIRIquant-v1.1.3.tar.gz"]["sha256"])
    subprocess.run(["tar","-xzf",str(env),"--strip-components=1","-C",str(p)],check=True)
    b=p/"bin";subprocess.run([str(b/"python2.7"),str(b/"conda-unpack")],check=True)
    wrapper=b/"omicsmatic-ciriquant"
    wrapper.write_text("#!/bin/sh\nexport PATH="+shlex.quote(str(b))+':"$PATH"\nexec '+shlex.quote(str(b/"python2.7"))+" "+shlex.quote(str(b/"CIRIquant"))+' "$@"\n')
    wrapper.chmod(0o755)
    archive=retrieve(d,CONDA_FILE,STANDALONE,records[CONDA_FILE]["sha256"]);out=p/"standalone";out.mkdir()
    (out/"CIRI2.pl").write_bytes(conda_member(archive,"pkg","bin/CIRI2.pl"));(out/"CIRI2.pl").chmod(0o755)
    (out/"LICENSE.txt").write_bytes(conda_member(archive,"pkg","info/licenses/CIRI_v2.0.6/LICENSE.txt"))
def main():
    ar=argparse.ArgumentParser();ar.add_argument("stage",type=Path);ar.add_argument("--prefix",type=Path,default=PREFIX);ar.add_argument("--restore",type=Path);args=ar.parse_args()
    d=args.stage.resolve();p=args.prefix.resolve()
    if args.restore:restore(d,p,json.loads(args.restore.read_text()))
    names=["standalone/CIRI2.pl","standalone/LICENSE.txt","lib/python2.7/site-packages/libs/CIRI2.pl","bin/CIRIquant","bin/prep_CIRIquant","bin/python2.7","bin/bwa","bin/hisat2","bin/samtools","bin/stringtie"]
    hashes={n:sha(p/n) for n in names}
    for n in ["standalone/CIRI2.pl","lib/python2.7/site-packages/libs/CIRI2.pl"]:
        meta=subprocess.check_output(["/usr/bin/perl",str(p/n),"-H"],cwd=d,stderr=subprocess.STDOUT,text=True);assert "Version:  2.0.6" in meta
    assert "GNU General Public License, Version 2" in (p/"standalone/LICENSE.txt").read_text()
    assert subprocess.check_output([p/"bin/omicsmatic-ciriquant","--version"],stderr=subprocess.STDOUT,text=True).strip()=="CIRIquant 1.1.3"
    pkgs=json.loads(subprocess.check_output([p/"bin/python2.7","-c","import json,sys,pysam,numpy,scipy,sklearn,yaml;print(json.dumps(dict(python=sys.version.split()[0],pysam=pysam.__version__,numpy=numpy.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,PyYAML=yaml.__version__)))"],text=True))
    packages={json.loads(f.read_text())["name"]:json.loads(f.read_text())["version"] for f in (p/"conda-meta").glob("*.json")}
    save(d/"ORIGINAL-RUNTIME.json",dict(status="PASS",release="1.1.3",source_commit="bc6739a7491a6712192af729a497e88fad8fe4c6",source_url=CODE,
        ciriquant_license="MIT",ciri2_release="2.0.6",ciri2_license="GPL-2.0-only",files=hashes,python_packages=pkgs,
        aligners={i:packages[i] for i in ("bwa","hisat2","stringtie","samtools")},standalone_source=STANDALONE,
        bundled_source_equivalence="Bundled CIRI2 version text matches the standalone 2.0.6 release. The Perl file differs in GFF3 parsing; both complete identities are recorded.",
        runtime="$HOME/.local/opt/omicsmatic/ciri/1.1.3",entrypoint="bin/omicsmatic-ciriquant",
        dependency_note="The official binary distribution includes samtools 1.6, although the cookbook recommends at least 1.9. The scalar software check in this release does not reliably enforce that recommendation."))
if __name__=="__main__":main()
