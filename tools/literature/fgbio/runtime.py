"""Install original release JARs, or verify an existing installation, without replacing populated files."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.request import urlopen
from zipfile import ZipFile

PINS={
    "1.3.0":("e172300a9423b3afccb4ef4f69a58e55ba10b4d4",37012295,"f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42"),
    "2.2.1":("7a2ed42c3924aa80e0e27efd1bc1f94ec022aeac",39391058,"bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c"),
}


def check(path,size,pin):
    if path.stat().st_size!=size or hashlib.sha256(path.read_bytes()).hexdigest()!=pin:
        raise ValueError("Original release size or SHA-256 differs: "+str(path))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",required=True,type=Path)
    p.add_argument("--install",action="store_true",help="Download any missing original assets.")
    p.add_argument("--java",default="java")
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    rows=[]
    for version,(rev,size,pin) in PINS.items():
        name=f"fgbio-{version}.jar";folder=args.root/version;path=folder/name
        url=f"https://github.com/fulcrumgenomics/fgbio/releases/download/{version}/{name}"
        if args.install and not path.exists():
            folder.mkdir(exist_ok=True,parents=True)
            with tempfile.TemporaryDirectory(dir=folder) as stage:
                tmp=Path(stage)/name
                with urlopen(url,timeout=120) as source,tmp.open("xb") as out:
                    for block in iter(lambda:source.read(2<<20),b""):out.write(block)
                check(tmp,size,pin)
                try:
                    os.link(tmp,path)
                except FileExistsError:
                    check(path,size,pin)
        check(path,size,pin)
        with ZipFile(path) as jar:
            manifest=jar.read("META-INF/MANIFEST.MF").decode()
            assert f"Implementation-Version: {version}" in manifest and "Main-Class: com.fulcrumgenomics.cmdline.FgBioMain" in manifest
        proc=subprocess.run([args.java,"-jar",str(path),"--version"],capture_output=True,text=True)
        version_output=re.sub(r"\x1b\[[0-9;]*m","",proc.stderr+proc.stdout)
        # These two upstream releases return 1 after printing their version.
        assert proc.returncode==1 and f"Version: {version}" in version_output
        rows.append({"version":version,"jar":str(path.resolve()),"bytes":size,"sha256":pin,"release_asset":url,"release_commit":rev,
                     "upstream_version_exit":proc.returncode,"version_text_verified":True,
                     "project_license":f"https://github.com/fulcrumgenomics/fgbio/blob/{rev}/LICENSE"})
    doc={"status":"PASS","java_version":subprocess.run([args.java,"-version"],capture_output=True,text=True).stderr.splitlines()[0],
         "runtimes":rows,"legal":"Both tagged projects have an MIT LICENSE. Individual historical Scala sources carry additional BSD-style notices. Use the complete unmodified upstream artifacts with their notices.",
         "test_environment":{"bwa":"0.7.17-r1188; source commit 9f26bfcc7780753129b60717ecab0ebba6f04b7c",
                             "samtools":"1.19.2","original_plotting":"Rscript with ggplot2 4.0.3 and scales 1.4.0",
                             "bam_comparison":"pysam 0.22.1","pdf_comparison":"pypdfium2 4.30.1"}}
    with args.out.open("x",encoding="utf-8") as out:json.dump(doc,out,indent=2);out.write("\n")


if __name__=="__main__":
    main()
