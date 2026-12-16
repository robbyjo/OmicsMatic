"""Install the documented Broad Haploview 4.2 JAR and optional historic PNG-compatible JRE in a private directory."""
import argparse
import hashlib
import io
import platform
import subprocess
import tarfile
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

BROAD = "https://www.broadinstitute.org/ftp/pub/mpg/haploview/Haploview.jar"
LICENSE = "https://www.broadinstitute.org/haploview/contact-and-support"
MIRROR = "https://conda.anaconda.org/bioconda/noarch/haploview-4.2-hdfd78af_1.tar.bz2"
JAR_SHA = "2afe8c20d15c4a9543657b0d414ab3f431a7d88bf04ecc17286f2c8dd7985dda"
MIRROR_SHA = "5c87cea67f53352016eba90661b7e951b584d5cbb17b641194395fd8623d3105"
JRE = "https://github.com/adoptium/temurin8-binaries/releases/download/jdk8u345-b01/OpenJDK8U-jre_x64_linux_hotspot_8u345b01.tar.gz"
JRE_SHA = "2422a8831fe414b9dba4c443ee3562431dfcde27577124f0db58ec903afc262a"
MAIN = "edu.mit.wi.haploview.HaploView"

def obtain(url,expected):
    with urlopen(Request(url,headers={"User-Agent":"OmicsMatic scientific qualification"}),timeout=120) as response:
        data=response.read()
    if hashlib.sha256(data).hexdigest()!=expected:raise ValueError("Checksum mismatch: "+url)
    return data

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True,help="New private directory")
    ap.add_argument("--with-png-jre",action="store_true",help="Install the original-renderer-compatible Linux x86-64 JVM")
    args=ap.parse_args();root=args.root.resolve();root.mkdir(exist_ok=False,parents=True)
    try:
        data=obtain(BROAD,JAR_SHA)
    except (HTTPError,URLError,TimeoutError):
        with tarfile.open(fileobj=io.BytesIO(obtain(MIRROR,MIRROR_SHA))) as archive:
            data=archive.extractfile("share/haploview-4.2-1/Haploview.jar").read()
    if hashlib.sha256(data).hexdigest()!=JAR_SHA or hashlib.md5(data).hexdigest()!="2fe4c28e4207fe708e4a7426ac56584d":
        raise ValueError("Unexpected Broad 4.2 JAR")
    jar=root/"Haploview.jar";jar.write_bytes(data)
    (root/"NOTICE.txt").write_text("Haploview 4.2, Broad Institute of MIT and Harvard, 2003–2006. MIT license: "+LICENSE+
        "\nKeep the original JAR intact with its bundled third-party notices. Source distribution: "+BROAD+"\n",encoding="utf-8")
    java="java"
    if args.with_png_jre:
        if platform.system()!="Linux" or platform.machine() not in {"x86_64","AMD64"}:
            raise ValueError("The optional pinned Temurin archive targets Linux x86-64. Supply a compatible local --java path for other platforms.")
        dest=root/"java8u345";dest.mkdir()
        with tarfile.open(fileobj=io.BytesIO(obtain(JRE,JRE_SHA))) as archive:
            for member in archive:
                parts=Path(member.name).parts[1:]
                if parts:archive.extract(member.replace(name=Path(*parts).as_posix()),dest,filter="data")
        java=str(dest/"bin/java")
    identity=subprocess.check_output([java,"-Djava.awt.headless=true","-cp",str(jar),MAIN,"-version"],text=True).strip()
    if identity!="4.2":raise ValueError("Unexpected upstream version "+identity)
    print("Verified Haploview",identity,jar)
if __name__=="__main__":main()
