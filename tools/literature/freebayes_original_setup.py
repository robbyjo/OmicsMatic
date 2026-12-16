"""Install the two published FreeBayes editions privately on Linux and record their provenance."""
import argparse, gzip, hashlib, io, platform, subprocess, sys, tarfile
from pathlib import Path
from urllib.request import Request, urlopen

TAGS = {"1.3.2": "54bf40915ae7e46798503471ac57f593efdb5493", "1.3.4": "972a37a6f365ee5ba507d1c76924fff59b36fd54"}
STATIC = "https://github.com/freebayes/freebayes/releases/download/v1.3.4/freebayes-1.3.4-linux-static-AMD64.gz"
CONDA = "https://conda.anaconda.org/bioconda/linux-64/freebayes-1.3.2-py37h26878c9_2.tar.bz2"
STATIC_ARCHIVE = "5e64187b7a2bf3f2d70c17e99dd2f7306bd911e3743a14888b55baad7fdce403"
STATIC_BINARY = "c487cdce8d3786f977a63b107e21263421643d647cfef1bcc7ec57b8ea6320ed"
CONDA_ARCHIVE = "7689d01d8dc1350598a3a0910e9a7e62dd0822824d52cd47e5d8b086d2db3bcc"
CONDA_BINARY = "181f29a7c485f54176559469a5a53a9765e4013562dfbc2f84afb7e2f618ab0d"

def download(url,expected):
    with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-release-qualification"}),timeout=120) as response:
        b=response.read()
    if hashlib.sha256(b).hexdigest()!=expected:
        raise ValueError("Release checksum mismatch for "+url)
    return b

def executable(path,binary,expected):
    if hashlib.sha256(binary).hexdigest()!=expected:raise ValueError("Unexpected executable checksum")
    if path.exists() and path.read_bytes()!=binary:raise ValueError("An unrelated executable already exists at "+str(path))
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_bytes(binary)
    path.chmod(0o700)
    return subprocess.check_output([path,"--version"],text=True).strip()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--jobs",type=int,default=3)
    ap.add_argument("--bioconda",action="store_true",help="Also install the separately identified qcfail-patched 1.3.2 package")
    args=ap.parse_args()
    if sys.platform!="linux" or platform.machine() not in ("x86_64","AMD64"):raise SystemExit("The qualified binary installation requires Linux x86-64.")
    root=args.root.resolve()
    root.mkdir(exist_ok=True,parents=True)
    for v,commit in TAGS.items():
        folder=root/v;folder.mkdir(exist_ok=True)
        notice=download(f"https://raw.githubusercontent.com/freebayes/freebayes/{commit}/LICENSE",
                        "a74f8ca21ce149b8474d6b124a3bed1b7050fe2d3eb2660e36abdda524437b84")
        path=folder/"LICENSE"
        if path.exists() and path.read_bytes()!=notice:raise ValueError("Existing license differs at "+str(path))
        path.write_bytes(notice)
    modern=root/"1.3.4/freebayes"
    print(modern,executable(modern,gzip.decompress(download(STATIC,STATIC_ARCHIVE)),STATIC_BINARY))
    build=root/"unmodified-1.3.2"
    subprocess.run([sys.executable, Path(__file__).with_name("freebayes_original_build.py"),"--build",build,"--jobs",str(args.jobs)],check=True)
    old=build/"sources/bin/freebayes"
    print("Unmodified release",old,subprocess.check_output([old,"--version"],text=True).strip())
    if args.bioconda:
        package=download(CONDA,CONDA_ARCHIVE)
        with tarfile.open(fileobj=io.BytesIO(package)) as archive:
            program=archive.extractfile("bin/freebayes").read()
        path=root/"1.3.2/freebayes-bioconda"
        print(path,executable(path,program,CONDA_BINARY))
    for v,c in TAGS.items():
        print("Source and MIT license:",v,"https://github.com/freebayes/freebayes/tree/"+c)
if __name__=="__main__":main()
