"""Install or verify the private, unmodified pycisTopic 2.0a0 dependency and genuine MALLET 2.0.8."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import urllib.request

DIRECT={
    "pycisTopic-dca4bb6b.tar.gz":("https://codeload.github.com/aertslab/pycisTopic/tar.gz/dca4bb6bc03ae1fba651075334bb19324331e4e8",18669186,"82edc9313bbb587aeb1540fd5b095b6eafb422fa12a5fc97ba090b99b684b240"),
    "mallet-2.0.8.tar.gz":("https://mallet.cs.umass.edu/dist/mallet-2.0.8.tar.gz",14868234,"5b2d6fb9bcf600b1836b09881821a6781dd45a7d3032e61d7500d027a5b34faf")
}
LICENSE_SHA256="f8e7c5ed248ff8c7b6c238193d888106208c4d16933d51b59a29cd7ed812d8c6"
PYSCENIC="d2309fed83759a0e66e0a995ef3d2f40bf4d6c1a"
PYSCENIC_SOURCES={"binarization.py":"216a7e92aba1fd987902ac08407e1ef2265a575db5278d0f57cb810a5e6f9a31",
                  "diptest.py":"bccad87a82cd577094160d7858d5122a6b03c551ba01be1fd565b6530bc69ccb"}
PYTHON_SOURCES={"iterative_peak_calling.py":"44ba1169ac21d858f4cc81a311e45f6924a74583c3856a868b25b63af428fbb3",
                "utils.py":"185151952063b0b13a00fd447dfe3d355f0d02a4f4a454ef446dd48eb4dd9ebe",
                "cistopic_class.py":"06db8c8ebb6771f8c3df89e69c970d3eca020a63903ee124568da489c17ee6bc",
                "lda_models.py":"43222da8587c27b08c1f17dfe968d8fad2e82f78ee5f616ae1536c276a7f4684",
                "topic_binarization.py":"ead518b4cfb277dff9a8612c7b9cdf56e01eb5ae84e82c803b7d8de9323e63db"}
MALLET_FILES={"LICENSE":"1a247d8c4eb8d4ab87bda979854136da9cb831d7ca0ac4530fd7e9999b153327",
              "bin/mallet":"295bbff179a2fd856a9258daea5bfa14c92aa8dd312e6b21c9f7247c6713ecc7",
              "dist/mallet.jar":"facdf051fb2775a8b8015d154d23c7fcb1b276172ba5b517fd3877f45332cf30",
              "dist/mallet-deps.jar":"7cca84272e6a3aee57490de4691702a5d1264d56d2a651b741f034aa09052023"}


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(2*1024*1024),b""):h.update(chunk)
    return h.hexdigest()


def fetch(url,path,digest,size=None):
    if not path.exists():
        part=path.with_name(path.name+".part")
        with urllib.request.urlopen(url,timeout=120) as inp,part.open("wb") as out:
            shutil.copyfileobj(inp,out,length=2*1024*1024)
        if sha(part)!=digest or (size is not None and part.stat().st_size!=size):
            raise ValueError("Unexpected downloaded archive "+path.name)
        os.replace(part,path)
    if sha(path)!=digest or (size is not None and path.stat().st_size!=size):raise ValueError("Corrupt cached archive "+path.name)


def install_mallet(archive,destination):
    destination.mkdir()
    with tarfile.open(archive) as tar:
        for item in tar:
            path=PurePosixPath(item.name)
            if path.is_absolute() or ".." in path.parts or not(item.isdir() or item.isfile()):
                raise ValueError("Unexpected archive entry "+item.name)
            if any(k.startswith("._") for k in path.parts):continue
            if path.parts[0]!="mallet-2.0.8":raise ValueError("Unexpected MALLET archive root")
            output=destination.joinpath(*path.parts[1:])
            if item.isdir():output.mkdir(parents=True,exist_ok=True);continue
            output.parent.mkdir(parents=True,exist_ok=True)
            with output.open("xb") as f:shutil.copyfileobj(tar.extractfile(item),f)
            output.chmod(item.mode&0o755)


def verify(prefix,java,locked):
    python=prefix/"environment/bin/python"
    check="import importlib.metadata as m,json,sys; from pycisTopic.topic_binarization import binarize_topics; from pycisTopic.cistopic_class import create_cistopic_object; from pycisTopic.lda_models import run_cgs_models,run_cgs_models_mallet; from pycisTopic.iterative_peak_calling import get_consensus_peaks; import pycisTopic,inspect; print(json.dumps([sys.version.split()[0],{k:m.version(k) for k in json.loads(sys.argv[1])},inspect.getfile(pycisTopic)]))"
    want={row["name"]:row["version"] for row in locked}
    want.update({"pycisTopic":"2.0a0","pyscenic":"0.12.1+8.gd2309fe"})
    out=json.loads(subprocess.check_output([str(python),"-B","-c",check,json.dumps(list(want))],text=True))
    if out[1]!=want:raise ValueError("Installed Python package versions differ from original-lock.json")
    src=Path(out[2]).parent
    if sha(src.parent/"pycisTopic-2.0a0.dist-info/LICENSE.txt")!=LICENSE_SHA256:raise ValueError("Changed upstream license file")
    if any(sha(src/p)!=d for p,d in PYTHON_SOURCES.items()):raise ValueError("Changed original pycisTopic source")
    if any(sha(src.parent/"pyscenic"/p)!=d for p,d in PYSCENIC_SOURCES.items()):raise ValueError("Changed original pySCENIC source")
    if any(sha(prefix/"mallet"/p)!=d for p,d in MALLET_FILES.items()):raise ValueError("Changed original MALLET executable or JAR")
    env=dict(os.environ,PATH=str(java.parent)+os.pathsep+os.environ["PATH"],JAVA_HOME=str(java.parent.parent))
    j=subprocess.run([str(java),"-version"],text=True,capture_output=True,check=True)
    helptext=subprocess.run([str(prefix/"mallet/bin/mallet"),"train-topics","--help"],env=env,capture_output=True,text=True)
    if "--num-topics" not in helptext.stdout+helptext.stderr:raise OSError("Original MALLET train-topics CLI failed; check Java")
    return {"pycistopic_version":"2.0a0","pycistopic_commit":"dca4bb6bc03ae1fba651075334bb19324331e4e8",
            "pyscenic_commit":PYSCENIC,"pyscenic_source_sha256":PYSCENIC_SOURCES,
            "release_archives":{name:{"url":url,"bytes":size,"sha256":digest} for name,(url,size,digest) in DIRECT.items()},
            "pycistopic_license_sha256":LICENSE_SHA256,
            "license":"https://github.com/aertslab/pycisTopic/blob/dca4bb6bc03ae1fba651075334bb19324331e4e8/LICENSE.txt",
            "python_version":out[0],"python_distributions":want,"python_source_sha256":PYTHON_SOURCES,
            "mallet_version":"2.0.8","mallet_files_sha256":MALLET_FILES,"mallet_java_version":j.stderr.strip().splitlines()[0],
            "mallet_java_executable_sha256":sha(java),"original_lock_sha256":sha(Path(__file__).with_name("original-lock.json"))}


def setup(args):
    prefix=args.prefix.expanduser().absolute();cache=args.cache.expanduser().absolute();java=args.java.expanduser().resolve()
    locked=json.loads(Path(__file__).with_name("original-lock.json").read_bytes())
    if not args.verify:
        if not args.base_python:raise ValueError("Choose a Python 3.11 base with --base-python")
        if prefix.exists() and any(prefix.iterdir()):raise ValueError("Prefix exists. Use --verify or choose a fresh directory")
        if prefix==cache or cache in prefix.parents or prefix in cache.parents:raise ValueError("Separate runtime and download paths")
        prefix.mkdir(parents=True,exist_ok=True);cache.mkdir(parents=True,exist_ok=True)
        for name,(url,size,digest) in DIRECT.items():fetch(url,cache/name,digest,size)
        subprocess.run([str(args.base_python),"-m","venv",str(prefix/"environment")],check=True)
        py=prefix/"environment/bin/python";cmd=[str(py),"-m","pip","install","--disable-pip-version-check","--no-deps"]
        env=dict(os.environ,PIP_CACHE_DIR=str(cache/"pip-cache"),PYTHONNOUSERSITE="1")
        urls=[]
        bootstrap=[]
        for row in locked:
            name=row["url"].rsplit("/",1)[1];dst=cache/name
            fetch(row["url"],dst,row["sha256"])
            if row["name"].lower() in ("pip","wheel","setuptools"):bootstrap.append(str(dst))
            else:urls.append(str(dst))
        subprocess.run(cmd+bootstrap,env=env,check=True)
        subprocess.run(cmd+urls,env=env,check=True)
        subprocess.run(cmd+["--no-build-isolation",str(cache/"pycisTopic-dca4bb6b.tar.gz")],env=env,check=True)
        subprocess.run(cmd+["--no-build-isolation","git+https://github.com/aertslab/pySCENIC.git@"+PYSCENIC],env=env,check=True)
        install_mallet(cache/"mallet-2.0.8.tar.gz",prefix/"mallet")
    return verify(prefix,java,locked)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True);p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--base-python",type=Path);p.add_argument("--java",type=Path,required=True)
    p.add_argument("--verify",action="store_true");p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    try:
        result=setup(a);body=json.dumps(result,indent=2)+"\n"
        if a.receipt:
            with a.receipt.open("x") as out:out.write(body)
        else:print(body,end="")
    except (ValueError,KeyError) as err:
        print("FAIL2. Original runtime validation failed.",err,file=sys.stderr);sys.exit(2)
    except (OSError,subprocess.SubprocessError) as err:
        print("SKIP3. Original runtime unavailable.",err,"Restore the private Python environment and MALLET executable and retry.",file=sys.stderr);sys.exit(3)
