"""Install the source-pinned scHiCluster imputation and group-loop entry points in a private Linux venv."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

BASE = {"numpy":"1.21.4", "scipy":"1.7.3", "pandas":"1.3.4", "cooler":"0.8.11",
        "tables":"3.6.1", "h5py":"3.6.0", "pybedtools":"0.8.2", "setuptools":"59.4.0"}
SOURCES = {
    "schicluster-1.3.2.tar.gz": {
        "source": "https://files.pythonhosted.org/packages/4b/cc/99dffaca87541aa152d7789e79a22f0312adc986b65f4baaf8d83ba7c9df/schicluster-1.3.2.tar.gz",
        "bytes": 6165779,
        "sha256": "022f01d22e40bfd00fd87aed9a7fc3305b26fff66446891a5dbf404208e8f225"
    },
    "patsy-0.5.3-py2.py3-none-any.whl": {
        "source": "https://files.pythonhosted.org/packages/2a/e4/b3263b0e353f2be7b14f044d57874490c9cef1798a435f038683acea5c98/patsy-0.5.3-py2.py3-none-any.whl",
        "bytes": 233834,
        "sha256": "7eb5349754ed6aa982af81f636479b1b8db9d5b1a6e957a6016ec0534b5c86b7"
    },
    "setuptools_scm-6.4.2-py3-none-any.whl": {
        "source": "https://files.pythonhosted.org/packages/e3/e5/c28b544051340e63e0d507eb893c9513d3a300e5e9183e2990518acbfe36/setuptools_scm-6.4.2-py3-none-any.whl",
        "bytes": 37100,
        "sha256": "acea13255093849de7ccb11af9e1fb8bde7067783450cee9ef7a93139bddf6d4"
    },
    "statsmodels-0.13.5-cp39-cp39-manylinux_2_17_x86_64.manylinux2014_x86_64.whl": {
        "source": "https://files.pythonhosted.org/packages/cb/9a/4a19771f8f16c23c57043d0d4fc3cbfe429360b9639d412d0af44932b90d/statsmodels-0.13.5-cp39-cp39-manylinux_2_17_x86_64.manylinux2014_x86_64.whl",
        "bytes": 9927255,
        "sha256": "73f97565c29241e839ffcef74fa995afdfe781910ccc27c189e5890193085958"
    },
    "tomli-2.0.1-py3-none-any.whl": {
        "source": "https://files.pythonhosted.org/packages/97/75/10a9ebee3fd790d20926a90a2547f0bf78f371b2f13aa822c759680ca7b9/tomli-2.0.1-py3-none-any.whl",
        "bytes": 12757,
        "sha256": "939de3e7a6161af0c887ef91b7d41a53e7c5a1ca976325f429cb46ea9bc30ecc"
    }
}
SDIST = "schicluster-1.3.2.tar.gz"
CHECKED_FILES = ("_hicluster_internal.py", "__main__.py", "impute/impute_chromosome.py",
                 "impute/snakemake.py", "cool/utilities.py", "cool/scool.py", "cool/remove_blacklist.py",
                 "loop/loop_calling.py", "loop/snakemake.py")


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def originals(cache):
    cache.mkdir(parents=True,exist_ok=True)
    for name,row in SOURCES.items():
        target=cache/name
        if not target.exists():
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                local=Path(tmp)/name
                with urllib.request.urlopen(row["source"],timeout=90) as source,local.open("xb") as out:
                    shutil.copyfileobj(source,out)
                if digest(local)!=row["sha256"] or local.stat().st_size!=row["bytes"]:
                    raise ValueError("Original archive checksum differs for "+name)
                local.replace(target)
        if target.stat().st_size!=row["bytes"] or digest(target)!=row["sha256"]:
            raise ValueError("Unexpected archive bytes for "+name)


def verify(python,cache):
    check = ("import json, sys, pathlib, importlib.metadata as m; import schicluster;"
             "from schicluster.impute.impute_chromosome import impute_chromosome;"
             "from schicluster.cool import write_coo;"
             "from schicluster.loop.loop_calling import call_loop_single_chrom, filter_loops;"
             "ks=json.loads(sys.argv[1]);print(json.dumps(dict(version=schicluster.__version__,"
             "source=str(pathlib.Path(schicluster.__file__).parent),python=sys.version.split()[0],"
             "dependency_versions={k:m.version(k) for k in ks})))")
    deps=BASE|{"patsy":"0.5.3","setuptools-scm":"6.4.2","statsmodels":"0.13.5","tomli":"2.0.1"}
    loaded=json.loads(subprocess.check_output([str(python),"-B","-c",check,json.dumps(list(deps))]))
    if loaded["version"]!="1.3.2" or loaded["dependency_versions"]!=deps or not loaded["python"].startswith("3.9."):
        raise ValueError("Imported scientific Python or scHiCluster versions differ")
    root=Path(loaded.pop("source"))
    if python.parent.parent not in root.parents:
        raise ValueError("scHiCluster was imported outside the private runtime")
    sources={}
    with tarfile.open(cache/SDIST,"r:gz") as t:
        for rel in CHECKED_FILES:
            expected=hashlib.sha256(t.extractfile("schicluster-1.3.2/schicluster/"+rel).read()).hexdigest()
            if digest(root/rel)!=expected:
                raise ValueError("Installed original source differs for "+rel)
            sources[rel]=expected
    subprocess.run([str(python.with_name("hic-internal")),"impute-chromosome","--help"],check=True,stdout=subprocess.DEVNULL)
    return dict(**loaded,source_commit="300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6",sdist_sha256=SOURCES[SDIST]["sha256"],
                checked_source_sha256=sources,upstream_modified=False,qualified_entry_points=["hic-internal impute-chromosome","schicluster.cool.write_coo","schicluster.cool.aggregate_chromosomes"],
                loop_calling_imported=True,scope="The original imputation and selected loop imports use the recorded dependencies. The project's other optional analysis modules use additional packages.")


def run(args):
    root=args.prefix.expanduser().absolute();cache=args.cache.expanduser().resolve()
    if root==cache or root in cache.parents or cache in root.parents:
        raise ValueError("Select separate install and download directories")
    originals(cache)
    env=dict(os.environ,PYTHONNOUSERSITE="1",PIP_CACHE_DIR=str(cache/"pip-cache"))
    python=root/"bin/python"
    if not args.verify:
        if root.exists():
            raise ValueError("Existing prefix. Use --verify or select a fresh target.")
        base=args.base_python.expanduser().absolute()
        probe="import sys,json,importlib.metadata as m; print(json.dumps([sys.version_info[:2],{k:m.version(k) for k in json.loads(sys.argv[1])}]))"
        versions=json.loads(subprocess.check_output([str(base),"-B","-c",probe,json.dumps(list(BASE))],env=env))
        if versions!=[[3,9],BASE]:
            raise ValueError("Restore the pinned HiCExplorer/Python 3.9 base specified in ORIGINAL.md")
        subprocess.run([str(base),"-m","venv","--system-site-packages","--without-pip",str(root)],check=True,env=env)
        cmd=[str(python),"-m","pip","install","--no-index","--no-deps"]
        subprocess.run(cmd+[str(cache/k) for k in SOURCES if k.endswith(".whl")],check=True,env=env)
        subprocess.run(cmd+["--no-build-isolation",str(cache/SDIST)],check=True,env=env)
    result=verify(python,cache)
    if args.receipt:
        with args.receipt.open("x",encoding="utf8") as f:
            json.dump(result,f,indent=2);f.write("\n")
    else:
        print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base-python",type=Path,help="Pinned HiCExplorer base Python (used for setup)")
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--verify",action="store_true",help="Check the existing private install and source")
    p.add_argument("--receipt",type=Path)
    args=p.parse_args()
    if not args.verify and not args.base_python:
        p.error("Use --base-python for setup")
    try:
        run(args)
    except (OSError,subprocess.CalledProcessError) as e:
        print("SKIP3. Original scHiCluster runtime unavailable:",e,file=sys.stderr);sys.exit(3)
    except (ValueError,KeyError) as e:
        print("FAIL2. Original source or runtime verification failed:",e,file=sys.stderr);sys.exit(2)
