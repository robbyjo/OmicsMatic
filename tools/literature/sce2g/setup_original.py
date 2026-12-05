"""Install or check the v1.3 observational scE2G scorer under a private prefix (Linux x86-64, CPython 3.8)."""
import argparse
import importlib.util
import json
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
from urllib.request import urlopen

WHEEL = "scikit_learn-1.2.1-cp38-cp38-manylinux_2_17_x86_64.manylinux2014_x86_64.whl"
WHEEL_URL = "https://files.pythonhosted.org/packages/f0/95/0ea0a2412e33080a47ec02802210c008a7a540471581c95145f030d304b4/" + WHEEL
WHEEL_SHA = "5b2c5d9930ced2b7821ad936b9940706ccb5471d89b8a516bb641cec87257d1c"
CHECK = ("import json,platform,sys; from importlib.metadata import version; "
         "import numpy,pandas,scipy,click,joblib,threadpoolctl; "
         "print(json.dumps(dict(python=platform.python_version(),**{p:version(p) "
         "for p in ('numpy','pandas','scipy','click','joblib','threadpoolctl')})))")
BASE = {"numpy":"1.21.6","pandas":"1.5.3","scipy":"1.10.1","click":"8.1.8"}


def bridge_at(path):
    spec = importlib.util.spec_from_file_location("score_original", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fetch(url, target):
    with urlopen(url, timeout=120) as reader, target.open("xb") as writer:
        shutil.copyfileobj(reader, writer)


def staged_sources(module, args):
    base = "https://raw.githubusercontent.com/EngreitzLab/scE2G/" + module.COMMIT + "/"
    specs = {"run_e2g_cv.py":("workflow/scripts/model_application/run_e2g_cv.py", module.MODULE_SHA)}
    for folder, _, checksums in module.MODELS.values():
        for name, sha in zip(module.FILES, checksums):
            rel = folder+"/"+name
            specs[rel] = ("models/"+rel, sha)
    source = args.prefix / "source"
    if source.exists() or args.check_only:
        for name, (_, sha) in specs.items():
            if module.digest(source / name) != sha:
                raise ValueError("Existing source differs from release: " + name + ". Restore the pinned source in a new prefix.")
        return
    with tempfile.TemporaryDirectory(dir=args.prefix) as tmp:
        work = Path(tmp) / "source"
        for name, (upstream, sha) in specs.items():
            dest = work / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            if args.source_cache:
                shutil.copyfile(args.source_cache / name, dest)
            else:
                fetch(base+upstream, dest)
            if module.digest(dest) != sha:
                raise ValueError("Unexpected upstream source or model digest: " + name)
        work.rename(source)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    prefix = Path.home() / ".local/opt/omicsmatic/sce2g/1.3.0"
    parser.add_argument("--prefix", type=Path, default=prefix)
    parser.add_argument("--base-python", type=Path, default=Path(sys.executable))
    parser.add_argument("--wheel", type=Path, help="Verified local CPython 3.8 Linux wheel, for offline installation.")
    parser.add_argument("--source-cache", type=Path, help="Local exact original source and model directories, for offline installation.")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--bridge", type=Path, help="Packaged bridge source; otherwise use its repository location.")
    args = parser.parse_args()
    if args.bridge is None:
        args.bridge = (Path(__file__).resolve().parent / "../../../src/main/resources/org/jlinalg/omics/sce2g/score_original.py").resolve()
    module = bridge_at(args.bridge)
    args.prefix = args.prefix.expanduser().absolute()
    base = args.base_python.expanduser().absolute()
    binary, library = args.prefix / "bin/python", args.prefix / "library"
    if not args.check_only:
        if platform.system() != "Linux" or platform.machine() not in ("x86_64","amd64"):
            raise ValueError("Use the Linux x86-64 Python 3.8 recipe, or supply a compatible --python with scikit-learn 1.2.1 to the CLI.")
        versions = json.loads(subprocess.check_output([str(base), "-c", CHECK], text=True))
        if not versions["python"].startswith("3.8.") or any(versions[k] != v for k,v in BASE.items()):
            raise ValueError("Use a Python 3.8 base with the dependencies in ORIGINAL.md. The setup leaves this base untouched.")
        args.prefix.mkdir(exist_ok=True, parents=True)
        if not library.exists():
            with tempfile.TemporaryDirectory(dir=args.prefix) as tmp:
                tmp = Path(tmp)
                wheel = tmp/WHEEL
                if args.wheel:
                    shutil.copyfile(args.wheel, wheel)
                else:
                    fetch(WHEEL_URL, wheel)
                if module.digest(wheel) != WHEEL_SHA:
                    raise ValueError("Wheel SHA256 differs from the Python Package Index release.")
                subprocess.run([str(base), "-m","pip","install","--no-index","--no-deps","--no-compile",
                                "--target",str(tmp/"library"),str(wheel)], check=True)
                (tmp/"library").rename(library)
        if not binary.exists():
            binary.parent.mkdir(exist_ok=True)
            with binary.open("x") as handle:
                handle.write("#!/bin/sh\nexport PYTHONNOUSERSITE=1\nexport PYTHONPATH="+shlex.quote(str(library))+
                             "\nexec "+shlex.quote(str(base))+' "$@"\n')
            binary.chmod(0o700)
    staged_sources(module,args)
    versions = json.loads(subprocess.check_output([str(binary), "-c", CHECK], text=True))
    if any(versions[k] != v for k,v in BASE.items()):
        raise ValueError("Existing runtime numerical libraries differ from the qualified base.")
    sklearn = subprocess.check_output([str(binary),"-c","import sklearn;print(sklearn.__version__)"], text=True).strip()
    if sklearn != "1.2.1":
        raise ValueError("Expected scikit-learn 1.2.1; restore the documented private Python environment.")
    print(json.dumps({"original_commit":module.COMMIT,"source_models_verified":2,"scikit-learn":sklearn,
                      "versions":versions,"python":str(binary),"reference":str(args.prefix/"source")},indent=2))


if __name__=="__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit("Setup/check failed: "+str(error)+". Review ORIGINAL.md and supply a suitable runtime or use sce2g score.")
