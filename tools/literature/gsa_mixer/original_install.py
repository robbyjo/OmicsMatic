"""Deploy the original release's unmodified MiXeR Python and shared libraries privately."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

SHA = "1cb86a9f1ab073443aabae6d6fcaeea79637d36f08cf7bb9474752e0d925fd28"
REV = "ab28c098d5394b1c95c0f3494915da4e825e0d3e"
OFFSET = 40960
PACKAGES = ("numpy", "pandas", "scipy", "numdifftools", "matplotlib", "mpl_toolkits", "cycler", "kiwisolver",
            "pyparsing", "packaging", "six", "dateutil", "pytz", "pillow", "pil", "seaborn", "certifi",
            "statsmodels", "patsy", "matplotlib_venn", "importlib_metadata", "zipp", "setuptools", "pkg_resources",
            "future", "tomli", "fonttools", "threadpoolctl", "bottleneck", "numexpr", "mkl", "pywavelets",
            "pywt", "mpmath", "simplejson", "intervaltree", "sortedcontainers", "psutil", "sklearn", "scikit_learn",
            "joblib", "openpyxl", "et_xmlfile", "semantic_version", "pyyaml", "yaml", "typing_extensions",
            "more_itertools", "unicodedata2", "contourpy")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def select(name):
    if name in {"usr/local/bin/python3.10", "tools/mixer/src/build/lib/libbgmg.so"}:
        return True
    if name.startswith("tools/boost_1_69_0/stage/lib/") and ".so" in name:
        return True
    if name.startswith("tools/mixer/precimed/"):
        return name.endswith(".py") and "/mixer-test/" not in name
    if not name.startswith("usr/local/lib/"):
        return False
    lib=name[len("usr/local/lib/"):]
    if "/" not in lib:
        return ".so" in lib
    if not lib.startswith("python3.10/"):
        return False
    sub=lib[len("python3.10/"):]
    if "/test/" in sub or "/tests/" in sub or "__pycache__" in sub or sub.endswith(".pyc"):
        return False
    if not sub.startswith("site-packages/"):
        return True
    pkg=sub[len("site-packages/"):].partition("/")[0].lower()
    return any(pkg == p or pkg.startswith((p + "-", p + ".", p + "_")) for p in PACKAGES)


def deploy(image, root, work):
    if image.stat().st_size != 1751764992 or sha(image) != SHA:
        raise ValueError("Original SIF digest mismatch")
    with image.open("rb") as f:
        f.seek(OFFSET)
        if f.read(4) != b"hsqs":
            raise ValueError("Unexpected original image layout")
    work.mkdir(parents=True,exist_ok=False)
    root.mkdir(parents=True,exist_ok=False)
    listing=subprocess.check_output(["unsquashfs","-o",str(OFFSET),"-ll",str(image)],text=True).splitlines()
    members=[]
    for row in listing:
        if row.startswith(("-","l")) and "squashfs-root/" in row:
            name=row.split("squashfs-root/",1)[1].split(" -> ",1)[0]
            if select(name):
                members.append(name)
    selected=work/"selected-members.txt"
    selected.write_text("\n".join(members)+"\n")
    subprocess.run(["unsquashfs","-q","-no-progress","-processors","4","-o",str(OFFSET),"-d",str(root/"image"),
                    "-ef",str(selected),str(image)],check=True)
    (root/"precimed").symlink_to("image/tools/mixer/precimed",target_is_directory=True)
    (root/"lib").mkdir()
    (root/"lib/libbgmg.so").symlink_to("../image/tools/mixer/src/build/lib/libbgmg.so")
    (root/"bin").mkdir()
    python=root/"bin/python"
    python.write_text("""#!/bin/sh
set -eu
runtime_dir="$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONHOME="$runtime_dir/image/usr/local"
export LD_LIBRARY_PATH="$runtime_dir/image/tools/boost_1_69_0/stage/lib:$PYTHONHOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
exec "$PYTHONHOME/bin/python3.10" "$@"
""")
    python.chmod(0o755)
    verify(root, work, len(members))


def verify(root, work, count):
    python=root/"bin/python"
    versions=subprocess.check_output([str(python),"-c","import numpy,scipy,pandas,numdifftools,intervaltree,platform,json; print(json.dumps(dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,pandas=pandas.__version__,numdifftools=numdifftools.__version__)))"],text=True)
    cli=root/"precimed/mixer.py"
    subprocess.run([str(python),str(cli),"plsa","--help"],check=True,stdout=subprocess.DEVNULL)
    subprocess.run([str(python),"-c","import ctypes,sys; ctypes.CDLL(sys.argv[1])",str(root/"lib/libbgmg.so")],check=True)
    programs=[cli,root/"precimed/mixer_figures.py",root/"lib/libbgmg.so",root/"image/usr/local/bin/python3.10",python,
              *sorted((root/"precimed/mixer").glob("*.py"))]
    data=dict(status="PASS",release="2.1.1",source_commit=REV,container="ghcr.io/precimed/gsa-mixer_sif:2.1.1",
              manifest_sha256="40044493c0939aa983f3740991ecc5c59c2f81274bb15ed2d97fea44a0a9fbc3",
              image_sha256=SHA,image_bytes=1751764992,squashfs_offset=OFFSET,extracted_files=count,
              package_versions=json.loads(versions),runtime=str(root),programs={str(f.relative_to(root)):sha(f) for f in programs})
    (work/"ORIGINAL-RUNTIME.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sif",type=Path,required=True)
    ap.add_argument("--runtime",type=Path,required=True)
    ap.add_argument("--work",type=Path,required=True)
    a=ap.parse_args()
    deploy(a.sif.resolve(strict=True),a.runtime.expanduser().absolute(),a.work.absolute())
