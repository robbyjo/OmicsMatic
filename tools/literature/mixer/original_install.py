"""Deploy selected unmodified scientific programs from the author's 2022 MiXeR image without root."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import subprocess

SHA = "93b225aac7bc17de0b59f27dbb5e5203fcf933e507b63ef9d336c9d022f53ade"
SHA_COMMIT = "ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b"
SIF_OFFSET = 45056
IMAGE_URL = "https://media.githubusercontent.com/media/comorment/mixer/4960c85cb2a43e499b616dc16178becfe48203f8/singularity/mixer.sif"
PACKAGES = ("numpy","pandas","scipy","numdifftools","matplotlib","mpl_toolkits","cycler","kiwisolver","pyparsing",
            "packaging","six","dateutil","pytz","pillow","pil","seaborn","certifi","statsmodels","patsy","matplotlib_venn",
            "importlib_metadata","zipp","setuptools","pkg_resources","future","tomli","fonttools","threadpoolctl","bottleneck",
            "numexpr","mkl","pywavelets","pywt","mpmath","simplejson")


def sha(path, alg="sha256"):
    with path.open("rb") as f:
        return hashlib.file_digest(f,alg).hexdigest()


def required(name):
    if name in {"bin/simu_linux","bin/plink2","usr/local/bin/python3.8","tools/mixer/LICENSE","tools/mixer/src/build/lib/libbgmg.so"}:
        return True
    if name.startswith("tools/boost_1_69_0/stage/lib/") and ".so" in name:
        return True
    if name.startswith("tools/mixer/precimed/"):
        return "__pycache__" not in name and (name.endswith(".py") or name.endswith(".md"))
    if not name.startswith("usr/local/lib/"):
        return False
    lib=name[len("usr/local/lib/"):]
    if "/" not in lib:
        return ".so" in lib
    if not lib.startswith("python3.8/"):
        return False
    sub=lib[len("python3.8/"):]
    if "/test/" in sub or "/tests/" in sub or "__pycache__" in sub or sub.endswith(".pyc"):
        return False
    if not sub.startswith("site-packages/"):
        return True
    pkg=sub[len("site-packages/"):].partition("/")[0].lower()
    return any(pkg==p or pkg.startswith((p+"-",p+".",p+"_")) for p in PACKAGES)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sif",type=Path,required=True)
    ap.add_argument("--runtime",type=Path,required=True)
    ap.add_argument("--work",type=Path,required=True)
    a=ap.parse_args();img=a.sif.resolve(strict=True);root=a.runtime.expanduser().absolute();work=a.work.absolute()
    if img.stat().st_size!=1852837888 or sha(img)!=SHA or sha(img,"md5")!="7e233fdc91e9de1f89cb579af3809752":
        raise ValueError("Original source image differs")
    raw=subprocess.check_output(["unsquashfs","-o",str(SIF_OFFSET),"-cat",str(img),"tools/mixer/.git/refs/heads/master"],text=True)
    if raw.strip()!=SHA_COMMIT:raise ValueError("Unexpected embedded checkout")
    work.mkdir(parents=True,exist_ok=False);root.mkdir(parents=True,exist_ok=False)
    listing=subprocess.check_output(["unsquashfs","-o",str(SIF_OFFSET),"-ll",str(img)],text=True).splitlines()
    files=[]
    for row in listing:
        if not row.startswith(("-","l")) or "squashfs-root/" not in row:continue
        member=row.split("squashfs-root/",1)[1].split(" -> ",1)[0]
        if required(member): files.append(member)
    listing_path=work/"selected-members.txt";listing_path.write_text("\n".join(files)+"\n")
    selected=root/"image"
    subprocess.run(["unsquashfs","-q","-no-progress","-processors","4","-o",str(SIF_OFFSET),"-d",str(selected),
                    "-ef",str(listing_path),str(img)],check=True)
    (root/"precimed").symlink_to("image/tools/mixer/precimed",target_is_directory=True)
    (root/"lib").mkdir();(root/"bin").mkdir()
    (root/"lib/libbgmg.so").symlink_to("../image/tools/mixer/src/build/lib/libbgmg.so")
    for cmd in ("simu_linux","plink2"):(root/"bin"/cmd).symlink_to("../image/bin/"+cmd)
    launcher=root/"bin/python"
    launcher.write_text("""#!/bin/sh
set -eu
runtime_dir="$(CDPATH= cd -- "$(dirname "$0")/.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export PYTHONHOME="$runtime_dir/image/usr/local"
export LD_LIBRARY_PATH="$runtime_dir/image/tools/boost_1_69_0/stage/lib:$PYTHONHOME/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
exec "$PYTHONHOME/bin/python3.8" "$@"
""")
    launcher.chmod(0o755)
    python_versions=subprocess.check_output([str(launcher),"-c","import numpy,scipy,pandas,numdifftools,platform,json; print(json.dumps(dict(python=platform.python_version(),numpy=numpy.__version__,scipy=scipy.__version__,pandas=pandas.__version__,numdifftools=numdifftools.__version__)))"],text=True)
    cli=root/"precimed/mixer.py";fig=root/"precimed/mixer_figures.py"
    for f in (cli,fig):subprocess.run([str(launcher),str(f),"--help"],stdout=subprocess.DEVNULL,check=True)
    entryfiles=[cli,fig,root/"lib/libbgmg.so",root/"bin/plink2",root/"bin/simu_linux",selected/"usr/local/bin/python3.8",*sorted((root/"precimed/mixer").glob("*.py"))]
    receipt=dict(status="PASS",wrapper_commit="4960c85cb2a43e499b616dc16178becfe48203f8",runtime_commit=SHA_COMMIT,
                 image_url=IMAGE_URL,image_sha256=SHA,image_md5="7e233fdc91e9de1f89cb579af3809752",image_bytes=img.stat().st_size,
                 package_versions=json.loads(python_versions),programs={str(f.relative_to(root)):sha(f) for f in entryfiles},
                 runtime=str(root),extracted_files=len(files),squashfs_offset=SIF_OFFSET)
    (work/"runtime.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
