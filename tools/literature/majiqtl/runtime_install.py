"""Set up the pinned CPython 3.9 MAJIQTL numerical dependencies on x86-64 Linux."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
import zipfile


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() if hasattr(hashlib, "file_digest") else _digest(stream)


def _digest(stream):
    h = hashlib.sha256()
    for block in iter(lambda: stream.read(1048576), b""):
        h.update(block)
    return h.hexdigest()


def restore_conda(artifact, target):
    count = 0
    prefix = ("lib", "python3.9", "site-packages")
    with tarfile.open(artifact) as archive:
        for member in archive:
            parts = PurePosixPath(member.name).parts
            if parts[:3] != prefix or len(parts) < 5:
                continue
            if parts[3] not in ("sklearn", "scikit_learn-0.23.2.dist-info"):
                continue
            if member.isdir():
                continue
            if ".." in parts or not member.isfile():
                raise ValueError("Unexpected conda package member " + member.name)
            dest = target.joinpath(*parts[3:])
            dest.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as source, dest.open("xb") as out:
                shutil.copyfileobj(source, out)
            count += 1
    if not count:
        raise ValueError("No scikit-learn package files in the validated conda archive")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--python", required=True, help="existing Linux x86_64 CPython 3.9 executable")
    parser.add_argument("--prefix", required=True, type=Path, help="new private virtual environment")
    parser.add_argument("--lock", type=Path, default=Path(__file__).with_name("runtime_lock.json"))
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--archives", type=Path, help="directory of individual locked files or original dependency ZIP")
    sources.add_argument("--download", action="store_true", help="obtain and hash-check each public dependency")
    args = parser.parse_args()
    prefix = args.prefix.absolute()
    if prefix.exists() or prefix.is_symlink():
        raise ValueError("--prefix must be a new directory")
    check = "import platform,sys;print(sys.implementation.name,platform.system(),platform.machine(),*sys.version_info[:2])"
    if subprocess.check_output([args.python,"-c",check],text=True).strip() != "cpython Linux x86_64 3 9":
        raise ValueError("Supply a Linux x86_64 CPython 3.9 interpreter (see ORIGINAL-REFERENCES.json)")
    packages = json.loads(args.lock.read_text())["packages"]
    with tempfile.TemporaryDirectory(prefix="majiqtl-deps-") as temp:
        stage = Path(temp)
        for row in packages:
            name = row["file"]
            if Path(name).name != name:
                raise ValueError("Invalid filename in lock")
            path = stage / name
            if args.download:
                with urllib.request.urlopen(row["url"],timeout=180) as source, path.open("xb") as out:
                    shutil.copyfileobj(source,out)
            elif args.archives.is_dir():
                shutil.copyfile(args.archives / name, path)
            else:
                with zipfile.ZipFile(args.archives) as archive, archive.open(name) as source, path.open("xb") as out:
                    shutil.copyfileobj(source,out)
            if path.stat().st_size != row["bytes"] or digest(path) != row["sha256"]:
                raise ValueError("Dependency integrity check failed for " + name)
        prefix.mkdir(parents=True)
        try:
            subprocess.run([args.python,"-m","venv",str(prefix)],check=True)
            python = str(prefix / "bin" / "python")
            wheels = [str(stage / row["file"]) for row in packages if row["type"]=="wheel"]
            subprocess.run([python,"-m","pip","--disable-pip-version-check","install","--no-index","--no-deps",*wheels],check=True)
            site = Path(subprocess.check_output([python,"-c","import sysconfig;print(sysconfig.get_path('purelib'))"],text=True).strip())
            if prefix not in site.parents:
                raise ValueError("Unexpected virtual environment destination")
            artifact = next(row for row in packages if row["type"]=="conda")
            restore_conda(stage / artifact["file"], site)
            probe = "import cyvcf2,numpy,pandas,pysam,scipy,sklearn,statsmodels.api;from sklearn.gaussian_process import GaussianProcessRegressor;print(sklearn.__version__)"
            if subprocess.check_output([python,"-I","-c",probe],text=True).strip() != "0.23.2":
                raise ValueError("Fresh Gaussian-process dependency check failed")
        except BaseException:
            shutil.rmtree(prefix)
            raise
    print("Ready:", python)


if __name__=="__main__":
    main()
