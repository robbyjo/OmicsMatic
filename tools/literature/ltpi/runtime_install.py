#!/usr/bin/env python3
"""Install the study-deposited LTPI 1.0 and its verified Linux x86_64 CPython 3.12 wheels."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

MANIFEST = "ec437f1aedfc80b9abc120b1944c6daa918e0078efc0c8a8d84e57ae20f0af0a"


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(url, dest):
    with urllib.request.urlopen(url, timeout=120) as r, dest.open("xb") as w:
        shutil.copyfileobj(r, w)


def verify(path, row):
    if path.stat().st_size != row["bytes"] or digest(path) != row["sha256"]:
        raise ValueError(f"Unexpected size or SHA-256 for {path.name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix", required=True, type=Path, help="new private installation")
    ap.add_argument("--references", type=Path, help="published docs/literature/ltpi/ORIGINAL-REFERENCES.json")
    ap.add_argument("--source-archive", type=Path, help="verified LTPI-main.zip for offline installation")
    ap.add_argument("--wheel-bundle", type=Path, help="verified CPython 3.12 Linux x86_64 wheel ZIP")
    ap.add_argument("--download", action="store_true", help="download missing archives/wheels from Zenodo/PyPI")
    a = ap.parse_args()
    if sys.version_info[:2] != (3, 12) or platform.system() != "Linux" or platform.machine() != "x86_64":
        ap.error("Use a CPython 3.12 Linux x86_64 interpreter with pip")
    if not a.download and not (a.source_archive and a.wheel_bundle):
        ap.error("Provide both local archives or allow --download")
    refs = a.references or next((r for d in Path(__file__).resolve().parents
                                 if (r := d / "docs/literature/ltpi/ORIGINAL-REFERENCES.json").is_file()), None)
    if not refs or not refs.is_file() or digest(refs) != MANIFEST:
        ap.error("Supply the checked ORIGINAL-REFERENCES.json using --references")
    records = json.loads(refs.read_text())
    files = {r["file"]: r for r in records["objects"]}
    prefix = a.prefix.resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.mkdir(exist_ok=False)
    try:
        with tempfile.TemporaryDirectory(dir=prefix, prefix=".download-") as tmp:
            temp = Path(tmp)
            source = a.source_archive or temp / "LTPI-main.zip"
            if not a.source_archive:
                fetch(files["LTPI-main.zip"]["source"], source)
            verify(source, files["LTPI-main.zip"])
            target = prefix / "source"
            target.mkdir()
            with zipfile.ZipFile(source) as z:
                for item in z.infolist():
                    parts = Path(item.filename).parts
                    if not parts or parts[0] != "LTPI-main" or ".." in parts or "__pycache__" in parts or item.is_dir():
                        continue
                    out = target.joinpath(*parts[1:])
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with z.open(item) as src, out.open("xb") as writer:
                        shutil.copyfileobj(src, writer)
            for key, sha in records["production_source"].items():
                if digest(target / key) != sha:
                    raise ValueError("Release file differed: " + key)
            wheels = temp / "wheels"
            wheels.mkdir()
            if a.wheel_bundle:
                verify(a.wheel_bundle, files["cpython312-linux-x86_64-wheels.zip"])
                with zipfile.ZipFile(a.wheel_bundle) as z:
                    for row in records["wheels"]:
                        with z.open(row["file"]) as src, (wheels / row["file"]).open("xb") as writer:
                            shutil.copyfileobj(src, writer)
            else:
                for row in records["wheels"]:
                    fetch(row["url"], wheels / row["file"])
            all_wheels = []
            for row in records["wheels"]:
                w = wheels / row["file"]
                verify(w, row)
                all_wheels.append(str(w))
            venv = prefix / "py"
            subprocess.run([sys.executable, "-m", "venv", "--without-pip", str(venv)], check=True)
            python = venv / "bin/python"
            subprocess.run([sys.executable, "-m", "pip", "--python", str(python), "install", "--no-cache-dir",
                            "--disable-pip-version-check", "--no-index", "--no-deps", *all_wheels], check=True)
            # The original launcher expects its sibling framework directory on Python's script path.
            subprocess.run([str(python), "-B", str(target / "LTPI.py"), "--help"], check=True, cwd=target,
                           stdout=subprocess.DEVNULL)
            versions = subprocess.check_output([str(python), "-I", "-c",
                "import sys,numpy,pandas,scipy,numba,sklearn;print(sys.version.split()[0],numpy.__version__,"
                "pandas.__version__,scipy.__version__,numba.__version__,sklearn.__version__)"], text=True).strip()
            (prefix / "install.json").write_text(json.dumps({"status": "PASS", "release": "1.0",
                "source_sha256": files["LTPI-main.zip"]["sha256"], "wheels": len(all_wheels),
                "python_numpy_pandas_scipy_numba_sklearn": versions, "help_exit": 0}, indent=2) + "\n")
        print(f"Use --source-dir {target} --python {python}")
    except BaseException:
        shutil.rmtree(prefix)
        raise


if __name__ == "__main__":
    main()
