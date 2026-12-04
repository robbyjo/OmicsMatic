"""Restore a release-pinned Stereopy I/O environment on x86-64 Linux.

Run this installer with Python >=3.12 and pip >=22.3. Supply an existing Python
3.8 interpreter (the validated base version is 3.8.20) and a new permanent
prefix. The installed reader and GEFpy wheel are checked against the audit.
"""
import argparse
import fcntl
import hashlib
import io
import json
import os
import platform
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

DOC = (Path(__file__).parent / "../../../docs/literature/stereopy/UPSTREAM-RUNTIMES.json").resolve()


def download(url, sha256):
    with urllib.request.urlopen(url, timeout=120) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError("Downloaded artifact does not match its retained SHA-256: " + url)
    return data


def restore(args):
    if sys.version_info < (3, 12) or platform.system() != "Linux" or platform.machine() != "x86_64":
        raise ValueError("Use Python >=3.12 on x86-64 Linux to restore these Linux wheel profiles")
    base_version = subprocess.check_output([args.base_python, "-c",
                                            "import platform;print(platform.python_version())"], text=True).strip()
    if base_version != "3.8.20":
        raise ValueError("Use the qualified Python 3.8.20 interpreter for this profile")
    if args.reproduce_legacy_gefpy and args.version != "1.1.0":
        raise ValueError("The legacy GEFpy reproduction profile applies to Stereopy 1.1.0")
    key = args.version
    if key == "1.1.0" and not args.reproduce_legacy_gefpy:
        key = "1.1.0-gefpy-1.1.20"
    profile = json.loads(args.ledger.read_text(encoding="utf-8"))["profiles"][key]
    prefix = args.prefix.expanduser().resolve()
    prefix.mkdir(parents=True, exist_ok=True)
    state = prefix / ".omicsmatic-stereopy-restore.json"
    lock = prefix / ".omicsmatic-stereopy-restore.lock"
    if not state.exists() and any(p != lock for p in prefix.iterdir()):
        raise ValueError("Supply an empty target prefix dedicated to Stereopy")
    with lock.open("a") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        if state.exists():
            previous = json.loads(state.read_text())
            if previous["profile"] != key or previous["base_python"] != str(Path(args.base_python).resolve()):
                raise ValueError("The prefix is assigned to a different Stereopy profile or base Python")
            if previous["status"] == "verified":
                py = prefix / "bin/python"
                captured = prefix / "qualified-runtime.json"
                if not py.is_file() or not captured.is_file():
                    raise ValueError("Verified runtime is incomplete; restore into a fresh prefix")
                checked_profile(json.loads(captured.read_text()), profile)
                print(py)
                return
        install(args, key, prefix, state, profile)


def checked_profile(observed, profile):
    for field in ["stereopy", "python", "platform", "source_module_sha256", "packages"]:
        if observed[field] != profile[field]:
            raise ValueError("Restored environment differs in " + field)


def install(args, key, prefix, state, profile):
    identity = {"profile": key, "base_python": str(Path(args.base_python).resolve())}
    state.write_text(json.dumps(dict(identity, status="restoring")) + "\n")
    subprocess.run([args.base_python, "-m", "venv", "--without-pip", str(prefix)], check=True)
    py = prefix / "bin/python"
    pip = [sys.executable, "-m", "pip", "--python", str(py), "install", "--no-deps",
           "--disable-pip-version-check", "--no-cache-dir"]
    wheel = profile["gefpy_linux_x86_64_wheel"]
    with tempfile.TemporaryDirectory(dir=prefix) as temporary:
        wheel_file = Path(temporary) / wheel["url"].rsplit("/", 1)[1]
        wheel_file.write_bytes(download(wheel["url"], wheel["sha256"]))
        packages = [k + "==" + v for k,v in profile["packages"].items() if k.lower() not in {"gefpy","stereopy"}]
        subprocess.run(pip + packages + [str(wheel_file)], check=True)
    version = profile["stereopy"]
    metadata = "https://pypi.org/pypi/stereopy/" + version + "/json"
    with urllib.request.urlopen(metadata, timeout=60) as response:
        distributions = json.load(response)["urls"]
    archive = next(a for a in distributions if a["filename"] == "stereopy-" + version + ".tar.gz")
    digest = profile["source_archive_sha256"]
    if archive["digests"]["sha256"] != digest:
        raise ValueError("PyPI metadata and retained source artifact differ")
    target = prefix / "upstream"
    target.mkdir(exist_ok=True)
    data = download(archive["url"], digest)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as src:
        src.extractall(target, filter="data")
    root = target / ("stereopy-" + version)
    for name, sha in profile["source_module_sha256"].items():
        if hashlib.sha256((root / "stereo" / name).read_bytes()).hexdigest() != sha:
            raise ValueError("Restored Stereopy module differs: " + name)
    site = Path(subprocess.check_output([str(py), "-c", "import sysconfig;print(sysconfig.get_path('purelib'))"],
                                        text=True).strip())
    (site / "stereopy-source.pth").write_text(str(root) + "\n")
    env = os.environ.copy()
    env.update({"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","NUMBA_NUM_THREADS":"1",
                "MPLCONFIGDIR":str(prefix/"cache/matplotlib"),"NUMBA_CACHE_DIR":str(prefix/"cache/numba"),
                "PYTHONDONTWRITEBYTECODE":"1"})
    captured = prefix / "qualified-runtime.json"
    subprocess.run([str(py), "-B", str(Path(__file__).with_name("runtime_profile.py")),
                    "--out", str(captured)], env=env, check=True)
    observed = json.loads(captured.read_text())
    checked_profile(observed, profile)
    state.write_text(json.dumps(dict(identity, status="verified", interpreter=str(py))) + "\n")
    print(py)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", choices=["0.12.1","1.1.0","1.5.1"], required=True)
    p.add_argument("--base-python", required=True)
    p.add_argument("--prefix", type=Path, required=True)
    p.add_argument("--ledger", type=Path, default=DOC)
    p.add_argument("--reproduce-legacy-gefpy", action="store_true",
                   help="Restore GEFpy 1.1.1 for the documented failure controls in a separate test prefix")
    restore(p.parse_args())
