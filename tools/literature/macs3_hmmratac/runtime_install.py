"""Install or verify the original MACS3 3.0.3 HMMRATAC qualification environment."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.request


LOCK = Path(__file__).with_name("runtime_lock.json")


def verify(env, packages):
    python = env / "bin/python"
    probe = (
        "from importlib.metadata import version; import json,sys;"
        " print(json.dumps({n:version(n) for n in sys.argv[1:]}))"
    )
    versions = json.loads(subprocess.check_output([python, "-c", probe, *packages], text=True))
    if versions != packages:
        raise ValueError(f"Runtime package versions differ from the lock: {versions}")
    exe = env / "bin/macs3"
    reported = subprocess.check_output([exe, "--version"], text=True).strip()
    helptext = subprocess.check_output([exe, "hmmratac", "--help"], text=True)
    if reported != "macs3 3.0.3" or "--modelonly" not in helptext or "--hmm-type" not in helptext:
        raise ValueError("The runtime does not expose the expected MACS3 3.0.3 hmmratac command")
    print(json.dumps({"status": "PASS", "reported_version": reported, "packages": versions,
                      "source": json.loads(LOCK.read_text())["source_commit"]}, indent=2))


def fetch(item, scratch):
    url = item["url"]
    archive = scratch / url.rsplit("/", 1)[-1]
    with urllib.request.urlopen(url, timeout=120) as response, archive.open("xb") as output:
        shutil.copyfileobj(response, output)
    with archive.open("rb") as data:
        actual = hashlib.file_digest(data, "sha256").hexdigest()
    if actual != item["sha256"]:
        raise ValueError(f"Incorrect SHA-256 for {archive.name}")
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--env", type=Path, required=True, help="new private venv, or existing venv with --verify")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    env = args.env.resolve()
    items = json.loads(LOCK.read_text())["distributions"]
    packages = {row["name"]: row["version"] for row in items}
    if args.verify:
        verify(env, packages)
        return 0

    if (sys.platform != "linux" or platform.machine() != "x86_64" or
            platform.python_implementation() != "CPython" or sys.version_info[:2] != (3, 12)):
        print("SKIP3: this binary dependency lock requires CPython 3.12 on Linux x86_64. "
              "Use a matching host or supply a separately installed original macs3 3.0.3.", file=sys.stderr)
        return 3
    if env.exists():
        raise ValueError(f"Directory already exists: {env}. Choose a new environment or use --verify.")
    env.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="macs3-build-", dir=env.parent) as stage:
        scratch = Path(stage)
        archives = [fetch(item, scratch) for item in items]
        subprocess.run([sys.executable, "-m", "venv", "--without-pip", env], check=True)
        python = env / "bin/python"
        flags = ["install", "--no-index", "--no-deps", "--no-build-isolation"]
        child_env = {**os.environ, "TMPDIR": str(scratch), "PIP_NO_CACHE_DIR": "1",
                     "PYTHONNOUSERSITE": "1", "PIP_DISABLE_PIP_VERSION_CHECK": "1"}
        wheels = [archive for archive in archives if archive.suffix == ".whl"]
        subprocess.run([sys.executable, "-m", "pip", "--python", python, *flags, *wheels],
                       check=True, env=child_env)
        for source in (archive for archive in archives if archive.suffix != ".whl"):
            subprocess.run([python, "-m", "pip", *flags, source], check=True, env=child_env)
    verify(env, packages)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print("FAIL2:", exc, file=sys.stderr)
        sys.exit(2)
