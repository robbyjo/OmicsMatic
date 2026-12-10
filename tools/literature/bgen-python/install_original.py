#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the digest-pinned original Python bgen wheel in a new local environment."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import urllib.request

PINS = {
    "1.6.1": ("5e07c99f4b2f1bca2a21c631005691e97cc2b03eddcb483f0b4f8b82cc959201",
              "ad0e1aaa3b06dc9e3fe37a2049b0cba425c966f9ee4e6457e9f8432da9494117"),
    "1.6.3": ("6de0a2a3a8abdcd28e4400a93ed47ad800e9ec7191110ed1abeec786bb230a4d",
              "a40e972f9d8c949996852c1574ae06ba7273cd1b98d8c6e4a422cf7cee0c1220"),
    "1.11.0": ("5f5aa05e2f462527f79f66523019c60b2654376fbea79b8a0d02b0577cbc77ef",
               "a29389845ed2d135e0f2d4e197c503ee3261e0272f830c2ea8b19dce91438b4c"),
}


def install():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=PINS, required=True)
    parser.add_argument("--venv", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable, help="64-bit CPython 3.12")
    parser.add_argument("--uv", help="Optional uv executable for systems without ensurepip")
    parser.add_argument("--wheel", type=Path, help="Optional cached wheel, SHA-256 checked")
    args = parser.parse_args()
    target = args.venv.expanduser().absolute()
    if target.exists():
        raise ValueError(f"Choose a new --venv directory. Already exists: {target}")
    system = platform.system()
    if system not in ("Windows","Linux") or platform.machine().lower() not in ("x86_64","amd64"):
        raise ValueError("This installer pins x86-64 Windows and Linux wheels. On other platforms supply your own installation with --python")
    ident = subprocess.check_output([args.python,"-I","-c",
        "import sys; print(sys.implementation.name,sys.version_info.major,sys.version_info.minor,sys.maxsize.bit_length()+1)"],text=True).strip()
    if ident != "cpython 3 12 64":
        raise ValueError("Supply 64-bit CPython 3.12 with --python")
    expected = PINS[args.version][system=="Windows"]
    with tempfile.TemporaryDirectory(prefix="bgen-install-") as stage:
        if args.wheel:
            wheel = args.wheel.resolve(strict=True)
        else:
            with urllib.request.urlopen(f"https://pypi.org/pypi/bgen/{args.version}/json",timeout=60) as body:
                files = json.load(body)["urls"]
            release = next(x for x in files if x["digests"]["sha256"] == expected)
            wheel = Path(stage)/release["filename"]
            with urllib.request.urlopen(release["url"],timeout=120) as body:
                wheel.write_bytes(body.read())
        if hashlib.sha256(wheel.read_bytes()).hexdigest() != expected:
            raise ValueError("Wheel has the wrong SHA-256 for this platform and release")
        target.parent.mkdir(parents=True,exist_ok=True)
        target.mkdir()
        env = os.environ.copy()
        env.update(UV_CACHE_DIR=str(Path(stage)/"cache"),PIP_NO_CACHE_DIR="1",PIP_DISABLE_PIP_VERSION_CHECK="1")
        def call(cmd):
            subprocess.run([str(x) for x in cmd],check=True,env=env)
        if args.uv:
            call([args.uv,"venv","--python",args.python,target])
        else:
            call([args.python,"-m","venv",target])
        interpreter = target/("Scripts/python.exe" if system=="Windows" else "bin/python")
        dep = ["numpy==1.26.4","zstandard==0.23.0",wheel]
        if args.uv:
            call([args.uv,"pip","install","--python",interpreter,"--only-binary",":all:",*dep])
        else:
            call([interpreter,"-I","-m","pip","install","--only-binary=:all:",*dep])
        call([interpreter,"-I","-B","-c",
              "import sys,numpy,zstandard; from bgen import BgenReader,BgenWriter; from importlib.metadata import version; assert version('bgen')==sys.argv[1]; print('Verified original bgen', version('bgen'))",args.version])
        print(f"Use --python {interpreter} --require-version {args.version}")


if __name__ == "__main__":
    try:
        install()
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. Original bgen installation unavailable. {exc}. Supply an existing installation with --python or retry in a new local directory.",file=sys.stderr)
        sys.exit(3)
