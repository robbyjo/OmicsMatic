#!/usr/bin/env python3
"""Check build headers; opt in explicitly to permitted ephemeral Ubuntu installs."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--allow-system-install", action="store_true")
    args = parser.parse_args()
    root = Path(args.out).absolute()
    root.mkdir()
    packages = ["build-essential", "zlib1g-dev", "libbz2-dev", "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev"]
    try:
        if sys.platform != "linux" or shutil.which("dpkg-query") is None:
            raise RuntimeError("Use a permitted Ubuntu/Debian build environment; never enable local WSL")
        before = {}
        for package in packages:
            result = subprocess.run(["dpkg-query", "-W", "-f=${Status}", package], capture_output=True, text=True, check=False)
            before[package] = result.returncode == 0 and result.stdout.strip() == "install ok installed"
        missing = [key for key, installed in before.items() if not installed]
        (root / "INSTALL-PLAN.json").write_text(json.dumps({"existing_packages": before, "missing_packages": missing,
            "install_authorized_by_cli": args.allow_system_install, "analysis_performed": False,
            "scope": "Build development headers only in the explicitly permitted current Ubuntu/Debian host"}, indent=2) + "\n")
        print("BUILD PREREQUISITE PLAN: " + json.dumps({"missing": missing, "install_authorized": args.allow_system_install}), flush=True)
        if missing:
            if not args.allow_system_install or shutil.which("sudo") is None:
                raise RuntimeError("Required development packages unavailable. Skip analysis; ask administrator for: " + " ".join(missing))
            commands = [["sudo", "-n", "apt-get", "update"],
                        ["sudo", "-n", "env", "DEBIAN_FRONTEND=noninteractive", "apt-get", "install", "--no-install-recommends", "-y", *missing]]
            for index, command in enumerate(commands):
                with (root / ("install-%d.stdout" % index)).open("xb") as stdout, (root / ("install-%d.stderr" % index)).open("xb") as stderr:
                    result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600, check=False)
                if result.returncode:
                    raise RuntimeError("Installation unavailable/forbidden or failed. Skip dependent analysis; inspect install logs and ask administrator for exact development packages")
        result = subprocess.run(["dpkg-query", "-W", "-f=${Package}\t${Version}\t${Architecture}\n"], capture_output=True, check=True)
        (root / "INSTALLED-PACKAGES.tsv").write_bytes(result.stdout)
        (root / "COMPLETED.json").write_text(json.dumps({"status": "BUILD_PREREQUISITES_READY", "installed_now": missing,
            "image_os": os.environ.get("ImageOS"), "image_version": os.environ.get("ImageVersion"), "analysis_performed": False}, indent=2) + "\n")
        return 0
    except Exception as error:
        message = "SKIP3 - ANALYSIS SKIPPED: " + str(error)
        (root / "FAILURE.json").write_text(json.dumps({"status": "SKIP3", "cause": str(error),
            "required_action": "Inspect setup logs; request permitted compiler/development packages from administrator. Never disable compression support or patch upstream to bypass missing dependencies."}, indent=2) + "\n")
        print(message, file=sys.stderr)
        return 3


if __name__ == "__main__":
    sys.exit(main())
