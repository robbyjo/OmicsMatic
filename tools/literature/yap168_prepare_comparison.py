#!/usr/bin/env python3
"""Separate, explicitly permitted original YAP read-splitting comparison setup.

Linux CPython3.8 only; no system Python changes. Every wheel/archive is pinned.
This prepares real dependencies and complete original sources, not an analysis.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import platform
import shutil
import subprocess
import sys
import tarfile
import traceback
import urllib.request
import urllib.error
import venv
import zipfile

ROOT = Path(__file__).resolve().parents[2]
RESOURCE = ROOT / "src/main/resources/org/jlinalg/omics/yap168"


class Unavailable(Exception):
    pass


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def pin(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return {"bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def obtain(spec, downloads, offline, allow):
    destination = downloads / spec["filename"]
    if offline is not None and (offline / spec["filename"]).is_file():
        shutil.copyfile(offline / spec["filename"], destination)
    elif not allow:
        raise Unavailable("Download forbidden/missing offline file: " + spec["filename"])
    else:
        try:
            request = urllib.request.Request(spec["url"], headers={"User-Agent": "OmicsMatic-YAP-source-comparison"})
            with urllib.request.urlopen(request, timeout=60) as response, destination.open("xb") as stream:
                count = 0
                while True:
                    block = response.read(1048576)
                    if not block:
                        break
                    count += len(block)
                    if count > spec["bytes"]:
                        raise ValueError("Original complete download exceeds pinned size: " + spec["filename"])
                    stream.write(block)
        except (urllib.error.URLError, TimeoutError) as error:
            raise Unavailable("Original download unavailable; supply exact permitted offline files: " + str(error)) from error
    if pin(destination) != {key: spec[key] for key in ("bytes", "sha256")}:
        raise ValueError("Original download bytes/hash differ: " + spec["filename"])
    return destination


def unpack(archive, destination, spec):
    destination.mkdir()
    prefix = spec["archive_root"] + "/"
    def target(name):
        if name.rstrip("/") == spec["archive_root"]:
            return None
        if not name.startswith(prefix):
            raise ValueError("Unexpected original archive root")
        relative = PurePosixPath(name[len(prefix):])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Original archive path escapes private root")
        return destination.joinpath(*relative.parts)
    directories = []
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as source:
            for entry in source.infolist():
                out = target(entry.filename)
                if out is None:
                    continue
                mode = (entry.external_attr >> 16) & 0o777
                if (entry.external_attr >> 16) & 0o170000 == 0o120000:
                    raise ValueError("Original archive link is not allowed")
                if entry.is_dir():
                    out.mkdir(parents=True, exist_ok=True)
                    directories.append((out, mode))
                else:
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with source.open(entry) as input_stream, out.open("xb") as output_stream:
                        shutil.copyfileobj(input_stream, output_stream)
                    out.chmod(mode)
    else:
        with tarfile.open(archive) as source:
            for entry in source:
                out = target(entry.name)
                if out is None:
                    continue
                if entry.isdir():
                    out.mkdir(parents=True, exist_ok=True)
                    directories.append((out, entry.mode & 0o777))
                elif entry.isfile():
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with source.extractfile(entry) as input_stream, out.open("xb") as output_stream:
                        shutil.copyfileobj(input_stream, output_stream)
                    out.chmod(entry.mode & 0o777)
                else:
                    raise ValueError("Original archive contains a link/special entry")
    for path, mode in reversed(directories):
        path.chmod(mode)
    verify_payload(destination, spec)


def verify_payload(root, spec):
    seen = set()
    for path in root.rglob("*"):
        name = path.relative_to(root).as_posix()
        if path.is_symlink():
            raise ValueError("Unexpected original source link")
        expected = spec["payload"].get(name)
        if expected is None:
            if path.is_dir() and any(key.startswith(name + "/") for key in spec["payload"]):
                continue
            raise ValueError("Unexpected original source payload: " + name)
        if path.stat().st_mode & 0o777 != expected["mode"]:
            raise ValueError("Original source mode changed: " + name)
        if expected["kind"] == "file":
            if pin(path) != {key: expected[key] for key in ("bytes", "sha256")}:
                raise ValueError("Original source bytes/hash changed: " + name)
        elif not path.is_dir():
            raise ValueError("Original source directory differs")
        seen.add(name)
    if seen != set(spec["payload"]):
        raise ValueError("Missing complete original source payload")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--offline-directory", type=Path)
    args = parser.parse_args()
    root = None
    try:
        candidate = args.out.absolute()
        candidate.mkdir(mode=0o700)
        root = candidate
        profile = json.loads((RESOURCE / "PROFILES.json").read_text())
        public = json.loads((RESOURCE.parent / "bismark/PROFILES.json").read_text())["packages"]["bowtie2-2.4.1"]
        public = dict(public)
        public.update(public["archive"])
        public["filename"] = "bowtie2-2.4.1-linux-x86_64.zip"
        write(root / "INSTALL-PLAN.json", {"profile": profile["profile"], "scope": "Original software comparison setup only",
              "host": platform.platform(), "python": sys.version, "download_allowed": args.allow_download,
              "existing_imports": {name: importlib.util.find_spec(name) is not None for name in ("pysam", "pandas", "dnaio")},
              "strategy": "NEW isolated venv, complete pinned original packages and source; pip offline/no-deps/no-compile",
              "archives": [profile["source"]["url"], public["url"]], "wheels": profile["comparison_wheels"]})
        if sys.platform != "linux" or sys.version_info[:3] != tuple(map(int, profile["python_comparison"].split("."))) or platform.machine() != "x86_64":
            raise Unavailable("Comparison requires permitted Linux x86_64 CPython" + profile["python_comparison"] + "; keep local WSL disabled")
        downloads = root / "downloads"
        downloads.mkdir()
        source_archive = obtain(profile["source"], downloads, args.offline_directory, args.allow_download)
        public_archive = obtain(public, downloads, args.offline_directory, args.allow_download)
        wheels = [obtain(item, downloads, args.offline_directory, args.allow_download) for item in profile["comparison_wheels"]]
        source = root / "cemba-data"
        controls = root / "whole-public-package"
        unpack(source_archive, source, profile["source"])
        unpack(public_archive, controls, public)
        environment = root / "venv"
        venv.EnvBuilder(with_pip=True, symlinks=False).create(environment)
        python = environment / "bin/python"
        command = [str(python), "-B", "-m", "pip", "--isolated", "install", "--no-index", "--no-deps", "--no-compile", "--no-cache-dir"] + [str(p) for p in wheels]
        with (root / "install.stdout").open("xb") as stdout, (root / "install.stderr").open("xb") as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600, check=False)
        write(root / "INSTALL-COMMAND.json", {"argv": command, "exit_code": result.returncode})
        if result.returncode:
            raise Unavailable("Pinned isolated wheel installation failed; inspect install.stderr and supply permitted exact offline wheels")
        binding = {"profile": profile["profile"], "python": str(python), "source": str(source), "public_package": str(controls),
                   "profiles_pin": pin(RESOURCE / "PROFILES.json"), "source_archive_pin": pin(source_archive),
                   "comparison_wheels": profile["comparison_wheels"], "original_module_sha256": profile["original_module_sha256"]}
        write(root / "runtime-binding.json", binding)
        write(root / "COMPLETED.json", {"status": "ORIGINAL_YAP168_COMPARISON_SETUP_COMPLETE", "binding_pin": pin(root / "runtime-binding.json"),
              "analysis_performed": False, "native_adapter_qualified": False, "full_YAP_pipeline_qualified": False})
        print("Pinned original YAP comparison setup complete; no analysis or source qualification claimed")
        return 0
    except Exception as failure:
        code = 3 if isinstance(failure, (Unavailable, FileNotFoundError, PermissionError)) else 2
        if root is not None:
            write(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(failure)})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
            (root / "WARNINGS.md").write_text("SKIP DEPENDENT SOURCE COMPARISONS. Correct the exact dependency/integrity failure; use a NEW setup path and permitted downloads or exact offline files. No local WSL setup.\n" + str(failure) + "\n")
        print(("SKIP3 - COMPARISON ANALYSIS SKIPPED: " if code == 3 else "FAIL2 - NO COMPLETE SETUP: ") + str(failure), file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
