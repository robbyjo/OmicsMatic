#!/usr/bin/env python3
"""Separate opt-in installation of complete, unmodified, pinned Bismark packages.

This never installs system packages, creates WSL, or runs user analyses. The
analysis adapter must consume an already admitted runtime. GPL/Artistic notices
remain in the complete original packages; no upstream files are patched.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request
import zipfile


class Unavailable(RuntimeError):
    pass


def write_json(path, value):
    with Path(path).open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def pin(path):
    before = path.stat()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (
            after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("Input changed while hashing: " + str(path))
    return {"bytes": after.st_size, "sha256": digest.hexdigest()}


def safe_path(value):
    path = Path(value).absolute()
    if str(path) != str(path.resolve()) or not re.fullmatch(r"/[A-Za-z0-9_./-]+", str(path)):
        raise ValueError("Legacy upstream shell construction requires canonical paths without spaces or metacharacters")
    return path


def verify_payload(root, profile):
    expected = profile["payload"]
    actual = {}
    for path in root.rglob("*"):
        relative = path.relative_to(root).as_posix()
        mode = path.lstat().st_mode
        if stat.S_ISLNK(mode) or not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
            raise ValueError("Non-original payload entry: " + relative)
        entry = {"kind": "file" if path.is_file() else "directory", "mode": mode & 0o777}
        if path.is_file():
            entry.update(pin(path))
        # ZIPs can omit ancestor directory entries. Their files are still exact;
        # only implicit directories of actual declared descendants are allowed.
        if relative not in expected:
            if path.is_dir() and any(name.startswith(relative + "/") for name in expected):
                continue
            raise ValueError("Undeclared original payload entry: " + relative)
        actual[relative] = entry
    if actual != expected:
        raise ValueError("Complete original payload inventory/hash/mode mismatch: " + str(root))


def install_archive(archive, destination, profile):
    if pin(archive) != profile["archive"]:
        raise ValueError("Complete original archive bytes or SHA-256 differ")
    destination.mkdir()
    expected = profile["payload"]
    root = profile["archive_root"]
    seen = set()
    directory_modes = {}

    def member(name, kind, mode, source=None):
        name = name.rstrip("/")
        if root and name == root:
            if kind != "directory":
                raise ValueError("Non-directory archive root")
            return
        if root and not name.startswith(root + "/"):
            raise ValueError("Archive member outside original root")
        relative = name[len(root) + 1:] if root else name
        parts = PurePosixPath(relative).parts
        if not relative or ".." in parts or relative.startswith("/") or "\\" in relative or relative in seen:
            raise ValueError("Unsafe or duplicated original archive member")
        seen.add(relative)
        declaration = expected.get(relative)
        if declaration is None or declaration["kind"] != kind or declaration["mode"] != mode:
            raise ValueError("Unexpected original archive member or mode: " + relative)
        target = destination / relative
        if kind == "directory":
            target.mkdir(parents=True, exist_ok=True)
            directory_modes[target] = mode
        elif kind == "file":
            target.parent.mkdir(parents=True, exist_ok=True)
            digest = hashlib.sha256()
            count = 0
            with target.open("xb") as output:
                for data in iter(lambda: source.read(1048576), b""):
                    count += len(data)
                    if count > declaration["bytes"]:
                        raise ValueError("Archive payload exceeds declared whole file size")
                    output.write(data)
                    digest.update(data)
            if {"bytes": count, "sha256": digest.hexdigest()} != {
                    key: declaration[key] for key in ("bytes", "sha256")}:
                raise ValueError("Original member bytes/hash mismatch: " + relative)
            target.chmod(mode)
        else:
            raise ValueError("Original archive contains a link or unsupported member")

    if profile["archive_type"] == "zip":
        with zipfile.ZipFile(archive) as source:
            for info in source.infolist():
                if stat.S_ISLNK(info.external_attr >> 16):
                    raise ValueError("Archive symlink is not permitted")
                if info.is_dir():
                    member(info.filename, "directory", (info.external_attr >> 16) & 0o777)
                else:
                    with source.open(info) as stream:
                        member(info.filename, "file", (info.external_attr >> 16) & 0o777, stream)
    else:
        with tarfile.open(archive, "r:*") as source:
            for info in source:
                if info.isdir():
                    member(info.name, "directory", info.mode & 0o777)
                elif info.isfile():
                    with source.extractfile(info) as stream:
                        member(info.name, "file", info.mode & 0o777, stream)
                else:
                    raise ValueError("Archive links/devices are not permitted")
    if seen != set(expected):
        raise ValueError("Incomplete original archive population")
    for path, mode in sorted(directory_modes.items(), key=lambda item: len(item[0].parts), reverse=True):
        path.chmod(mode)
    verify_payload(destination, profile)


def obtain(profile, key, downloads, offline, allow_download):
    if offline is not None:
        archive = offline / (key + ".archive")
        if not archive.is_file() or archive.is_symlink():
            raise Unavailable("Supply complete offline archive " + str(archive))
    elif allow_download:
        archive = downloads / (key + ".archive")
        try:
            request = urllib.request.Request(profile["url"], headers={"User-Agent": "OmicsMatic-Bismark-setup"})
            with urllib.request.urlopen(request, timeout=60) as response, archive.open("xb") as output:
                count = 0
                for data in iter(lambda: response.read(1048576), b""):
                    count += len(data)
                    if count > profile["archive"]["bytes"]:
                        raise ValueError("Download exceeds exact complete archive size")
                    output.write(data)
        except (urllib.error.URLError, PermissionError) as error:
            raise Unavailable("Download unavailable; provide exact offline archives: " + str(error)) from error
    else:
        raise Unavailable("Separate setup requires explicit --allow-download or --offline-directory")
    if pin(archive) != profile["archive"]:
        raise ValueError("Original complete archive hash/bytes differ: " + key)
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bismark", required=True, choices=["0.16.2", "0.20.0", "0.20.1"])
    parser.add_argument("--aligner", required=True, choices=["bowtie2-2.4.1", "bowtie2-2.3.0", "bowtie-1.3.1"])
    parser.add_argument("--out", required=True)
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--offline-directory")
    parser.add_argument("--include-public-controls", action="store_true")
    args = parser.parse_args()
    root = None
    try:
        if platform.system() != "Linux" or platform.machine() not in ("x86_64", "amd64"):
            raise Unavailable("Original pinned binary runtimes require permitted Linux x86_64; do not enable WSL")
        candidate = safe_path(args.out)
        candidate.mkdir()
        root = candidate
        profiles = json.loads(Path(__file__).with_name("PROFILES.json").read_text())["packages"]
        keys = list(dict.fromkeys(["bismark-" + args.bismark, args.aligner,
                    "samtools-1.9-source"] + (["tbb-2020.3"] if args.aligner == "bowtie2-2.3.0" else [])
                    + (["bowtie2-2.4.1"] if args.include_public_controls else [])))
        present = {name: shutil.which(name) for name in ("perl", "python", "python3", "gzip", "sort", "setsid", "prlimit", "make", "cc", "ar", "ranlib")}
        write_json(root / "INSTALL-PLAN.json", {"separate_setup_only": True, "analysis_performed": False,
                   "platform": platform.platform(), "existing_programs": present,
                   "packages": {key: {k: profiles[key][k] for k in ("url", "archive")} for key in keys},
                   "download_authorized_by_cli": args.allow_download, "no_system_packages_changed": True})
        print("INSTALL PLAN: complete pinned original packages only; no system changes or user analysis", flush=True)
        if not all(present.values()):
            raise Unavailable("Missing required host programs: " + ", ".join(k for k, v in present.items() if not v))
        packages = root / "packages"
        packages.mkdir()
        downloads = root / "downloads"
        downloads.mkdir()
        offline = safe_path(args.offline_directory) if args.offline_directory else None
        for key in keys:
            archive = obtain(profiles[key], key, downloads, offline, args.allow_download)
            install_archive(archive, packages / key, profiles[key])
        bismark = packages / ("bismark-" + args.bismark)
        aligner = packages / args.aligner
        library_directory = str(packages / "tbb-2020.3/tbb/lib/intel64/gcc4.8") if "tbb-2020.3" in keys else None
        source = root / "samtools-build"
        shutil.copytree(packages / "samtools-1.9-source", source)
        prefix = root / "samtools-1.9"
        build_environment = {"PATH": str(Path(present["python"]).parent) + ":/usr/bin:/bin",
                             "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC", "HOME": str(root),
                             "PYTHONDONTWRITEBYTECODE": "1", "PYTHONNOUSERSITE": "1"}
        for i, command in enumerate([[str(source / "configure"), "--prefix=" + str(prefix)],
                                      [present["make"], "-j2"], [present["make"], "install"]]):
            with (root / ("build-%d.stdout" % i)).open("xb") as stdout, (root / ("build-%d.stderr" % i)).open("xb") as stderr:
                result = subprocess.run(command, cwd=source, env=build_environment,
                                        stdout=stdout, stderr=stderr, timeout=600, check=False)
            write_json(root / ("build-%d.json" % i), {"argv": command, "exit_code": result.returncode})
            if result.returncode:
                raise Unavailable("Original unmodified SAMtools1.9 build failed; inspect build-%d logs and supply permitted compiler/development prerequisites" % i)
        samtools = prefix / "bin/samtools"
        engine = "bowtie2" if args.aligner.startswith("bowtie2-") else "bowtie"
        environment = {"PATH": str(aligner) + ":" + str(Path(present["python"]).parent) + ":/usr/bin:/bin",
                       "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC", "HOME": str(root),
                       "OMP_NUM_THREADS": "1", "PYTHONNOUSERSITE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
        if library_directory is not None:
            environment["LD_LIBRARY_PATH"] = library_directory
        commands = [[present["perl"], str(bismark / "bismark"), "--version"],
                    [str(aligner / engine), "--version"], [str(samtools), "--version"]]
        for i, command in enumerate(commands):
            result = subprocess.run(command, cwd=root, env=environment, stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, timeout=60, check=False)
            (root / ("probe-%d.stdout" % i)).write_bytes(result.stdout)
            (root / ("probe-%d.stderr" % i)).write_bytes(result.stderr)
            write_json(root / ("probe-%d.json" % i), {"argv": command, "exit_code": result.returncode})
            if result.returncode:
                raise Unavailable("Original runtime version/load probe failed; inspect probe-%d stderr" % i)
            text = (result.stdout + result.stderr).decode("utf-8", errors="strict")
            version = profiles["bismark-" + args.bismark]["reported_mapper_version"] if i == 0 else args.aligner.rsplit("-", 1)[1] if i == 1 else "1.9"
            pattern = (r"^\s*Bismark Version:\s*v?" + re.escape(version) + r"\s*$" if i == 0 else
                       r"^[^\r\n]+ version " + re.escape(version) + r"\s*$" if i == 1 else
                       r"^samtools " + re.escape(version) + r"\s*$")
            if not re.search(pattern, text, re.MULTILINE):
                raise Unavailable("Version probe does not establish exact declared runtime " + version)
        for key in keys:
            verify_payload(packages / key, profiles[key])
        warning = profiles["bismark-" + args.bismark].get("version_discrepancy")
        write_json(root / "SOURCE-FINDINGS.json", {"bismark_tag_banner_discrepancy": warning,
                   "paper_patch_resolved": False, "samtools_built_from_complete_original_1_9_source": True,
                   "legacy_tbb_library_directory": library_directory, "upstream_files_patched": False})
        write_json(root / "runtime-binding.json", {"schema_version": 1, "bismark": args.bismark,
                   "aligner": args.aligner, "packages": {key: str(packages / key) for key in keys},
                   "perl": present["perl"], "python_directory": str(Path(present["python"]).parent),
                   "samtools": str(samtools), "samtools_pin": pin(samtools),
                   "tbb_library_directory": library_directory, "source_findings": warning,
                   "profiles_sha256": pin(Path(__file__).with_name("PROFILES.json"))["sha256"],
                   "qualification": "EXACT_PAYLOADS_AND_VERSION_LOAD_PROBES_ONLY"})
        write_json(root / "COMPLETED.json", {"status": "PINNED_ORIGINAL_RUNTIME_SETUP_COMPLETE",
                   "binding": pin(root / "runtime-binding.json"), "analysis_performed": False})
        print("SETUP COMPLETE; biological analysis and complete workflow qualification remain separate")
        return 0
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, FileNotFoundError, PermissionError)) else 2
        message = ("SKIP3 - ANALYSIS SKIPPED: " if code == 3 else "FAIL2 - NO COMPLETE RESULT: ") + str(error)
        if root is not None and root.is_dir() and not (root / "FAILURE.json").exists():
            write_json(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(error),
                       "required_action": "Inspect setup/probe logs; request exact permitted prerequisites or offline archives. Never patch upstream or enable WSL."})
        print(message, file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
