#!/usr/bin/env python3
"""Opt-in private YAP1.6.8 execution prerequisites; never run a user analysis.

Use an authorized Linux x86_64 CPython3.8.18 host, not local WSL. Existing
environments are inspected but never modified. Sources and wheels stay whole
and unmodified. Missing/forbidden setup skips dependent analysis (exit3).
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import stat
import subprocess
import sys
import traceback
import urllib.error
import urllib.request
import venv
import zipfile

RESOURCE = Path(__file__).resolve().parent
ACTION = ("Skip dependent analysis. Inspect INSTALL-PLAN.json, FAILURE.json and numbered "
          "command logs. Supply the exact offline files or permitted download/build "
          "prerequisites, Linux x86_64 CPython3.8.18 and Java17 or newer; retry in a NEW "
          "directory. Do not patch upstream, alter an existing environment or enable local WSL.")


class Unavailable(RuntimeError):
    pass


def write(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def pin(path):
    before = path.stat()
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1048576), b""):
            digest.update(data)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("File changed while hashing: " + str(path))
    return {"bytes": after.st_size, "sha256": digest.hexdigest()}


def safe(value):
    path = Path(value).absolute()
    if path != path.resolve() or not re.fullmatch(r"/[A-Za-z0-9_./-]+", str(path)):
        raise ValueError("Require canonical ASCII setup paths without spaces or shell metacharacters")
    return path


def obtain(spec, downloads, offline, allow):
    filename = spec["filename"]
    if Path(filename).name != filename:
        raise ValueError("Invalid packaged download filename")
    if offline is not None:
        source = offline / filename
        if not source.is_file() or source.is_symlink():
            raise Unavailable("Missing exact offline file: " + str(source))
        path = downloads / filename
        shutil.copyfile(source, path)
    elif allow:
        path = downloads / filename
        try:
            request = urllib.request.Request(spec["url"], headers={"User-Agent": "OmicsMatic-YAP168-setup"})
            with urllib.request.urlopen(request, timeout=60) as response, path.open("xb") as output:
                count = 0
                for data in iter(lambda: response.read(1048576), b""):
                    count += len(data)
                    if count > spec["bytes"]:
                        raise ValueError("Download exceeds the exact complete size: " + filename)
                    output.write(data)
        except (urllib.error.URLError, PermissionError) as error:
            raise Unavailable("Download unavailable; supply the exact offline file: " + filename) from error
    else:
        raise Unavailable("Setup needs --allow-download or --offline-directory; no implicit installation/download")
    expected = {key: spec[key] for key in ("bytes", "sha256")}
    if pin(path) != expected:
        raise ValueError("Complete original download hash/bytes differ: " + filename)
    return path


def inventory(root):
    result = {}
    for path in sorted(root.rglob("*")):
        name = path.relative_to(root).as_posix()
        mode = path.lstat().st_mode
        if stat.S_ISLNK(mode):
            if root not in path.resolve(strict=True).parents:
                raise ValueError("Installed environment link escapes its private root: " + name)
            result[name] = {"kind": "symlink", "target": os.readlink(path)}
        elif stat.S_ISREG(mode):
            result[name] = dict(pin(path), kind="file", mode=mode & 0o777)
        elif stat.S_ISDIR(mode):
            result[name] = {"kind": "directory", "mode": mode & 0o777}
        else:
            raise ValueError("Unexpected installed environment entry: " + name)
    return result


def verify_wheels(environment, specs, downloaded):
    site = environment / "lib/python3.8/site-packages"
    files = 0
    for spec in specs:
        with zipfile.ZipFile(downloaded[spec["filename"]]) as wheel:
            for member in wheel.infolist():
                name = member.filename
                if member.is_dir() or name.endswith(".dist-info/RECORD"):
                    continue
                # Selected wheels have no relocation payload. Refuse a changed
                # closure rather than quietly omitting relocated source files.
                if ".data/" in name or name.startswith("/") or ".." in Path(name).parts:
                    raise ValueError("Unexpected wheel relocation/path: " + name)
                path = site / name
                data = wheel.read(member)
                if not path.is_file() or path.is_symlink() or pin(path) != {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}:
                    raise ValueError("Installed upstream wheel payload differs: " + name)
                files += 1
    return files


class Commands:
    def __init__(self, root, environment):
        self.root = root
        self.environment = environment
        self.number = 0

    def run(self, argv, cwd=None, seconds=600, pattern=None, success_codes=(0,)):
        self.number += 1
        stem = self.root / ("command-%03d" % self.number)
        with stem.with_suffix(".stdout").open("xb") as stdout, stem.with_suffix(".stderr").open("xb") as stderr:
            process = subprocess.Popen([str(arg) for arg in argv], cwd=cwd or self.root,
                                       env=self.environment, stdout=stdout, stderr=stderr,
                                       start_new_session=True)
            try:
                code = process.wait(timeout=seconds)
            except BaseException:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    process.wait(timeout=10)
                raise
        write(stem.with_suffix(".json"), {"argv": [str(arg) for arg in argv], "cwd": str(cwd or self.root), "exit_code": code})
        if code not in success_codes:
            raise Unavailable("Original build/install/load command failed (%d); inspect %s logs" % (code, stem.name))
        if pattern is not None:
            text = (stem.with_suffix(".stdout").read_bytes() + stem.with_suffix(".stderr").read_bytes()).decode("utf-8")
            if not re.search(pattern, text, re.MULTILINE):
                raise ValueError("Original runtime probe does not establish the exact selected version: " + stem.name)
        return stem


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--offline-directory")
    parser.add_argument("--java", default=shutil.which("java"))
    args = parser.parse_args()
    root = None
    try:
        candidate = Path(args.out).absolute()
        if candidate.exists():
            raise ValueError("Setup output already exists; leave it intact and select a NEW directory")
        candidate.mkdir(mode=0o700)
        root = candidate
        profile = json.loads((RESOURCE / "PROFILES.json").read_text())
        present = {name: shutil.which(name) for name in ("make", "cc", "ar", "ranlib", "gzip", "sort")}
        write(root / "INSTALL-PLAN.json", {"profile": profile["profile"], "host": platform.platform(), "python": sys.version,
              "existing_programs": present, "java": args.java, "allow_download": args.allow_download,
              "existing_imports": {name: importlib.util.find_spec(name) is not None for name in ("pandas", "pysam", "dnaio", "cutadapt", "ALLCools")},
              "strategy": "Two NEW isolated offline-installed venvs; whole original CEMBA source, Picard JAR and bedtools binary; compile genuine SAMtools/HTSlib1.9 from a private source copy.",
              "no_system_environment_changes": True, "analysis_performed": False, "versions_and_packages": profile})
        if sys.platform != "linux" or platform.machine() != "x86_64" or platform.python_implementation() != "CPython" or platform.python_version() != profile["python"]:
            raise Unavailable("Requires authorized Linux x86_64 CPython" + profile["python"] + "; keep local WSL disabled")
        root = safe(root)
        if not all(present.values()) or not args.java:
            raise Unavailable("Missing host compiler/build/Java prerequisites; inspect INSTALL-PLAN.json")
        java = Path(args.java).absolute().resolve(strict=True)
        if not java.is_file() or not os.access(java, os.X_OK):
            raise Unavailable("Required Java executable is missing or forbidden")
        offline = safe(args.offline_directory) if args.offline_directory else None
        bismark_file = RESOURCE.parent / "bismark/prepare_runtime.py"
        module_spec = importlib.util.spec_from_file_location("omicsmatic_bismark_setup", bismark_file)
        helper = importlib.util.module_from_spec(module_spec)
        module_spec.loader.exec_module(helper)
        bismark_profiles = json.loads(bismark_file.with_name("PROFILES.json").read_text())
        yap_file = RESOURCE.parent / "yap168/PROFILES.json"
        yap = json.loads(yap_file.read_text())
        source_spec = dict(yap["source"], archive_type="tar", archive={key: yap["source"][key] for key in ("bytes", "sha256")})
        sam_spec = dict(bismark_profiles["packages"]["samtools-1.9-source"])
        sam_spec.update(sam_spec["archive"], filename="samtools-1.9.tar.bz2")
        downloads = root / "downloads"
        downloads.mkdir()
        unique = {item["filename"]: item for item in profile["cutadapt_wheels"] + profile["methylome_wheels"] + list(profile["binaries"].values()) + [source_spec, sam_spec]}
        downloaded = {name: obtain(spec, downloads, offline, args.allow_download) for name, spec in unique.items()}
        source = root / "cemba-data"
        helper.install_archive(downloaded[source_spec["filename"]], source, source_spec)
        sam_source = root / "samtools-source"
        helper.install_archive(downloaded[sam_spec["filename"]], sam_source, sam_spec)
        binaries = root / "bin"
        binaries.mkdir()
        picard = root / "picard-3.0.0.jar"
        shutil.copyfile(downloaded[profile["binaries"]["picard-3.0.0"]["filename"]], picard)
        bedtools = binaries / "bedtools"
        shutil.copyfile(downloaded[profile["binaries"]["bedtools-2.30.0"]["filename"]], bedtools)
        bedtools.chmod(0o755)
        env = {"PATH": "/usr/bin:/bin", "HOME": str(root), "TMPDIR": str(root), "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC",
               "PYTHONDONTWRITEBYTECODE": "1", "PYTHONNOUSERSITE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
        commands = Commands(root, env)
        probe = commands.run([java, "-XshowSettings:properties", "-version"], seconds=60)
        text = probe.with_suffix(".stderr").read_text()
        match = re.search(r"^\s*java.specification.version = (\d+)\s*$", text, re.MULTILINE)
        if not match or int(match.group(1)) < profile["java_feature"]:
            raise Unavailable("Picard3.0.0 requires Java17 or newer; supply a permitted runtime")
        # The parent process also uses -B/PYTHONDONTWRITEBYTECODE, so ensurepip
        # cannot introduce changing bytecode after the final inventories.
        os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
        environments = {}
        verified_files = {}
        for name, specs in (("cutadapt", profile["cutadapt_wheels"]), ("methylome", profile["methylome_wheels"])):
            destination = root / (name + "-venv")
            venv.EnvBuilder(with_pip=True, symlinks=False).create(destination)
            python = destination / "bin/python"
            commands.run([python, "-B", "-m", "pip", "--isolated", "install", "--no-index", "--no-deps", "--no-compile", "--no-cache-dir"] + [downloaded[item["filename"]] for item in specs])
            verified_files[name] = verify_wheels(destination, specs, downloaded)
            environments[name] = destination
        # Always build a private copy. Never change the pinned source package or
        # a completed Bismark runtime to obtain bgzip/tabix.
        build = root / "samtools-build"
        shutil.copytree(sam_source, build)
        prefix = root / "samtools-1.9"
        commands.run([build / "configure", "--prefix=" + str(prefix)], cwd=build)
        commands.run([present["make"], "-j2"], cwd=build)
        commands.run([present["make"], "install"], cwd=build)
        htslib = build / "htslib-1.9"
        commands.run([present["make"], "-j2", "bgzip", "tabix"], cwd=htslib)
        commands.run([present["make"], "install", "prefix=" + str(prefix)], cwd=htslib)
        env["PATH"] = str(prefix / "bin") + ":" + str(binaries) + ":/usr/bin:/bin"
        commands.run([environments["cutadapt"] / "bin/python", "-B", "-m", "cutadapt", "--version"], pattern=r"^2\.10\s*$", seconds=60)
        commands.run([environments["cutadapt"] / "bin/python", "-B", "-m", "pip", "--isolated", "check"], seconds=60)
        # This original Picard informational command returns1, including on a
        # fully loaded Java runtime. Require both that exact exit and banner;
        # ordinary build/install/analysis commands still require exit0.
        commands.run([java, "-jar", picard, "MarkDuplicates", "--version"], pattern=r"Version:3\.0\.0\s*$", seconds=60,
                     success_codes=(profile["version_probe_exit_codes"]["picard_MarkDuplicates_version"],))
        commands.run([bedtools, "--version"], pattern=r"^bedtools v2\.30\.0\s*$", seconds=60)
        commands.run([prefix / "bin/samtools", "--version"], pattern=r"^samtools 1\.9\s*$", seconds=60)
        for program in ("bgzip", "tabix"):
            commands.run([prefix / ("bin/" + program), "--version"], pattern=r"\(htslib\) 1\.9\s*$", seconds=60)
        analysis_python = environments["methylome"] / "bin/python"
        commands.run([analysis_python, "-B", "-m", "ALLCools", "--version"], pattern=r"^1\.0\.8\s*$", seconds=60)
        commands.run([analysis_python, "-B", "-c", "import ALLCools._bam_to_allc, ALLCools._extract_allc; from ALLCools.__main__ import validate_environment; validate_environment(); print('SELECTED_COMMAND_IMPORTS_AND_REAL_PREREQUISITES_READY')"], pattern=r"^SELECTED_COMMAND_IMPORTS_AND_REAL_PREREQUISITES_READY$", seconds=60)
        module = source / "cemba_data/mapping/m3c/__init__.py"
        commands.run([analysis_python, "-B", "-c", "import importlib.util,sys; s=importlib.util.spec_from_file_location('original_yap168_m3c',sys.argv[1]); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); assert callable(m.generate_contacts); print('WHOLE_UNMODIFIED_CONTACT_MODULE_IMPORTED')", module], pattern=r"^WHOLE_UNMODIFIED_CONTACT_MODULE_IMPORTED$", seconds=60)
        helper.verify_payload(source, source_spec)
        helper.verify_payload(sam_source, sam_spec)
        for name, specs in (("cutadapt", profile["cutadapt_wheels"]), ("methylome", profile["methylome_wheels"])):
            verify_wheels(environments[name], specs, downloaded)
        trees = {name: {"path": str(path), "entries": inventory(path)} for name, path in dict(environments, source=source, samtools_source=sam_source, samtools_installed=prefix, binaries=binaries).items()}
        write(root / "INSTALLED-INVENTORY.json", trees)
        binding = {"schema_version": 1, "profile": profile["profile"], "python_version": profile["python"],
                   "cutadapt_python": str(environments["cutadapt"] / "bin/python"), "methylome_python": str(analysis_python),
                   "source": str(source), "picard": str(picard), "java": str(java), "samtools": str(prefix / "bin/samtools"),
                   "bgzip": str(prefix / "bin/bgzip"), "tabix": str(prefix / "bin/tabix"), "bedtools": str(bedtools),
                   "profiles_pin": pin(RESOURCE / "PROFILES.json"), "yap_profiles_pin": pin(yap_file),
                   "bismark_profiles_pin": pin(bismark_file.with_name("PROFILES.json")),
                   "installer_pin": pin(Path(__file__)), "inventory_pin": pin(root / "INSTALLED-INVENTORY.json"),
                   "executables": {str(path): pin(path) for path in (java, Path(sys.executable).resolve(), picard)},
                   "original_wheel_files_verified": verified_files,
                   "supported_allcools_commands": profile["supported_allcools_commands"],
                   "qualification": "EXACT_PAYLOADS_COMMAND_IMPORTS_AND_VERSION_LOAD_PROBES_ONLY"}
        write(root / "runtime-binding.json", binding)
        write(root / "COMPLETED.json", {"status": "ORIGINAL_YAP168_EXECUTION_PREREQUISITES_READY", "binding_pin": pin(root / "runtime-binding.json"),
              "analysis_performed": False, "full_YAP_pipeline_qualified": False, "catalog_credit": 0})
        (root / "WARNINGS.md").write_text("SETUP ONLY: no analysis or full YAP pipeline qualification.\n\nCutadapt and methylome dependencies are isolated. ALLCools admission covers bam-to-allc and extract-allc imports only, not its other commands. Bedtools2.30.0, CPython3.8.18 and transitive dependencies are explicit supported context choices, not resolved historical author pins. The deposited two-pass template uses Bowtie1 whereas the Methods name Bowtie2.\n")
        print("SETUP COMPLETE: exact original execution prerequisites. No user analysis, complete YAP qualification or catalog credit.")
        return 0
    except BaseException as failure:
        if isinstance(failure, (KeyboardInterrupt, SystemExit)):
            raise
        code = 3 if isinstance(failure, (Unavailable, FileNotFoundError, PermissionError)) else 2
        label = "SKIP3 - DEPENDENT ANALYSIS SKIPPED" if code == 3 else "FAIL2 - NO COMPLETE SETUP"
        if root is not None:
            write(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(failure), "required_action": ACTION})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
            (root / "WARNINGS.md").write_text(label + "\n\n" + str(failure) + "\n\n" + ACTION + "\n")
        print(label + ": " + str(failure) + "\n" + ACTION, file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
