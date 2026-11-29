"""Seal an already installed, exact original HiC-Pro profile. No installation or downloads.
Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import traceback

LOCK_SHA = "48bc84e14fd145048dcfb8f8fc6bb25fce7d42657fdcd9e0844e5ca5ef15a1c0"
ACTION = ("Retain every old runtime, report and failed attempt. Prepare the exact complete original "
          "source and locked packages in a separate permitted prefix. Use NEW evidence/report paths; "
          "never patch a scientific source, refresh old identities or change the lock to pass. "
          "If installation is forbidden or unavailable, keep SKIP3 and skip dependent analysis.")


class Unavailable(Exception):
    pass


def pin(path):
    digest = hashlib.sha256()
    size = 0
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            size += len(block)
            digest.update(block)
    return dict(bytes=size, sha256=digest.hexdigest())


def put(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(data, output, indent=2, allow_nan=False)
        output.write("\n")


def inventory(root):
    files, links, directories, elf = {}, {}, {}, []
    for path in sorted(root.rglob("*")):
        name = path.relative_to(root).as_posix()
        mode = stat.S_IMODE(path.lstat().st_mode)
        if path.is_symlink():
            links[name] = dict(target=os.readlink(path), mode=mode)
        elif path.is_dir():
            directories[name] = mode
        elif path.is_file():
            files[name] = dict(**pin(path), mode=mode)
            with path.open("rb") as stream:
                if stream.read(4) == b"\x7fELF":
                    elf.append(path)
        else:
            raise ValueError("Unsupported runtime entry: " + name)
        if len(files) + len(links) + len(directories) > 180000:
            raise ValueError("Whole runtime member capacity exceeded")
    return files, links, directories, elf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--home", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    evidence = None
    try:
        lock_file = Path(__file__).with_name("LOCK.json")
        if pin(lock_file) != dict(bytes=101770, sha256=LOCK_SHA):
            raise ValueError("Packaged immutable original runtime lock differs")
        lock = json.loads(lock_file.read_bytes())
        if sys.platform != "linux" or platform.machine() not in ("x86_64", "amd64") or sys.version_info < (3, 9):
            raise Unavailable("Exact runtime binding needs Linux x86_64, including Linux Python inside WSL")
        os_release = Path("/etc/os-release").read_text()
        if not re.search(r'^ID=ubuntu$', os_release, re.M) or not re.search(r'^VERSION_ID="24\.04"$', os_release, re.M):
            raise Unavailable("This exact profile needs Ubuntu24.04; no unqualified OS substitution")
        home, report, candidate = (p.absolute() for p in (args.home, args.report, args.evidence))
        for path in (home, report, candidate):
            if ".." in path.parts or path.is_symlink() or path.exists() and path.resolve() != path:
                raise ValueError("Canonical physical paths required")
        if not home.is_dir():
            raise Unavailable("The exact complete permitted runtime is not installed")
        if report.exists() or candidate.exists():
            raise ValueError("NEW report and evidence paths required; old reports are never refreshed")
        if report.is_relative_to(home) or candidate.is_relative_to(home) or home.is_relative_to(candidate) or report.is_relative_to(candidate):
            raise ValueError("Runtime, report and evidence namespaces must be separate")
        if report.parent.resolve() != report.parent or candidate.parent.resolve() != candidate.parent:
            raise ValueError("Canonical existing report/evidence parents required")
        candidate.mkdir()
        evidence = candidate
        files, links, directories, elf = inventory(home)
        population = lock["installed_population"]
        if (len(files), len(links), len(directories)) != (population["regular_files"], population["symbolic_links"], population["directories"]):
            raise ValueError("Complete installed file/link/directory population differs")
        kinds = {**{n: "file" for n in files}, **{n: "symlink" for n in links}, **{n: "directory" for n in directories}}
        digest = hashlib.sha256("".join(kinds[n] + "\t" + n + "\n" for n in sorted(kinds)).encode()).hexdigest()
        if digest != population["sha256"]:
            raise ValueError("Whole installed member namespace differs; no subset admitted")
        for name, expected in lock["original_source_files"].items():
            path = home / "HiC-Pro_3.1.0" / name
            raw = os.readlink(path).encode() if expected["git_mode"] == "120000" else path.read_bytes()
            if len(raw) != expected["bytes"] or hashlib.sha256(raw).hexdigest() != expected["sha256"] or hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() != expected["git_blob_sha1"]:
                raise ValueError("Original source changed: " + name)
            if expected["git_mode"] != "120000" and bool(path.stat().st_mode & 0o111) != (expected["git_mode"] == "100755"):
                raise ValueError("Original source executable mode differs: " + name)
        source = home / "HiC-Pro_3.1.0"
        system = {}
        for line in (source / "config-system.txt").read_text().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            key, value = line.split("=", 1)
            if key.strip() in system:
                raise ValueError("Repeated original system configuration key")
            system[key.strip()] = value.strip()
        expected_system = {key: str(home / "dependencies/bin") for key in ("R_PATH", "BOWTIE2_PATH", "SAMTOOLS_PATH", "PYTHON_PATH")}
        expected_system.update(INSTALL_PATH=str(source), SCRIPTS=str(source / "scripts"), SOURCES=str(source / "scripts/src"), ANNOT_DIR=str(source / "annotation"), CLUSTER_SCRIPT=str(source / "scripts/make_torque_script.sh"))
        if system != expected_system:
            raise ValueError("Original generated system configuration does not bind this prefix")
        for family, expected in lock["conda_packages"].items():
            seen = set()
            for path in (home / family / "conda-meta").glob("*.json"):
                row = json.loads(path.read_bytes())
                name = row["name"]
                if name in seen or name not in expected or any(row.get(k) != expected[name][k] for k in ("version", "build", "sha256")):
                    raise ValueError("Original locked package differs: " + family + "/" + name)
                seen.add(name)
            if seen != set(expected):
                raise ValueError("Complete original locked package family missing")
        env = dict(PATH=str(home / "dependencies/bin") + ":" + str(home / "build-helpers/bin") + ":/usr/bin:/bin", HOME=str(evidence), LANG="C.UTF-8", LC_ALL="C.UTF-8", TZ="UTC", PYTHONDONTWRITEBYTECODE="1", R_ENVIRON_USER="/dev/null", R_PROFILE_USER="/dev/null", R_ENVIRON_SITE="/dev/null", R_PROFILE_SITE="/dev/null", OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
        helpers, external, unresolved = {}, {}, {}
        def external_file(path):
            if not path.resolve().is_relative_to(home):
                external[str(path)] = dict(real_path=str(path.resolve()), **pin(path), mode=stat.S_IMODE(path.stat().st_mode))
        for name in lock["required_host_helpers"]:
            found = shutil.which(name, path=env["PATH"])
            if not found:
                raise Unavailable("Required permitted runtime/helper missing: " + name)
            path = Path(found)
            helpers[name] = str(path)
            external_file(path)
            with path.open("rb") as stream:
                if stream.read(4) == b"\x7fELF":
                    elf.append(path)
        for path in sorted(set(elf)):
            process = subprocess.run(["/usr/bin/ldd", str(path)], capture_output=True, text=True, env=env, timeout=120)
            missing = [line.strip() for line in process.stdout.splitlines() if "not found" in line]
            if missing:
                unresolved[str(path)] = missing
            for found in re.findall(r'(?:=>\s+)?(/[^\s]+)\s+\(', process.stdout):
                if Path(found).is_file():
                    external_file(Path(found))
        external_file(Path("/etc/os-release"))
        put(evidence / "UNRESOLVED-STANDALONE-LDD.json", unresolved)
        if unresolved:
            raise Unavailable("Original runtime has unresolved host libraries; dependent analysis skipped")
        prefix = home / "dependencies/bin"
        commands = {"python-packages": [str(prefix / "python"), "-B", "-c", "import json,sys,numpy,scipy,pysam,bx,iced;print(json.dumps(dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__,pysam=pysam.__version__,bx=bx.__version__,iced=iced.__version__)))"], "R-packages": [str(prefix / "Rscript"), "--vanilla", "-e", 'cat(R.version.string,"\\n");for(p in c("RColorBrewer","ggplot2","gridBase"))cat(p,as.character(packageVersion(p)),"\\n")'], "HiC-Pro": [str(home / "HiC-Pro_3.1.0/bin/HiC-Pro"), "--version"]}
        probes = {}
        for name, command in commands.items():
            process = subprocess.run(command, env=env, cwd=evidence, capture_output=True, timeout=120)
            (evidence / (name + ".stdout.txt")).write_bytes(process.stdout)
            (evidence / (name + ".stderr.txt")).write_bytes(process.stderr)
            if process.returncode:
                raise Unavailable("Exact original runtime health probe cannot execute: " + name)
            if name == "python-packages" and json.loads(process.stdout) != dict(python="3.8.10", numpy="1.21.1", scipy="1.7.0", pysam="0.16.0.1", bx="0.8.11", iced="0.5.10"):
                raise ValueError("Original Python core health versions differ")
            if name == "HiC-Pro" and process.stdout.decode().strip() != "HiC-Pro version 3.1.0":
                raise ValueError("Original HiC-Pro version differs")
            if name == "R-packages" and (not process.stdout.decode().startswith("R version 4.0.3 ") or any(not re.search(re.escape(package) + r'\s+' + re.escape(version) + r'\s', process.stdout.decode()) for package, version in (("RColorBrewer", "1.1.2"), ("ggplot2", "3.3.5"), ("gridBase", "0.4.7")))):
                raise ValueError("Original R core health versions differ")
            probes[name] = dict(argv=command, stdout=pin(evidence / (name + ".stdout.txt")), stderr=pin(evidence / (name + ".stderr.txt")))
        after = inventory(home)
        if (files, links, directories) != after[:3]:
            raise ValueError("Runtime changed during health checks; no new report admitted")
        metadata = dict(schema_version=1, profile=lock["profile"], home=str(home), source_commit=lock["source_commit"], files=files, links=links, directories=directories, external_files=external, helpers=helpers, probes=probes, standalone_ldd_unresolved_object_count=0, standalone_ldd_scope="Complete standalone ELF closure and original core health probes; not execution-history authentication", source_and_dependencies_sealed_after_health=True, whole_goal_complete=False)
        put(report, metadata)
        put(evidence / "COMPLETED.json", dict(status="PASS_COMPLETE_NEW_ORIGINAL_HICPRO_RUNTIME_BINDING_ONLY", report=str(report), report_identity=pin(report), analysis_executed=False, old_reports_refreshed=False))
        (evidence / "WARNINGS.md").write_text("# RUNTIME BINDING ONLY\n\nNo scientific analysis was run. Retain the runtime and its new complete report. " + ACTION + "\n", encoding="utf-8")
        print("PASS_COMPLETE_NEW_HICPRO_RUNTIME_BINDING " + str(report))
        return 0
    except (Exception, MemoryError) as failure:
        code = 3 if isinstance(failure, (Unavailable, PermissionError)) else 2
        diagnostic = dict(status="SKIP3_DEPENDENT_ANALYSIS_SKIPPED" if code == 3 else "FAIL2_NO_RUNTIME_ADMISSION", cause=repr(failure), required_action=ACTION)
        if evidence:
            put(evidence / "FAILURE.json", diagnostic)
            (evidence / "WARNINGS.md").write_text("# " + diagnostic["status"] + "\n\n" + repr(failure) + "\n\n" + ACTION + "\n", encoding="utf-8")
            (evidence / "failure-stack.txt").write_text(traceback.format_exc(), encoding="utf-8")
        print(diagnostic["status"] + ": " + repr(failure) + "\nREQUIRED ACTION: " + ACTION, file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
