# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the pinned paired-end ChIP_Zwart environment under a new Linux prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

TAG = "381b294ae510425e4b540062f10d84c3f80a28e7"
ARCHIVE = "https://codeload.github.com/sebastian-gregoricchio/ChIP_Zwart/tar.gz/" + TAG
ARCHIVE_SHA = "42b542b9ea607d88b8be66a66c5057655abb75940736de5d96f708ce73ea2276"
LOCK_SHA = "dc4ad00550ed822a0feb60c3dbbbb63d924e3d8256b038658643e7ca5e490448"
FILES = ("LICENSE", "README.md", "workflow/DNAmapping.snakefile", "workflow/peakcalling.snakefile",
         "config/configfile_DNAmapping.yaml", "config/configfile_peakCalling.yaml",
         "workflow/envs/chip_zwart_condaEnv_stable.yaml")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def install(args):
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise OSError("Use Linux x86-64")
    prefix = args.out.resolve()
    check(not prefix.exists() and re.fullmatch(r"/[A-Za-z0-9_./-]+", str(prefix)),
          "Use a new prefix with no whitespace or shell metacharacters")
    for cmd in ["bash", "bc", "awk", "mawk", "grep", "sed", "cut", "sort", "realpath"]:
        check(shutil.which(cmd), f"Supply {cmd} on PATH")
    lock = Path(__file__).with_name("linux-64.lock")
    check(sha(lock) == LOCK_SHA, "Pinned linux-64.lock required")
    hashes = {line.split("#")[1] for line in lock.read_text().splitlines()[1:]}
    check(len(hashes) == 235, "Incomplete lock file")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=prefix.parent) as scratch:
        archive = args.archive
        if not archive:
            archive = Path(scratch) / "source.tar.gz"
            with urlopen(ARCHIVE, timeout=120) as response, archive.open("xb") as out:
                shutil.copyfileobj(response, out)
        check(sha(archive) == ARCHIVE_SHA, "Wrong ChIP_Zwart 0.1.2 archive")
        command = [args.micromamba, "--no-rc", "create", "-y", "-p", prefix, "--file", lock]
        if not args.allow_download:
            command.append("--offline")
        env = dict(os.environ, MAMBA_DOWNLOAD_THREADS="2", MAMBA_EXTRACT_THREADS="1")
        if "MAMBA_ROOT_PREFIX" not in env:
            env["MAMBA_ROOT_PREFIX"] = str(Path(scratch) / "cache")
        subprocess.run(command, check=True, env=env)
        metadata = [json.loads(p.read_text()) for p in (prefix / "conda-meta").glob("*.json")]
        check(len(metadata) == len(hashes) and {r.get("sha256") for r in metadata} == hashes,
              "Installed packages differ from the Linux lock")
        home = prefix / "chip-zwart"
        home.mkdir()
        shutil.copyfile(lock, home / lock.name)
        with tarfile.open(archive) as source:
            for key in FILES:
                member = source.getmember("ChIP_Zwart-" + TAG + "/" + key)
                check(member.isfile(), "Invalid release member")
                dest = home / key
                dest.parent.mkdir(parents=True, exist_ok=True)
                with source.extractfile(member) as stream, dest.open("xb") as out:
                    shutil.copyfileobj(stream, out)
        env.update(PATH=str(prefix / "bin") + os.pathsep + env["PATH"], CONDA_PREFIX=str(prefix),
                   JAVA_HOME=str(prefix), PYTHONNOUSERSITE="1", MPLCONFIGDIR=scratch, OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1")
        for app, version in [("snakemake","7.24.0"),("cutadapt","4.2"),("samtools","1.16.1"),
                             ("bedtools","2.30.0"),("gatk","4.3.0.0"),("bwa","0.7.17"),
                             ("macs2","2.2.7.1"),("bamCoverage","3.5.1"),("multiqc","1.14"),("fastqc","0.12.1")]:
            cmd = [prefix / "bin" / app] + ([] if app == "bwa" else ["--version"])
            test = subprocess.run(cmd, env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=90)
            check((app == "bwa" or test.returncode == 0) and version.encode() in test.stdout + test.stderr,
                  "Could not confirm " + app + " " + version)
    print("Installed ChIP_Zwart 0.1.2 paired-end profile at", prefix)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--micromamba", default="micromamba")
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--archive", type=Path)
    arguments = parser.parse_args()
    if not arguments.allow_download and not (arguments.archive and os.environ.get("MAMBA_ROOT_PREFIX")):
        parser.exit(3, "SKIP3. Authorize --allow-download or supply --archive and an offline MAMBA_ROOT_PREFIX cache.\n")
    try:
        install(arguments)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError, tarfile.TarError) as error:
        parser.exit(3, f"SKIP3. {error}. Check packages, permissions and paths. Use a fresh prefix or skip.\n")
