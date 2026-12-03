"""Install the original ilastik 1.4.0 CPU distribution on Linux x86_64."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

URL = "https://files.ilastik.org/ilastik-1.4.0-Linux.tar.bz2"
SHA256 = "b4520f1e90b82c6824df941878e62df320f4e9815d00ee4444feed370b9e2574"
ROOT = "ilastik-1.4.0-Linux"


def install(args):
    if not args.allow_install:
        raise PermissionError("Installation requires --allow-install.")
    if (platform.system(), platform.machine()) != ("Linux", "x86_64"):
        raise OSError("Use an authorized Linux x86_64 host.")
    if not hasattr(tarfile, "data_filter"):
        raise OSError("Use a Python interpreter with tarfile.data_filter.")
    if args.home.exists() or args.home.is_symlink():
        raise ValueError("Choose a new runtime home.")
    args.home.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.home.parent) as tmp:
        work = Path(tmp)
        archive = args.archive
        if archive is None:
            archive = work / "distribution.tar.bz2"
            with urllib.request.urlopen(URL, timeout=120) as src, archive.open("xb") as dst:
                shutil.copyfileobj(src, dst, 1 << 20)
        with archive.open("rb") as src:
            sha = hashlib.file_digest(src, "sha256").hexdigest()
        if sha != SHA256:
            raise ValueError("Incorrect archive digest. Obtain the pinned original release.")
        external_links = []
        with tarfile.open(archive, "r|bz2", bufsize=1 << 20) as tar:
            for member in tar:
                if Path(member.name).parts[:1] != (ROOT,):
                    raise ValueError("Unexpected distribution root.")
                # Upstream includes optional solver links into its own build machine.
                # Keep the private distribution self-contained on the installation host.
                if member.issym() and Path(member.linkname).is_absolute():
                    external_links.append({"name": member.name, "target": member.linkname})
                    continue
                tar.extract(member, work, filter="data")
        runtime = work / ROOT
        version = subprocess.run([str(runtime / "run_ilastik.sh"), "--version"], text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        if version.returncode or "1.4.0" not in version.stdout.split():
            raise ValueError("The extracted launcher could not confirm ilastik 1.4.0. " + version.stdout[-500:])
        runtime.rename(args.home)
        return version.stdout.strip(), external_links


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-install", action="store_true")
    parser.add_argument("--home", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    args.report.mkdir(parents=True, exist_ok=False)
    record = dict(release="1.4.0", source=URL, archive_sha256=SHA256)
    try:
        record["version_output"], record["omitted_absolute_build_links"] = install(args)
        status, code, action = "installed", 0, "Supply the installed directory to ilastik --home."
    except (OSError, subprocess.SubprocessError) as error:
        status, code, action = "skipped-dependency-unavailable", 3, str(error) + " Skip prediction until the runtime is available."
    except (ValueError, tarfile.TarError) as error:
        status, code, action = "failed", 2, str(error) + " Correct the cause and retry with a new report."
    record.update(status=status, exit=code)
    (args.report / "installation.json").write_text(json.dumps(record, indent=2) + "\n")
    (args.report / "WARNINGS.md").write_text("# ilastik installation " + status + "\n\n" + action + "\n")
    print(status.upper() + ". " + action + " See " + str(args.report / "WARNINGS.md"), file=sys.stderr)
    return code


if __name__ == "__main__":
    sys.exit(main())
