"""Install one original FINEMAP release into a new private Linux directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

RELEASES = {
    "1.3.1": (
        "7050e56087ea8677dc69e1db71e572f380a0200ae698ba343840726edbd6cac9",
        "7ec11904ab5ce63b18902af5c15cf37744909a9949d14a8d1fe06b67c369f6f0",
        "69532e42166b07ae288f69a96c201610fd6d45d82a21c573ca309b9fde000e4b",
    ),
    "1.4": (
        "4a70e25317a314b07890c54be2f8acfd0d3dd64aa456941f06464867a4a547aa",
        "2c92f4a1d0b15f7e671966b56c7a47be06d227886e767848202bf665d69ccd31",
        "b532fbd2987a0e748429032469e44a1624f587aea6366c61722cb3aaefc20ad8",
    ),
}

def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(65536), b""):
            h.update(chunk)
        return h.hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--edition", choices=RELEASES, required=True)
    p.add_argument("--prefix", required=True, type=Path, help="New private runtime directory")
    p.add_argument("--report", required=True, type=Path, help="New report directory")
    p.add_argument("--archive", type=Path, help="Optional original publisher archive")
    p.add_argument("--allow-install", action="store_true")
    p.add_argument("--accept-academic-terms", action="store_true")
    a = p.parse_args()
    a.report.mkdir(mode=0o700, parents=True, exist_ok=False)
    code, message = 0, ""
    stem = "finemap_v" + a.edition + "_x86_64"
    url = "http://www.christianbenner.com/" + stem + ".tgz"
    receipt = dict(edition=a.edition, source=url)
    try:
        if not (a.allow_install and a.accept_academic_terms):
            raise PermissionError("Read the publisher's academic license. Install privately only with permission and both installation flags.")
        if (platform.system(), platform.machine()) != ("Linux", "x86_64"):
            raise OSError("Use a permitted Linux x86_64 host and an original private FINEMAP runtime.")
        if a.prefix.exists() or a.prefix.is_symlink():
            raise ValueError("Select a new private prefix. An earlier installation already occupies this path.")
        a.prefix.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=a.prefix.parent) as tmp:
            work = Path(tmp)
            archive = a.archive
            if archive is None:
                archive = work / "download.tgz"
                with urllib.request.urlopen(url, timeout=120) as response, archive.open("xb") as out:
                    shutil.copyfileobj(response, out)
            payload = work / "runtime"
            payload.mkdir(mode=0o700)
            expected = RELEASES[a.edition]
            if digest(archive) != expected[0]:
                raise ValueError("Archive checksum mismatch. Obtain the unchanged original release.")
            with tarfile.open(archive, "r:gz") as tar:
                for name, sha in zip((stem, "LICENSE"), expected[1:]):
                    member = tar.getmember(stem + "/" + name)
                    if not member.isfile():
                        raise ValueError("Unexpected runtime archive member")
                    target = payload / name
                    with tar.extractfile(member) as src, target.open("xb") as dst:
                        shutil.copyfileobj(src, dst)
                    target.chmod(0o700 if name == stem else 0o600)
                    if digest(target) != sha:
                        raise ValueError("Unexpected checksum for " + name)
            probe = subprocess.run([str((payload/stem).resolve()), "--help"], capture_output=True, text=True, timeout=30)
            if probe.returncode or ("Welcome to FINEMAP v" + a.edition + " ") not in probe.stdout + probe.stderr:
                raise ValueError("Runtime did not report its expected edition")
            # mkdir is the exclusive claim on the final path during concurrent installations.
            a.prefix.mkdir(mode=0o700)
            try:
                for name in ("LICENSE", stem):
                    (payload/name).rename(a.prefix/name)
            except BaseException:
                for name in (stem, "LICENSE"):
                    (a.prefix/name).unlink(missing_ok=True)
                a.prefix.rmdir()
                raise
            receipt.update(archive_sha256=expected[0], executable_sha256=expected[1], license_sha256=expected[2])
            message = "Use --executable " + str((a.prefix/stem).resolve())
    except (OSError, subprocess.SubprocessError) as error:
        code, message = 3, str(error) + " Skip the analysis until the original runtime is available."
    except (ValueError, KeyError, tarfile.TarError) as error:
        code, message = 2, str(error) + " Correct the installation inputs and retry with a new report directory."
    status = {0: "installed", 2: "failed", 3: "skipped-dependency-unavailable"}[code]
    receipt.update(status=status, exit=code)
    (a.report/"installation.json").write_text(json.dumps(receipt, indent=2) + "\n")
    (a.report/"WARNINGS.md").write_text("# FINEMAP installation " + status + "\n\n" + message + "\n")
    print(status.upper() + ". " + message + " See " + str(a.report/"WARNINGS.md"), file=sys.stderr)
    return code

if __name__ == "__main__":
    sys.exit(main())
