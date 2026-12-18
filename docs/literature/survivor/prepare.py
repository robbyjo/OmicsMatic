"""Build one exact SURVIVOR release for the OmicsMatic merge adapter."""

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

RELEASES = {
    "1.0.3": (
        "91544846df0529b9742bac561de29f8841fb2bec",
        "477841342650c589e11c6a0eb6acb2e54ad1748c5efbdf0ba9be088bb6a351a3",
    ),
    "1.0.6": (
        "05c3fe56e5d7779f59ef32801fe0763a42b81ccb",
        "fa39859035833144c445acafc17d707beeb8fe3d10e137e6142975cad667bf7a",
    ),
}
LICENSE = "f1178786ac167262595b8402d6f044cedcc83db9c0cca16bb3ecc406ab55972e"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(a):
    rev, expected = RELEASES[a.version]
    if os.path.lexists(a.out):
        raise ValueError("Choose a new output directory")
    if not sys.platform.startswith("linux") or not all(shutil.which(x) for x in ("make", "g++")):
        raise FileNotFoundError("Use Linux with GNU make, g++ and the zlib development headers")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as name:
        root = Path(name)
        if a.download:
            archive = root / "source.tar.gz"
            url = "https://codeload.github.com/fritzsedlazeck/SURVIVOR/tar.gz/" + rev
            with urllib.request.urlopen(url, timeout=90) as r:
                archive.write_bytes(r.read(4 * 1024 * 1024))
        else:
            archive = a.archive
        if sha(archive) != expected:
            raise ValueError(
                "Unexpected source archive digest. Use the matching commit archive or --download"
            )
        with tarfile.open(archive, "r:gz") as tar:
            for m in tar:
                parts = Path(m.name).parts
                if not parts or parts[0] != "SURVIVOR-" + rev or ".." in parts:
                    raise ValueError("Unexpected source layout")
                if len(parts) < 2 or parts[1] not in ("Debug", "src", "LICENSE") or m.isdir():
                    continue
                if not m.isfile():
                    raise ValueError("Expected regular source files")
                target = root.joinpath(*parts[1:])
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(m) as data, target.open("xb") as out:
                    shutil.copyfileobj(data, out)
        if sha(root / "LICENSE") != LICENSE:
            raise ValueError("Unexpected license file")
        work = root / "Debug"
        built = subprocess.run(["make", "-j2"], cwd=work, capture_output=True, timeout=900)
        if built.returncode:
            print(built.stderr[-1400:].decode(errors="replace"), file=sys.stderr)
            raise OSError("Build unavailable. Check make, g++, zlib headers and space")
        binary = work / "SURVIVOR"
        banner = subprocess.run([binary], capture_output=True, timeout=30, check=True)
        text = (banner.stdout + banner.stderr).decode()
        if (
            not text.startswith("Program: SURVIVOR ")
            or ("Version: " + ("1.0.6" if a.version == "1.0.6" else "") + "\n") not in text
        ):
            raise ValueError("Release banner mismatch")
        dest = root / "runtime"
        dest.mkdir()
        shutil.copy2(binary, dest / "SURVIVOR")
        shutil.copy2(root / "LICENSE", dest / "LICENSE")
        (dest / "runtime.tsv").write_text(
            "release\trevision\tarchive_sha256\texecutable_sha256\tlicense_sha256\n"
            + "\t".join((a.version, rev, expected, sha(dest / "SURVIVOR"), LICENSE))
            + "\n",
            encoding="utf8",
        )
        a.out.mkdir()
        try:
            for f in dest.iterdir():
                f.rename(a.out / f.name)
        except BaseException:
            # Remove only files created in this new installation.
            for filename in ("SURVIVOR", "LICENSE", "runtime.tsv"):
                if not (dest / filename).exists():
                    (a.out / filename).unlink(missing_ok=True)
            a.out.rmdir()
            raise
    print("Prepared", a.version, "at", a.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", required=True, choices=RELEASES)
    p.add_argument("--out", required=True, type=lambda s: Path(s).absolute())
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--archive", type=Path)
    g.add_argument("--download", action="store_true")
    try:
        prepare(p.parse_args())
    except (OSError, subprocess.TimeoutExpired) as ex:
        print(
            "SKIP3. Could not prepare SURVIVOR.",
            ex,
            "Restore the archive or build prerequisites and retry where permitted.",
            file=sys.stderr,
        )
        return 3
    except (ValueError, tarfile.TarError, subprocess.CalledProcessError) as ex:
        print("FAIL2.", ex, "Check the release and output directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
