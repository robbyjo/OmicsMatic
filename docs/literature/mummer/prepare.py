"""Build an isolated Linux MUMmer release from verified upstream files."""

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
    "4.0.0beta2": (
        "d4e2e99703c5921f1c975297e968fbaf85d844a5",
        "cece76e418bf9c294f348972e5b23a0230beeba7fd7d042d5584ce075ccd1b93",
    ),
    "4.0.0": (
        "8b73265e8cfd5516eabc19f07e6d90f2a54505ca",
        "4490f261fedea08c103689e2de709254d72de9e59265dd57d7516b4449d90c75",
    ),
}
LICENSE = "bfa1e6460e4086c49f80a22ee90305e11461c77983c20f2beaa480953a66fa05"
TOOLS = ("nucmer", "delta-filter", "show-coords")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def download(url, target):
    with urllib.request.urlopen(url, timeout=90) as response:
        target.write_bytes(response.read(4 * 1024 * 1024))


def build(cmd, root):
    process = subprocess.run(cmd, cwd=root, capture_output=True, timeout=900)
    if process.returncode:
        print((process.stdout + process.stderr)[-1600:].decode(errors="replace"), file=sys.stderr)
        raise OSError("Build unavailable. Check the C++ toolchain, headers, make, Perl and disk space")


def prepare(a):
    if os.path.lexists(a.out):
        raise ValueError("Choose a new installation directory")
    if not sys.platform.startswith("linux") or not all(shutil.which(x) for x in ("make", "g++", "perl")):
        raise FileNotFoundError("Use Linux with GNU make, g++ and Perl")
    revision, expected = RELEASES[a.version]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as name:
        temp = Path(name)
        if a.download:
            arc = temp / "source.tar.gz"
            license_file = temp / "LICENSE.md"
            download(
                f"https://github.com/mummer4/mummer/releases/download/v{a.version}/mummer-{a.version}.tar.gz",
                arc,
            )
            download(
                f"https://raw.githubusercontent.com/mummer4/mummer/{revision}/LICENSE.md", license_file
            )
        else:
            arc, license_file = a.local
        if sha(arc) != expected or sha(license_file) != LICENSE:
            raise ValueError("Unexpected release archive or license digest")
        with tarfile.open(arc, "r:gz") as tar:
            for m in tar:
                parts = Path(m.name).parts
                if (
                    not parts
                    or parts[0] != "mummer-" + a.version
                    or ".." in parts
                    or not (m.isfile() or m.isdir())
                ):
                    raise ValueError("Unexpected archive layout")
                p = temp.joinpath(*parts)
                if m.isdir():
                    p.mkdir(parents=True, exist_ok=True)
                else:
                    p.parent.mkdir(parents=True, exist_ok=True)
                    with tar.extractfile(m) as src, p.open("xb") as target:
                        shutil.copyfileobj(src, target)
                    p.chmod(0o700 if m.mode & 0o111 else 0o600)
                    # Release tarballs contain pre-generated Makefiles. Preserve their dependency order.
                    os.utime(p, (m.mtime, m.mtime))
        root = temp / ("mummer-" + a.version)
        build(["./configure", "--prefix=" + str(root / "prefix"), "--disable-shared"], root)
        # Supply standard headers missing in beta2 when built with current GCC.
        extra = (
            ["CPPFLAGS=-include cstdint -include limits -include cstddef"]
            if a.version.endswith("beta2")
            else []
        )
        build(["make", "-j2", *extra, *TOOLS], root)
        check = subprocess.run([root / "nucmer", "--version"], capture_output=True, text=True, timeout=30)
        if check.returncode or (check.stdout + check.stderr).strip() != a.version:
            raise ValueError("Unexpected NUCmer version")
        dest = temp / "ready"
        dest.mkdir()
        for tool in TOOLS:
            shutil.copy2(root / tool, dest / tool)
        shutil.copyfile(license_file, dest / "LICENSE.md")
        line = "\t".join([a.version, expected, LICENSE, *[sha(dest / t) for t in TOOLS]])
        (dest / "runtime.tsv").write_text(
            "version\tarchive_sha256\tlicense_sha256\tnucmer_sha256\tdelta_filter_sha256\tshow_coords_sha256\n"
            + line
            + "\n"
        )
        a.out.mkdir()
        moved = []
        try:
            for filename in [*TOOLS, "LICENSE.md", "runtime.tsv"]:
                (dest / filename).rename(a.out / filename)
                moved.append(a.out / filename)
        except BaseException:
            for f in moved:
                f.unlink(missing_ok=True)
            a.out.rmdir()
            raise
    print("Prepared", a.version, "at", a.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", required=True, choices=RELEASES)
    p.add_argument("--out", type=lambda s: Path(s).absolute(), required=True)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--download", action="store_true")
    group.add_argument("--local", nargs=2, type=Path, metavar=("ARCHIVE", "LICENSE"))
    try:
        prepare(p.parse_args())
    except (OSError, subprocess.TimeoutExpired) as ex:
        print(
            "SKIP3. Unable to build MUMmer.",
            ex,
            "Restore prerequisites or skip analysis where installation is disallowed.",
            file=sys.stderr,
        )
        return 3
    except (ValueError, tarfile.TarError) as ex:
        print("FAIL2.", ex, "Verify inputs and choose a new destination.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
