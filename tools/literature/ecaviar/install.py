"""Build a private original eCAVIAR executable with release-tree Armadillo and existing GSL."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
from urllib.request import urlopen

COMMIT = "135b58baffac92b5e9b45f8db78315a9b4d713bc"
ARCHIVE = "1cd0dea53a07ce59475de9d47c9e8e9f165c52798976d144e476b4e28a02e357"
URL = "https://codeload.github.com/fhormoz/caviar/tar.gz/" + COMMIT


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def install(work, prefix, gsl_headers, gsl_lib):
    if prefix.exists():
        raise ValueError("Select a new private install prefix")
    work.mkdir(exist_ok=True, parents=True)
    archive = work / "caviar.tar.gz"
    if not archive.exists():
        with urlopen(URL, timeout=120) as source, archive.open("xb") as dest:
            shutil.copyfileobj(source, dest)
    if sha(archive) != ARCHIVE:
        raise ValueError("Original source archive SHA-256 differs")
    tree = work / ("caviar-" + COMMIT)
    if tree.exists():
        raise ValueError("Choose a fresh source extraction directory")
    with tarfile.open(archive) as src:
        for item in src.getmembers():
            path = Path(item.name)
            if not path.parts or path.parts[0] != tree.name or ".." in path.parts or not (item.isfile() or item.isdir()):
                raise ValueError("Unexpected source archive member")
        src.extractall(work, filter="data")
    code = tree / "CAVIAR-C++"
    memberships = ["Makefile", "CaviarModel.h", "PostCal.cpp", "PostCal.h", "Util.cpp", "Util.h", "ecaviar.cpp",
                   "armadillo/include/armadillo_bits/arma_version.hpp"]
    files = {member: sha(code / member) for member in memberships}
    if not (gsl_headers / "gsl/gsl_version.h").is_file() or not (gsl_lib / "libgsl.so").is_file():
        raise ValueError("Provide the GSL include and library directories")
    gsl_version = re.search(r'#define GSL_VERSION "([^"]+)"', (gsl_headers / "gsl/gsl_version.h").read_text()).group(1)
    env = dict(os.environ, CPLUS_INCLUDE_PATH=str(gsl_headers), LIBRARY_PATH=str(gsl_lib), PWD=str(code))
    # Use the original Makefile and its vendored Armadillo. The rpath keeps both
    # GSL and its transitive CBLAS dependency discoverable without a shell wrapper.
    cc = "g++ -std=gnu++11 -Wl,--disable-new-dtags,-rpath," + str(gsl_lib)
    subprocess.run(["make", "eCAVIAR", "CC=" + cc, "DIC=" + str(code)], cwd=code, env=env, check=True)
    binary = code / "eCAVIAR"
    ldd = subprocess.check_output(["ldd", str(binary)], text=True)
    if "not found" in ldd:
        raise ValueError("A linked runtime library is unavailable")
    libraries = {}
    for name, filename in re.findall(r"^\s*(\S+) => (/\S+)", ldd, re.M):
        path = Path(filename).resolve()
        libraries[name] = dict(path=str(path), sha256=sha(path))
    if not any(name.startswith("libgsl.") for name in libraries):
        raise ValueError("Expected original GSL dependency is missing")
    compiler = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
    manifest = dict(source_commit=COMMIT, source_archive_sha256=ARCHIVE, source_url=URL, executable_sha256=sha(binary),
                    source_members_sha256=files, compiler=compiler, libraries=libraries,
                    armadillo="6.600.5 (bundled)", gsl=gsl_version, private_install=True,
                    build_command=["make", "eCAVIAR", "CC=" + cc, "DIC=" + str(code)],
                    license_notices={"README.md": "GNU Affero GPL, version unspecified",
                                     "eCAVIAR help banner": "GNU General Public License, v2"})
    prefix.mkdir(parents=True, mode=0o700)
    try:
        (prefix / "bin").mkdir(mode=0o700)
        (prefix / "RUNTIME.json").write_text(json.dumps(manifest, indent=2)+"\n")
        shutil.copy2(binary, prefix / "bin/eCAVIAR")
        (prefix / "bin/eCAVIAR").chmod(0o700)
        if sha(prefix / "bin/eCAVIAR") != manifest["executable_sha256"]:
            raise ValueError("Installed executable differs")
    except BaseException:
        (prefix / "bin/eCAVIAR").unlink(missing_ok=True)
        (prefix / "RUNTIME.json").unlink(missing_ok=True)
        if (prefix / "bin").is_dir():
            (prefix / "bin").rmdir()
        prefix.rmdir()
        raise
    return manifest


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "prefix", "gsl-include", "gsl-lib"):
        cli.add_argument("--" + name, required=True, type=Path)
    args = cli.parse_args()
    os.umask(0o077)
    info = install(args.work.resolve(), args.prefix.absolute(), args.gsl_include.resolve(), args.gsl_lib.resolve())
    print("Verified original eCAVIAR", info["executable_sha256"])
