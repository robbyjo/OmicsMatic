"""Build the standalone 0.0.2 academic release from a verified local source archive."""

import argparse
import hashlib
import os
import shutil
import subprocess
import tarfile
from pathlib import Path


SOURCE_SHA = "9a3780fd0ad5668324607d7706f46aebc7661f7293d4f925dc90decb39d480f6"
LICENSE_SHA = "60145a736c6f60ecedcba0ca4e8c9469ed0bab07d1f66bc140b15ba2020b3d11"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="Original finestructure-0.0.2.tar.gz")
    parser.add_argument("--work", required=True, type=Path, help="New build directory")
    parser.add_argument("--gsl-prefix", required=True, type=Path, help="Existing GSL installation")
    parser.add_argument("--prefix", required=True, type=Path, help="New private installation directory")
    args = parser.parse_args()
    if digest(args.source) != SOURCE_SHA:
        parser.error("Archive hash differs from the verified 0.0.2 source")
    work, prefix, gsl = (p.resolve() for p in (args.work, args.prefix, args.gsl_prefix))
    if prefix.exists() or not (gsl / "include/gsl/gsl_rng.h").is_file():
        parser.error("A new destination and an existing GSL development installation are required")
    work.mkdir(mode=0o700)
    with tarfile.open(args.source, "r:gz") as archive:
        members = archive.getmembers()
        assert len(members) == 173
        for entry in members:
            pathname = (work / entry.name).resolve()
            assert pathname.is_relative_to(work) and (entry.isfile() or entry.isdir())
            if entry.isdir():
                pathname.mkdir(exist_ok=True)
            else:
                pathname.write_bytes(archive.extractfile(entry).read())
                pathname.chmod(entry.mode & 0o755)
    src = work / "finestructure-0.0.2"
    assert digest(src / "COPYING") == LICENSE_SHA
    source_hashes = {p: digest(p) for p in src.rglob("*") if p.suffix in (".cpp", ".h")}
    env = dict(os.environ, PATH=str(gsl / "bin") + ":" + os.environ["PATH"], CC="/usr/bin/gcc",
               CXX="/usr/bin/g++", CXXFLAGS="-std=gnu++98 -include unistd.h",
               CPPFLAGS="-I" + str(gsl / "include"), LIBS="-lgsl -lgslcblas -lm",
               LDFLAGS=f"-Wl,--no-as-needed -L{gsl}/lib -Wl,-rpath,{gsl}/lib")
    subprocess.run([str(src / "configure"), "--prefix=" + str(prefix)], cwd=src, env=env, check=True)
    subprocess.run(["/usr/bin/make", "-j4"], cwd=src, env=env, check=True)
    assert all(digest(path) == value for path, value in source_hashes.items())
    version = subprocess.check_output([str(src / "finestructure"), "-V"], text=True).strip()
    assert version.startswith("finestructure 0.0.2 build date")
    prefix.mkdir(parents=True, mode=0o700)
    for folder in ("bin", "licenses", "source"):
        (prefix / folder).mkdir(mode=0o700)
    shutil.copy2(src / "finestructure", prefix / "bin/finestructure")
    for item in ("COPYING", "eigen/COPYING", "eigen/COPYING.LESSER", "AUTHORS"):
        shutil.copy2(src / item, (prefix / "licenses") / item.replace("/", "-"))
    shutil.copy2(args.source, prefix / "source/finestructure-0.0.2.tar.gz")
    print(version, digest(prefix / "bin/finestructure"))


if __name__ == "__main__":
    main()
