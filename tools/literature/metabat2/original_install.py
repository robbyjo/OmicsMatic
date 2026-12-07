"""Restore the original MetaBAT2 2.12.1 Linux binaries, Perl utility and notices from two pinned upstream archives."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile


SOURCE = "e3aca0656f56f815135521360dc56667ec26af25143c3a31d645fef1a96abbc2"
PACKAGE = "eab885913f391b9fb360b270fc35a5b65ff65db90cfaf54888ad874fc60c4e1e"
COMMIT = "37db58fe3fda88f118dfdf18899d953eeac8e852"
EXECUTABLES = {
    "metabat2": "9aeda6ef0b57e97aaf61904a21d65a483c6b2629d0763dad27c6ec36e852c9d6",
    "jgi_summarize_bam_contig_depths": "0c801897c078eb782ab4b5ca66ba33e121627b81e156a38afe355a56cc882d3c",
}


def checksum(data):
    return hashlib.sha256(data).hexdigest()


def install(path, data, mode):
    if path.exists():
        if path.is_symlink() or path.read_bytes() != data:
            raise FileExistsError(path)
        return
    with path.open("xb") as target:
        target.write(data)
    path.chmod(mode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--prefix", required=True, type=Path)
    a = parser.parse_args()
    binary_file = a.inputs / "metabat2-2.12.1-1.tar.bz2"
    source_file = a.inputs / "metabat-v2.12.1.tar.gz"
    assert checksum(binary_file.read_bytes()) == PACKAGE and checksum(source_file.read_bytes()) == SOURCE
    prefix = a.prefix.resolve()
    prefix.mkdir(parents=True, mode=0o700, exist_ok=True)
    (prefix / "bin").mkdir(exist_ok=True)
    with tarfile.open(source_file) as source, tarfile.open(binary_file) as binary:
        stem = "berkeleylab-metabat-" + COMMIT[:12] + "/"
        licence = source.extractfile(stem + "license.txt").read()
        assert licence == binary.extractfile("info/LICENSE.txt").read()
        install(prefix / "LICENSE.txt", licence, 0o644)
        install(prefix / "Legal.txt", source.extractfile(stem + "Legal.txt").read(), 0o644)
        helper = source.extractfile(stem + "aggregateBinDepths.pl").read()
        assert helper == binary.extractfile("bin/aggregateBinDepths.pl").read()
        install(prefix / "bin/aggregateBinDepths.pl", helper, 0o755)
        for name, expected in EXECUTABLES.items():
            data = binary.extractfile("bin/" + name).read()
            assert checksum(data) == expected
            path = prefix / "bin" / name
            install(path, data, 0o755)
            header = subprocess.run([path, "-h"], check=True, capture_output=True)
            assert (b"version 2.12.1" if name == "metabat2" else b"Usage: jgi_summarize_bam_contig_depths") in header.stdout + header.stderr
    result = dict(release="2.12.1", source_commit=COMMIT, source_archive_sha256=SOURCE,
                  package_archive_sha256=PACKAGE, executable_sha256=EXECUTABLES,
                  perl_helper_sha256=checksum(helper), license_sha256=checksum(licence))
    install(prefix / "ORIGINAL-BUILD.json", (json.dumps(result, indent=2) + "\n").encode(), 0o644)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
