"""Install the checksum-pinned Linux x86-64 program from the authors' GPL release."""
import argparse
import hashlib
import io
from pathlib import Path
import platform
import tarfile
import tempfile
import urllib.request

URL = "https://gusevlab.org/projects/germline/release/germline-1-5-3.tar.gz"
ARCHIVE_BYTES = 928699
ARCHIVE_SHA = "fd54d81ddcf2c20a5ad1741d8ccd87c23b440070b2dbff13fee2b7bd4b873378"
BINARY_SHA = "e916edb0150c7fbabf197d2ab0da4b97e20e5dfc66076836a706ee2a8bebc7e0"
README_SHA = "f48b4b09a18866c811805f33c5b2fe34dc28663d0907afd8ad2d8eca5fb69dc0"
MEMBERS = {"test/CEU.22.map": "f96a1b4e624de62bd5d7d968ea885a5db3177b3127b6c02c1a6df5d7e360e104",
           "test/CEU.22.ped": "c38431f14d19199fb2a4f87e0369dc93e5fa71ac1664281475524df7720ce103",
           "test/expected.match": "f84c9ec2cd0ec83f5f6613f0789ed9a2e16bb2071cd7c04ecb32ef5b93ad2c4c"}


def release():
    with urllib.request.urlopen(URL, timeout=60) as stream:
        data = stream.read(ARCHIVE_BYTES + 1)
    if len(data) != ARCHIVE_BYTES or hashlib.sha256(data).hexdigest() != ARCHIVE_SHA:
        raise ValueError("The upstream archive changed. Review its version and license before updating the pin.")
    return tarfile.open(fileobj=io.BytesIO(data), mode="r:gz")


def member(archive, name, digest):
    item = archive.getmember("germline-1-5-3/" + name)
    if not item.isfile():
        raise ValueError("Expected a regular archive member: " + name)
    with archive.extractfile(item) as stream:
        data = stream.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Unexpected member digest: " + name)
    return data


def install(destination):
    if platform.system() != "Linux" or platform.machine().lower() not in {"x86_64", "amd64"}:
        raise SystemExit("The archived binary requires Linux x86-64. Supply a compatible local build from the pinned source archive.")
    dest = destination.resolve()
    if dest.exists():
        raise FileExistsError("Choose a fresh install directory: " + str(dest))
    dest.parent.mkdir(parents=True, exist_ok=True)
    with release() as archive, tempfile.TemporaryDirectory(dir=dest.parent) as stage:
        payload = Path(stage) / "payload"
        payload.mkdir()
        (payload / "README").write_bytes(member(archive, "README", README_SHA))
        binary = payload / "germline"
        binary.write_bytes(member(archive, "bin/germline", BINARY_SHA))
        binary.chmod(0o755)
        # mkdir is exclusive, including when another process installs concurrently.
        dest.mkdir()
        try:
            (payload / "README").rename(dest / "README")
            binary.rename(dest / "germline")
        except OSError:
            (dest / "README").unlink(missing_ok=True)
            dest.rmdir()
            raise
    print(dest / "germline", BINARY_SHA)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    install(parser.parse_args().destination)
