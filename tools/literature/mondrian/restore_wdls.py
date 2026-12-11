"""Restore the two official Mondrian WDL workflows and verify the 14 source file hashes."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile


def verified(data, expected, label):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("SHA-256 mismatch for " + label)
    return data


def fetch(url):
    with urlopen(url, timeout=60) as response:
        return response.read()


def restore(destination, imports_zip):
    manifest_path = Path(__file__).resolve().parents[3] / "docs/literature/mondrian/WDL-SOURCES.json"
    manifest = json.loads(manifest_path.read_bytes())
    base_url = "https://raw.githubusercontent.com/mondrian-scwgs/mondrian/" + manifest["revision"] + "/"
    inputs = imports_zip.read_bytes() if imports_zip else fetch(manifest["imports_url"])
    verified(inputs, manifest["imports_sha256"], "released imports ZIP")
    if destination.exists():
        raise FileExistsError("Choose a new output directory: " + str(destination))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temporary:
        source = Path(temporary) / "source"
        source.mkdir()
        with ZipFile(BytesIO(inputs)) as archive:
            for filename, digest in manifest["files"].items():
                target = source / filename
                member = Path(filename).relative_to("mondrian").as_posix()
                data = archive.read(member) if member.startswith("imports/") else fetch(base_url + filename)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(verified(data, digest, filename))
        (source / "LICENSE").write_bytes(verified(fetch(base_url + "LICENSE"), manifest["license_sha256"], "GPL license"))
        source.rename(destination)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--imports-zip", type=Path, help="Local copy of the official v0.0.93 imports ZIP")
    args = cli.parse_args()
    try:
        restore(args.out.resolve(), args.imports_zip)
    except (OSError, ValueError, KeyError) as exc:
        cli.exit(2, "ERROR: " + str(exc) + "\n")
    print("Restored all 14 original Mondrian WDL source files and their license.")


if __name__ == "__main__":
    main()
