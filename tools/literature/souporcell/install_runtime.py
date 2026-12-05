"""Install the checksum-pinned Linux x86_64 Souporcell 2.5 core from Bioconda."""
import argparse
import hashlib
import json
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path
from urllib.request import urlopen

VERSION = "2.5"
COMMIT = "12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e"
BINARY_URL = "https://conda.anaconda.org/bioconda/linux-64/souporcell-2.5-hc1c3326_0.tar.bz2"
BINARY_SHA = "b098e165fc542927f82667fadce89726bc40f1146fcaf257989477e4bda04b47"
SOURCE_URL = "https://codeload.github.com/wheaton5/souporcell/tar.gz/refs/tags/v2.5"
SOURCE_SHA = "1404b87e44c4452b2f329abb81ce4a8383ed5b7e94f38ff2815c5bed62ec2c7f"
EXE_HASHES = {"souporcell": "a592cd5736e58695332505713789c5f488cd2489db60f034e4909dc056040c99",
              "troublet": "30a471ebd2aaf0d821aae4bb8c5712b76ade5f57888b6bdc5ef8604bb4cc0f58"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def archive(path, default_path, url, expected):
    if path is None:
        with urlopen(url, timeout=90) as response, default_path.open("xb") as output:
            shutil.copyfileobj(response, output)
        path = default_path
    if sha(path.read_bytes()) != expected:
        raise ValueError(f"Unexpected archive digest: {path}")
    return tarfile.open(path, "r:*")


def payload(archive_file, member):
    info = archive_file.getmember(member)
    if not info.isfile():
        raise ValueError(f"Expected regular archive member: {member}")
    return archive_file.extractfile(info).read()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", type=Path, required=True)
    p.add_argument("--bioconda", type=Path)
    p.add_argument("--source", type=Path)
    opts = p.parse_args()
    dest = opts.prefix.expanduser().absolute()
    if dest.exists() or dest.is_symlink():
        p.error(f"Choose a new install directory: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".souporcell-install-", dir=dest.parent) as work:
        base = Path(work)
        root = base / "install"
        (root / "bin").mkdir(parents=True)
        notices = root / "licenses"
        notices.mkdir()
        with archive(opts.bioconda, base / "conda", BINARY_URL, BINARY_SHA) as conda, \
                archive(opts.source, base / "source", SOURCE_URL, SOURCE_SHA) as source:
            recipe = payload(conda, "info/recipe/meta.yaml").decode()
            if SOURCE_SHA not in recipe:
                raise ValueError("Missing release source digest in the distributor recipe")
            prefix = source.getnames()[0].split("/")[0] + "/"
            license_text = payload(source, prefix + "LICENSE")
            if license_text != payload(conda, "info/licenses/LICENSE") or b"MIT License" not in license_text:
                raise ValueError("License differs between source and binary archives")
            (notices / "LICENSE").write_bytes(license_text)
            binaries = {}
            for name, expected in EXE_HASHES.items():
                data = payload(conda, f"bin/{name}/target/release/{name}")
                if sha(data) != expected:
                    raise ValueError(f"Unexpected {name} executable")
                exe = root / "bin" / name
                exe.write_bytes(data)
                exe.chmod(0o755)
                help_text = subprocess.check_output([str(exe), "--help"], text=True)
                if "USAGE:" not in help_text:
                    raise ValueError(f"Unexpected help from {name}")
                licenses = payload(conda, f"info/licenses/{name}/{name}-THIRDPARTY.yml")
                (notices / f"{name}-THIRDPARTY.yml").write_bytes(licenses)
                binaries[name] = {"sha256": expected, "bytes": len(data),
                                  "version_stdout": subprocess.check_output([str(exe), "--version"], text=True).strip()}
            companion = payload(source, prefix + "shared_samples.py")
            if companion != payload(conda, "bin/shared_samples.py"):
                raise ValueError("Upstream shared_samples script differs from packaged version")
            (root / "bin" / "shared_samples.py").write_bytes(companion)
            result = {"tool": "souporcell", "version": VERSION, "commit": COMMIT,
                      "license": "MIT", "source": SOURCE_URL, "source_sha256": SOURCE_SHA,
                      "binary_package": BINARY_URL, "binary_package_sha256": BINARY_SHA,
                      "binaries": binaries, "shared_samples_sha256": sha(companion),
                      "distributor_patch": "souporcell/Cargo.toml vcf crate pinned to 0.1.0"}
            (root / "RUNTIME.json").write_text(json.dumps(result, indent=2) + "\n")
        root.rename(dest)
    print(f"Installed Souporcell {VERSION} core in {dest}")


if __name__ == "__main__":
    main()
