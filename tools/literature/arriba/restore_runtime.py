"""Restore the original x86-64 Linux Arriba and STAR pair used in the human cancer controls."""
import argparse
import hashlib
import os
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

from run_human_validation import PROFILES, sha

ARCHIVES = {
    "1.2.0": ("1370166176c7a8401f7f9a5eb501fd625f79753c279de1c378fddf4faddb9764",
              "6a5b88b597bbec1fa73c69eafafa2abe7d77978a", "359adc2fdd762ff0894c1dca0ade847e383ce619a854ec97fb0f7c6bab412a97"),
    "2.3.0": ("bf7156be297a34fae274b7d2383cd37b90013860c2bfc637ff1b9f3d1f8de666",
              "921a50b1b4730a2c8b6bffc03b85081e9de3f777", "551e5bc4f91bf85b75c848aabba5acbcff4f4adf75e606cd17787038a155e69f"),
}


def fetch(url, path, expected):
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
            name = Path(temp.name)
            try:
                with urllib.request.urlopen(url, timeout=90) as response:
                    shutil.copyfileobj(response, temp)
                temp.close()
                if sha(name) != expected:
                    raise ValueError("Unexpected SHA-256 from " + url)
                os.link(name, path)
            finally:
                name.unlink(missing_ok=True)
    if sha(path) != expected:
        raise ValueError("Existing package differs from its release digest: " + str(path))


def admit(data, path, digest, executable=False):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Release member checksum differs: " + str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            temp = Path(tmp.name)
            try:
                tmp.write(data)
                tmp.flush()
                if executable:
                    temp.chmod(0o755)
                os.link(temp, path)
            finally:
                temp.unlink(missing_ok=True)
    if sha(path) != digest:
        raise ValueError("Different existing runtime member: " + str(path))


def restore(version, prefix, cache):
    if os.uname().sysname != "Linux" or os.uname().machine != "x86_64":
        raise ValueError("These binaries require x86-64 Linux")
    cache.mkdir(parents=True, exist_ok=True)
    star_version, star_hash, arriba_hash = PROFILES[version]
    archive_hash, star_commit, license_hash = ARCHIVES[version]
    bundle = "arriba_v" + version
    archive = cache / (bundle + ".tar.gz")
    fetch("https://github.com/suhrig/arriba/releases/download/v" + version + "/" + archive.name, archive, archive_hash)
    target = prefix / "arriba" / version
    with tarfile.open(archive) as source:
        binary = source.extractfile(bundle + "/arriba").read()
        license_text = source.extractfile(bundle + "/LICENSE").read()
    admit(binary, target / "bin/arriba", arriba_hash, True)
    admit(license_text, target / "LICENSE", hashlib.sha256(license_text).hexdigest())
    root = "https://raw.githubusercontent.com/alexdobin/STAR/" + star_commit + "/"
    exe = cache / ("STAR-" + star_version)
    license_file = cache / ("STAR-" + star_version + ".LICENSE")
    fetch(root + "bin/Linux_x86_64_static/STAR", exe, star_hash)
    fetch(root + "LICENSE", license_file, license_hash)
    star = prefix / "star" / star_version
    admit(exe.read_bytes(), star / "bin/STAR", star_hash, True)
    admit(license_file.read_bytes(), star / "LICENSE", license_hash)
    output = subprocess.run([target / "bin/arriba", "-h"], capture_output=True, text=True)
    if "Version: " + version not in output.stderr + output.stdout:
        raise ValueError("Unexpected Arriba runtime version")
    actual = subprocess.check_output([star / "bin/STAR", "--version"], text=True).strip()
    if actual.removeprefix("STAR_") != star_version:
        raise ValueError("Unexpected STAR runtime version")
    print(target / "bin/arriba")
    print(star / "bin/STAR")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", required=True, choices=ARCHIVES)
    p.add_argument("--prefix", required=True, type=Path)
    p.add_argument("--cache", required=True, type=Path)
    a = p.parse_args()
    restore(a.version, a.prefix.expanduser(), a.cache)
