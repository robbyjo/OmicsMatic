"""Verify or install the unmodified MIT VarDictJava 1.8.3 Linux distribution."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import zipfile

VERSION = "1.8.3"
COMMIT = "a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9"
URL = "https://github.com/AstraZeneca-NGS/VarDictJava/releases/download/v1.8.3/VarDict-1.8.3.zip"
SIZE = 7633969
SHA = "c1940c1b0308a431879010b52036c02c39ca0f97af04fd56c2f1b6febe75734b"
FILES = {
    "lib/VarDict-1.8.3.jar": "b52133214386932fe0b8b0a7c4a36531b444508a06bbcb84de9d7b20f462697b",
    "lib/commons-cli-1.2.jar": "e7cd8951956d349b568b7ccfd4f5b2529a8c113e67c32b028f52ffda371259d9",
    "lib/commons-math3-3.6.1.jar": "1e56d7b058d28b65abd256b8458e3885b674c1d588fa43cd7d1cbb9c7ef2b308",
    "lib/jregex-1.2_01.jar": "fb66a55aecf33337dab0f23ad3821ed2b70aea41c5bd1415059344dccfbbb25a",
    "lib/htsjdk-2.21.1.jar": "b11093b94452445a9b0c4212a18fe424632376cff3e4f25fe3afb06226e0eed3",
    "bin/VarDict.bat": "2a7abb5d703d74cc71b71efca177d4823f93c67affc274c5e36bee86151aab1e",
    "bin/VarDict": "3d957f0d32b4fdaea7d9fd06e33acc4a9c9ad94e8ee9a8dfaa9dc3966966779b",
    "bin/teststrandbias.R": "fb3ea7efd0752541faca3c3d0a4a6b25fc54d93829778e73acc18ca9dd242899",
    "bin/testsomatic.R": "4dfdb265b0f7895f0bf1703d49728007002b2efacc7b9d4fe2b62c9a67950361",
    "bin/var2vcf_valid.pl": "d8279633676c4c8cdd73a9ecb5de692eb5c1e331b84a7f06f74030ecc764d24f",
    "bin/var2vcf_paired.pl": "988a3da51de04fe358c3592bd4abe1ff1d65ae976fe7dd4bcd9c0fbaea83ec41",
}


def probe(home):
    for name, expected in FILES.items():
        p = home / name
        if not p.is_file() or p.is_symlink() or hashlib.sha256(p.read_bytes()).hexdigest() != expected:
            raise ValueError("Missing or mismatching release member: " + name)
    found = {n: shutil.which(n) for n in ("java", "Rscript", "perl")}
    if not all(found.values()):
        raise FileNotFoundError("Put Java, Rscript and Perl on PATH and retry.")
    cmd = subprocess.run([home / "bin/VarDict", "-h"], capture_output=True, text=True, timeout=30)
    help_text = (cmd.stdout + cmd.stderr).strip()
    if "usage: vardict" not in help_text or "region_info" not in help_text:
        raise RuntimeError("Release launcher did not print its expected usage. Check the configured Java installation.")
    return {"version": VERSION, "source_commit": COMMIT, "archive_sha256": SHA, "members_sha256": FILES,
            "launcher_help_verified": True, "launcher_help_exit": cmd.returncode, "tools": found}


def setup(args):
    home = args.home.expanduser().absolute()
    if home.is_symlink():
        raise ValueError("Refusing a symlink installation target.")
    if home.exists():
        return probe(home)
    if not args.install:
        raise FileNotFoundError("Install with --install --archive FILE or --install --download and rerun.")
    if (args.archive is None) == (not args.download):
        raise ValueError("Select either --archive FILE or --download for installation.")
    home.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(prefix=".vardict-1.8.3-", dir=home.parent) as temp:
        tmp = Path(temp)
        archive = args.archive
        if archive is None:
            archive = tmp / "VarDict-1.8.3.zip"
            with urlopen(URL, timeout=120) as reader, archive.open("xb") as out:
                shutil.copyfileobj(reader, out)
        if archive.stat().st_size != SIZE or hashlib.sha256(archive.read_bytes()).hexdigest() != SHA:
            raise ValueError("Distribution integrity failed. Restore the exact v1.8.3 archive.")
        stage = tmp / "runtime"
        with zipfile.ZipFile(archive) as release:
            for name, expected in FILES.items():
                data = release.read("VarDict-1.8.3/" + name)
                if hashlib.sha256(data).hexdigest() != expected:
                    raise ValueError("Unexpected archive member " + name)
                p = stage / name
                p.parent.mkdir(exist_ok=True, parents=True)
                p.write_bytes(data)
                p.chmod(0o755 if name.startswith("bin/") else 0o644)
        result = probe(stage)
        (stage / "RUNTIME.json").write_text(json.dumps(result, indent=2) + "\n")
        try:
            stage.rename(home)
        except OSError:
            if not home.is_dir():
                raise
            return probe(home)
        return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--home", type=Path, default=Path.home()/".local/opt/omicsmatic/vardict/1.8.3")
    p.add_argument("--archive", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--install", action="store_true")
    try:
        print(json.dumps(setup(p.parse_args()), indent=2))
    except FileNotFoundError as e:
        print("SKIPPED: " + str(e), file=sys.stderr)
        sys.exit(3)
    except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as e:
        print("FAILED: " + str(e), file=sys.stderr)
        sys.exit(2)
