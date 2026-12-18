# SPDX-License-Identifier: GPL-3.0-or-later
"""Private, opt-in installation of the P017 HyPhy engine and matching templates."""
import argparse
import io
import zipfile
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

URL = "https://conda.anaconda.org/bioconda/linux-64/hyphy-2.5.14-ha076c6e_0.tar.bz2"
SHA = "f0ca108caaa154f5ec621fd01b0fc519c24249d010c2813fa9db277bc9b67432"
SCRIPT = "share/hyphy/TemplateBatchFiles/SelectionAnalyses/BUSTED.bf"


SSL_URL = "https://conda.anaconda.org/conda-forge/linux-64/openssl-1.1.1w-hd590300_0.conda"
SSL_HASH = "4fe19885c77f0758084feb54954bd1977dfeeab7134fba0a1d9c0cfff821d6bd"


def compatibility(root, tmp, archive):
    if not archive:
        archive = Path(tmp) / "openssl.conda"
        with urlopen(SSL_URL, timeout=90) as src, archive.open("xb") as out:
            shutil.copyfileobj(src, out)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SSL_HASH:
        raise ValueError("Compatibility package checksum mismatch")
    lib = root / "lib"
    lib.mkdir()
    with zipfile.ZipFile(archive) as z:
        for kind in ("pkg", "info"):
            path, = [k for k in z.namelist() if k.startswith(kind + "-") and k.endswith(".tar.zst")]
            payload = subprocess.run(["zstd", "-d", "-c", "-q"], input=z.read(path), check=True,
                                     stdout=subprocess.PIPE).stdout
            with tarfile.open(fileobj=io.BytesIO(payload)) as tar:
                for item in tar:
                    if item.name in ("lib/libssl.so.1.1", "lib/libcrypto.so.1.1"):
                        dest = lib / Path(item.name).name
                    elif item.name.startswith("info/licenses/") and item.isfile():
                        dest = lib / ("openssl-" + Path(item.name).name)
                    else:
                        continue
                    if not item.isfile():
                        raise ValueError("Expected plain files")
                    with tar.extractfile(item) as src, dest.open("xb") as out:
                        shutil.copyfileobj(src, out)
    if not all((lib / s).is_file() for s in ("libcrypto.so.1.1", "libssl.so.1.1")):
        raise ValueError("Incomplete legacy runtime")


def install(root, archive, ssl):
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise OSError("Use Linux x86-64 with libcurl, libstdc++ and OpenMP")
    root.mkdir(mode=0o700)
    with TemporaryDirectory(dir=root) as tmp:
        compatibility(root, tmp, ssl)
        if not archive:
            archive = Path(tmp) / "hyphy.tar.bz2"
            with urlopen(URL, timeout=90) as src, archive.open("xb") as out:
                shutil.copyfileobj(src, out)
        if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA:
            raise ValueError("Bioconda archive checksum mismatch")
        with tarfile.open(archive, "r:bz2") as tar:
            for m in tar:
                if m.name not in ("info/licenses/LICENSE", "bin/hyphy") and not m.name.startswith("share/hyphy/"):
                    continue
                if not m.isfile() or ".." in Path(m.name).parts or Path(m.name).is_absolute():
                    raise ValueError("Unexpected package member")
                dest = root / m.name
                dest.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(m) as src, dest.open("xb") as out:
                    shutil.copyfileobj(src, out)
                dest.chmod(0o700 if m.name == "bin/hyphy" else 0o600)
    exe = root / "bin/hyphy"
    if hashlib.sha256((root / SCRIPT).read_bytes()).hexdigest() != "255b8d0194b21103c2e4a7d136dfe8523d605c9dcc8779aa0ecfc4fefa714576":
        raise ValueError("BUSTED library mismatch")
    test = subprocess.run([exe, "--version"], capture_output=True, text=True,
                          env=dict(os.environ, OMP_NUM_THREADS="1", LD_LIBRARY_PATH=str(root / "lib")), timeout=30)
    if test.returncode or "2.5.14" not in test.stdout + test.stderr:
        raise OSError("Check dynamic libraries. " + (test.stdout + test.stderr)[-300:])
    print(test.stdout.strip(), test.stderr.strip())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    sources = ap.add_mutually_exclusive_group()
    sources.add_argument("--allow-download", action="store_true")
    sources.add_argument("--archive", type=Path)
    ap.add_argument("--ssl-archive", type=Path)
    args = ap.parse_args()
    if not args.allow_download and not (args.archive and args.ssl_archive):
        ap.exit(3, "SKIP3. Supply the pinned --archive and --ssl-archive or authorize --allow-download. Otherwise skip.\n")
    try:
        install(args.out.resolve(), args.archive, args.ssl_archive)
    except (ValueError, OSError, tarfile.TarError, zipfile.BadZipFile, subprocess.SubprocessError) as e:
        ap.exit(3, f"SKIP3. {e}. Check dependencies and permissions, retry with a fresh directory or skip.\n")
