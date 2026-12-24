#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare only the fixed P006 human TULP3 and lithocholic acid software-check inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from urllib.error import URLError
from urllib.request import urlopen

URLS = {
    "AF-O75386-F1-model_v6.pdb": "https://alphafold.ebi.ac.uk/files/AF-O75386-F1-model_v6.pdb",
    "9903.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/9903/SDF?record_type=3d",
    "vina": "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.1.2-boost-new/vina_1.1.2-boost-new_linux_x86_64",
}
EXPECTED = {
    "AF-O75386-F1-model_v6.pdb": "ace08ed3a9fa576d2e994d570b376c756e11008247b90707ed94dfd504b2a16b",
    "9903.sdf": "ed6a48b0e6fc9526c364a181ce6801f8269f578e529892db2a4625488ceeae72",
    "vina": "776a0f2553040bfd07c3f6a2bde0ff13edada27b79dacacffa9065e1c92bfa8b",
    "O75386.pdbqt": "2991d59ad0560090e5dc383846920fa5431e22e0a138a67d67303275f9d97a63",
    "9903.pdbqt": "3229d053f71634cbf292d780e6f4a790992cb5012b23af4368759598418250c0",
}
WHEELS = {
    "meeko": [
        "0.7.1",
        "e50f5fdb9f94f44e6ee20616936cf033be9c93c7825bd69493a9cd9a3c5dc28d"
    ],
    "rdkit": [
        "2025.9.3",
        "8a1cac2699a57ca700c0b757b89827fabebdf18b8b51c26ece6cb2d936ff3386"
    ],
    "gemmi": [
        "0.7.3",
        "d58859b1e32ea996bc52f935c0ed9d55df757db7bb0307123024b9b4550168c5"
    ],
    "scipy": [
        "1.15.3",
        "271e3713e645149ea5ea3e97b57fdab61ce61333f97cfae392c28ba786f9bb49"
    ],
    "numpy": [
        "2.2.6",
        "fd83c01228a688733f1ded5201c678f0c53ecc1006ffbc404db9f7a899ac6249"
    ],
    "pillow": [
        "13.0.0",
        "42d63be3af4f9b951b199b0a9d23365d37ab14687e6d77b74940432c8515c4ca"
    ]
}


class Unavailable(Exception):
    pass


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(name, data):
    # PubChem writes a request timestamp in the second, nonstructural SDF header line.
    if name == "9903.sdf":
        lines = data.splitlines()
        if len(lines) < 3 or lines[0] != b"9903" or not lines[1].startswith(b"  -OEChem-"):
            raise ValueError("Unexpected PubChem identity")
        data = b"\n".join(lines[2:])
    if digest(data) != EXPECTED[name]:
        raise ValueError("SHA-256 mismatch for " + name + ". Restore the pinned version before continuing.")


def prepare(args):
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        raise Unavailable("Use Linux x86-64 with Python 3.12")
    out = args.out.absolute()
    if out.exists() or out.is_symlink() or not out.parent.is_dir():
        raise ValueError("Choose a new output directory under an existing parent")
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".p006-") as scratch:
        root = Path(scratch).resolve()
        ready = root / "prepared"
        ready.mkdir()
        hashes = {}
        for name, url in URLS.items():
            src = args.binary if name == "vina" else (args.sources / name if args.sources else None)
            if src is None:
                with urlopen(url, timeout=90) as stream:
                    data = stream.read(5_000_001)
            else:
                data = src.read_bytes()
            check(name, data)
            hashes[name] = digest(data)
            (ready / name).write_bytes(data)
        (ready / "vina").chmod(0o700)
        env = dict(os.environ, PYTHONPATH=str(root / "lib"), TMPDIR=str(root), PYTHONHASHSEED="0",
                   OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   PYTHONDONTWRITEBYTECODE="1")
        requirements = root / "requirements.txt"
        requirements.write_text("".join(f"{pkg}=={v} --hash=sha256:{sha}\n"
                                        for pkg, (v, sha) in WHEELS.items()), encoding="ascii")
        install = [sys.executable, "-B", "-m", "pip", "install", "--disable-pip-version-check",
                   "--target", str(root / "lib"), "--no-compile", "--no-cache-dir", "--only-binary=:all:",
                   "--no-deps", "--require-hashes", "-r", str(requirements)]
        if args.wheels:
            install.extend(["--no-index", "--find-links", str(args.wheels.resolve())])
        result = subprocess.run(install, cwd=root, env=env)
        if result.returncode:
            raise Unavailable("Check pip and permitted access to the pinned wheels or supply --wheels DIR")
        for program, options in [
                ("mk_prepare_receptor.py", ["--read_pdb", "AF-O75386-F1-model_v6.pdb", "-o", "O75386", "-p"]),
                ("mk_prepare_ligand.py", ["-i", "9903.sdf", "-o", "9903.pdbqt"])]:
            subprocess.run([sys.executable, "-B", root / "lib" / "bin" / program, *options],
                           env=env, cwd=ready, check=True)
        for name in ("9903.pdbqt", "O75386.pdbqt"):
            data = (ready / name).read_bytes()
            check(name, data)
            hashes[name] = digest(data)
        report = dict(sha256=hashes, urls=URLS, wheel_versions_and_hashes=WHEELS,
                      reference="AlphaFold DB AF-O75386-F1 v6 and PubChem CID 9903",
                      scope="Independent software check only. The original preparation is unavailable.")
        (ready / "sources.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        out.mkdir()
        for f in ready.iterdir():
            f.rename(out / f.name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--sources", type=Path, help="Directory containing the original PDB and SDF")
    p.add_argument("--binary", type=Path, help="Existing pinned Vina executable")
    p.add_argument("--wheels", type=Path, help="Local directory of pinned Python wheels")
    try:
        prepare(p.parse_args())
    except (Unavailable, URLError, PermissionError, FileNotFoundError) as e:
        print(f"SKIP3. {e}. Restore the prerequisites where allowed or leave the check skipped.", file=sys.stderr)
        return 3
    except (ValueError, OSError, subprocess.CalledProcessError) as e:
        print(f"FAIL2. {e}. Check source identities and preparation logs. Retry with a new directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
