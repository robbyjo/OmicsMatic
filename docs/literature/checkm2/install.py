# SPDX-License-Identifier: GPL-3.0-or-later
"""Install and verify the original CheckM2 1.0.2 CPU environment for P054."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

LOCK = "3ec2964019fc1072f8a5047fa2ad34d2cf050e2108211dbc9b75e63881412a1d"
MODELS = {
    "general_model_COMP.gbm": "f335f1d8c3587aa2abe91ad39ba2a60854901ab5d561d6a46878b68a8598023f",
    "specific_model_COMP.hd5": "00744545f7d8c6f17335590ac06ac497c563bfe7cbec960f3893e787231f3fbe",
    "model_CONT.gbm": "d3ab26b7a8c20a942aa9ef3c8f4b5d77eb985a704526aef3aacb63f8f7764bda",
}


def require(valid, message):
    if not valid:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def install(args):
    require(platform.system() == "Linux" and platform.machine() == "x86_64", "Use Linux x86-64")
    lock = Path(__file__).with_name("linux-64.lock")
    require(digest(lock) == LOCK, "Restore the matching linux-64.lock with LF endings")
    packages = {line.split("#")[1] for line in lock.read_text().splitlines()[1:]}
    require(len(packages) == 133, "Incomplete lock")
    target = args.out.resolve()
    require(not target.exists() and re.fullmatch(r"/[A-Za-z0-9_./-]+", str(target)),
            "Choose a fresh directory with a simple absolute path")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as temp:
        cmd = [args.micromamba, "--no-rc", "create", "-y", "-p", target, "--file", lock]
        if not args.allow_download:
            cmd.append("--offline")
        env = dict(os.environ, MAMBA_EXTRACT_THREADS="1", MAMBA_DOWNLOAD_THREADS="2")
        env.setdefault("MAMBA_ROOT_PREFIX", str(Path(temp) / "cache"))
        subprocess.run(cmd, env=env, check=True, stdin=subprocess.DEVNULL)
        records = [json.loads(p.read_text()) for p in (target / "conda-meta").glob("*.json")]
        require(len(records) == len(packages) and {r["sha256"] for r in records} == packages,
                "Package identity mismatch")
        env = dict(PATH=f"{target}/bin:/usr/bin:/bin", HOME=temp, TMPDIR=temp, OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", TF_NUM_INTRAOP_THREADS="1", TF_NUM_INTEROP_THREADS="1",
                   PYTHONDONTWRITEBYTECODE="1", LC_ALL="C")
        module = target / "lib/python3.8/site-packages/checkm2"
        for file, fingerprint in MODELS.items():
            require(digest(module / "models" / file) == fingerprint, "Check original model " + file)
        version = subprocess.run([target / "bin/checkm2", "--version"], env=env, timeout=180,
                                 check=True, capture_output=True, stdin=subprocess.DEVNULL)
        require(b"1.0.2" in (version.stdout + version.stderr).splitlines(), "CheckM2 version mismatch")
        subprocess.run([target / "bin/python", "-c", "import tensorflow, pandas, numpy, sklearn, lightgbm, h5py"],
                       env=env, timeout=180, check=True, stdin=subprocess.DEVNULL)
        entries = [target / "bin" / f for f in ("checkm2", "diamond", "prodigal", "python")]
        entries.extend(sorted(f for f in module.rglob("*") if f.is_file() and f.suffix != ".pyc"))
        with (target / "checkm2.sha256").open("x") as index:
            for p in entries:
                require(p.resolve().is_relative_to(target), "Unexpected external file " + str(p))
                print(digest(p), p.relative_to(target), file=index)
        shutil.copyfile(lock, target / lock.name)
    print("Installed CheckM2 1.0.2. Supply the separately verified version 2 database with --database.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--micromamba", default="micromamba")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--allow-download", action="store_true")
    args = parser.parse_args()
    if not args.allow_download and not os.environ.get("MAMBA_ROOT_PREFIX"):
        parser.exit(3, "SKIP3. Supply an offline MAMBA_ROOT_PREFIX cache or authorize --allow-download.\n")
    try:
        install(args)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(3, f"SKIP3. {error}. Check permissions and packages. Use a fresh directory or skip.\n")
