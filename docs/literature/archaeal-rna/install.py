# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the P054 archaeal RNA callers in a fresh private Linux prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

LOCK = "7dd1cce4005b65975fadd493a62818b8a96077849d6eabebe532313dc3ab823c"
MODELS = {
    "lib/barrnap/db/arc.hmm": "6dcb820258e918270e8a989d20a860cb5747de26f9f6480f79df079761bcb285",
    "lib/tRNAscan-SE/models/TRNAinf-arch.cm": "ab7a9335d6e888875f5a92a2a4fe83fd9a3d1d536b015109d6d142be770ce0ac",
    "lib/tRNAscan-SE/models/TRNAinf-arch-SeC.cm": "5f9d0f01b24ef4c6e2d526bbbebc4e942b963e9ae8d7cc57d22364ed7e12ce4c",
}


def check(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def install(args):
    check(platform.system() == "Linux" and platform.machine() == "x86_64", "Use Linux x86-64")
    lock = Path(__file__).with_name("linux-64.lock")
    check(digest(lock) == LOCK, "Use the matching linux-64.lock with LF line endings")
    expect = {r.split("#")[1] for r in lock.read_text().splitlines()[1:]}
    check(len(expect) == 17, "Incomplete package lock")
    root = args.out.resolve()
    check(not root.exists() and re.fullmatch(r"/[A-Za-z0-9_./-]+", str(root)),
          "Use a new prefix without spaces or shell metacharacters")
    root.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root.parent) as temp:
        cmd = [args.micromamba, "--no-rc", "create", "-y", "-p", root, "--file", lock]
        if not args.allow_download:
            cmd.append("--offline")
        env = dict(os.environ, MAMBA_EXTRACT_THREADS="1", MAMBA_DOWNLOAD_THREADS="2")
        env.setdefault("MAMBA_ROOT_PREFIX", str(Path(temp) / "cache"))
        subprocess.run(cmd, env=env, check=True)
        meta = [json.loads(f.read_text()) for f in (root / "conda-meta").glob("*.json")]
        check(len(meta) == 17 and {r["sha256"] for r in meta} == expect, "Package identity mismatch")
        for path, fingerprint in MODELS.items():
            check(digest(root / path) == fingerprint, f"Wrong model {path}")
        env = dict(PATH=f"{root}/bin:/usr/bin:/bin", HOME=temp, TMPDIR=temp, CONDA_PREFIX=str(root),
                   LC_ALL="C", OMP_NUM_THREADS="1")
        for program, flag, version in [("barrnap", "--version", b"barrnap 0.9"),
                                       ("tRNAscan-SE", "-h", b"tRNAscan-SE 2.0.9"),
                                       ("nhmmer", "-h", b"HMMER 3.3.2"),
                                       ("cmsearch", "-h", b"INFERNAL 1.1.5"),
                                       ("bedtools", "--version", b"v2.30.0")]:
            run = subprocess.run([root / "bin" / program, flag], env=env, stdin=subprocess.DEVNULL,
                                 capture_output=True, timeout=60)
            check(version in run.stdout + run.stderr, f"Cannot confirm version for {program}")
        checks = root / "archaeal-rna.sha256"
        with checks.open("x") as out:
            for subdir in ["bin", "lib/barrnap", "lib/tRNAscan-SE"]:
                for p in sorted((root / subdir).rglob("*")):
                    if p.is_file():
                        print(digest(p), p.relative_to(root), file=out)
        shutil.copyfile(lock, root / lock.name)
    print("Installed the P054 caller profile in", root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--micromamba", default="micromamba")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--allow-download", action="store_true")
    opts = parser.parse_args()
    if not opts.allow_download and not os.environ.get("MAMBA_ROOT_PREFIX"):
        parser.exit(3, "SKIP3. Authorize --allow-download or supply an offline MAMBA_ROOT_PREFIX cache.\n")
    try:
        install(opts)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(3, f"SKIP3. {error}. Check installation permissions and the cache. Use a fresh prefix or skip.\n")
