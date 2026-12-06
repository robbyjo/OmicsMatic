"""Install the historical P008 preprocessing API beside an existing pycisTopic 2.0a0 Python runtime."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import urllib.request

COMMIT = "219225df56b32738d82cd14532b187a1483de04f"
ARCHIVE_SHA = "5bbcd8dd7af2eba8ccc5219e4cc05d224de3a91ea645dbd8299325a2c74e58af"
LICENSE_URL = f"https://github.com/aertslab/pycisTopic/blob/{COMMIT}/LICENSE.txt"


def run(prefix, cache, accepted):
    if not accepted:
        raise PermissionError(f"Review {LICENSE_URL} for your private internal academic runtime; pass --accept-academic-terms if authorized")
    prefix = prefix.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    archive = cache / ("pycistopic-" + COMMIT[:7] + ".tar.gz")
    if not archive.exists():
        with urllib.request.urlopen("https://codeload.github.com/aertslab/pycisTopic/tar.gz/" + COMMIT, timeout=120) as src:
            with archive.open("xb") as dest:
                for part in iter(lambda:src.read(1024*1024),b""): dest.write(part)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError(f"Original archive digest differs. Inspect and replace the incomplete download at {archive}")
    prefix.mkdir(mode=0o700, parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONPATH=str(prefix), SETUPTOOLS_SCM_PRETEND_VERSION_FOR_PYCISTOPIC="1.0.2")
    check = ('import importlib.metadata as m, inspect, pathlib, pycisTopic; '
             'from pycisTopic.pseudobulk_peak_calling import export_pseudobulk; '
             'from pycisTopic.cistopic_class import create_cistopic_object_from_fragments; '
             'assert m.version("pycisTopic")=="1.0.2" and m.version("polars")=="0.16.18" '
             'and m.version("pyBigWig")=="0.3.24"; '
             'assert "remove_duplicates" in inspect.signature(export_pseudobulk).parameters; '
             'assert pathlib.Path(pycisTopic.__file__).resolve().is_relative_to(pathlib.Path(__import__("os").environ["PYTHONPATH"]))')
    if any(prefix.iterdir()):
        subprocess.run([sys.executable,"-c",check],env=env,check=True)
    else:
        subprocess.run([sys.executable,"-m","pip","install","--disable-pip-version-check","--no-cache-dir","--no-deps",
                        "--target",str(prefix),"--no-build-isolation","polars==0.16.18","pyBigWig==0.3.24",str(archive)],
                        env=env,check=True)
        subprocess.run([sys.executable,"-c",check],env=env,check=True)
    print(json.dumps(dict(version="1.0.2", commit=COMMIT, archive_sha256=ARCHIVE_SHA, pythonpath=str(prefix),
                          pyBigWig="0.3.24", polars="0.16.18", executable=sys.executable, license=LICENSE_URL)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--prefix",type=Path,required=True)
    cli.add_argument("--cache",type=Path,required=True)
    cli.add_argument("--accept-academic-terms",action="store_true")
    args=cli.parse_args()
    try: run(args.prefix,args.cache,args.accept_academic_terms)
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. Historical P008 runtime unavailable: {exc}. Check network/install permissions, required build packages "
              "and Python version. Use an empty private install directory for a retry.",file=sys.stderr)
        sys.exit(3)
