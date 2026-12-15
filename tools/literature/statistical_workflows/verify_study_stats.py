"""Verify study-stats using pinned CRAN functions and local R with MASS."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request


HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=Path, help="Offline directory of the seven pinned files")
    parser.add_argument("--out", type=Path, required=True, help="New results directory")
    args = parser.parse_args()
    if not args.jar.is_file() or args.out.exists():
        parser.error("Provide an existing --jar and an unused --out directory")
    manifest = json.loads((HERE / "study_stats_sources.json").read_text(encoding="utf8"))
    with tempfile.TemporaryDirectory() as tmp:
        for name, spec in manifest.items():
            if Path(name).name != name or not re.fullmatch(
                    r"https://raw\.githubusercontent\.com/cran/[\w.]+/[a-f0-9]{40}/R/[\w.-]+", spec["url"]):
                raise ValueError("Invalid source entry " + name)
            if args.source:
                raw = (args.source / name).read_bytes()
            else:
                with urllib.request.urlopen(spec["url"], timeout=60) as response:
                    raw = response.read()
            if hashlib.sha256(raw).hexdigest() != spec["sha256"]:
                raise ValueError("Checksum mismatch for " + name)
            (Path(tmp) / name).write_bytes(raw)
        args.out.mkdir(parents=True)
        subprocess.run([args.rscript, "--vanilla", HERE / "check_study_stats.R",
                        args.jar.resolve(), tmp], cwd=args.out, check=True)
    print("Verified comparisons in", args.out / "comparison.tsv")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, urllib.error.URLError, TimeoutError) as exc:
        print("SKIP3 Required input or command unavailable. Check Rscript, Java, "
              "permissions and network, or supply --source.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        print("FAIL2 Discard incomplete output. Check source hashes and R with MASS. "
              "Resolve the error and retry in a new directory.", exc, file=sys.stderr)
        sys.exit(2)
