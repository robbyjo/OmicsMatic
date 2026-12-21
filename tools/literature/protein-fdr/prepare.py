#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Restore only the released groups, settings, article and five independent group exports."""
import argparse
import http.client
import json
from pathlib import Path
import runpy
import shutil
import struct
import sys
import tempfile
import urllib.error
import zlib

HERE = Path(__file__).resolve().parent
P144 = HERE.parents[2] / "docs/literature/maxquant-tmt"
FILES = ("parameters.txt", "mqpar.xml", "article.xml", "proteinGroups.txt")


def restore(args):
    pins = json.loads((P144 / "sources.json").read_bytes())
    study = runpy.run_path(str(P144 / "prepare.py"))
    controls = runpy.run_path(str(HERE.parent / "protein_groups/exports.py"))
    if args.out.exists() or args.out.is_symlink() or not args.out.parent.is_dir():
        raise ValueError("Supply a new --out directory under an existing parent")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        dest = Path(tmp) / "refs"
        dest.mkdir()
        for name in FILES:
            pin = pins["files"][name]
            target = dest / name
            if args.local:
                shutil.copyfile(args.local / name, target)
            elif "offset" in pin:
                study["extract"](dest, name, pins["archive"], pin)
            else:
                target.write_bytes(study["request"](pin["url"], pin["bytes"]))
            if target.stat().st_size != pin["bytes"] or study["sha"](target) != pin["sha256"]:
                raise ValueError(f"Wrong content for P144 {name}")
        if args.local:
            for accession in controls["EXPECTED"]:
                (dest / accession).mkdir()
                rel = Path(accession) / "proteinGroups.txt"
                shutil.copyfile(args.local / rel, dest / rel)
        checked = controls["inputs"](dest, not args.local)
        if len(checked) != 5:
            raise ValueError("Expected five independent controls")
        dest.rename(args.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--local", type=Path, help="Use an existing reference directory without downloading")
    args = p.parse_args()
    try:
        restore(args)
    except (PermissionError, FileNotFoundError, ConnectionError, TimeoutError,
            urllib.error.URLError, http.client.IncompleteRead) as ex:
        p.exit(3, f"SKIP3. Restore file or network access, or use --local with all nine inputs. {ex}\n")
    except (OSError, ValueError, struct.error, zlib.error) as ex:
        p.exit(2, f"FAIL2. Check the public source versions, ZIP byte ranges and output location. {ex}\n")
    print(f"Verified four P144 files and five control tables in {args.out}.")


if __name__ == "__main__":
    main()
