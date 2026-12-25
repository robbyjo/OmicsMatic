# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify P137 released source checksums and term selections. Never execute downloaded scripts."""
from pathlib import Path
import argparse
import hashlib
import re
from urllib.error import URLError
from urllib.request import urlopen

ROOT = "https://raw.githubusercontent.com/elakatos/EPICC_immune_analysis/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/"
FILES = {
    "wgs.txt": ("EPICC_example/Burden/Burden_master_table.allsample.txt",
                "c0e6a25735db702cbeb77755a9e5f894811514680df63cbc62aeb9b06e311cb8"),
    "ffpe.txt": ("EPICC_example/Burden/Burden_master_table.allsample.FFPE.txt",
                 "c04f4f36ba4b43b921b9c01579f3ad8481fa0a0e15acab7c01d4ec91efa11976"),
    "study.R": ("5.fig.intra-tumour_differences.R",
                "4d511fadec9cea0ec2acef45b4f2a0f7e128f3211f0198bb9219822ae2a980ff"),
    "extra.R": ("3.fig.immune_infiltration.R",
                "7693de7e84b76f0db2b2e559e319a098c554ad1c3d8c4f054f00a6dfa3b3d177"),
    "cycif_summary_with_normal.rds": ("EPICC_example/FFPE_samples/cycif_summary_with_normal.rds",
                "90b7475d1cdbab009c95938b5ab2c90e014d430ee8c17b72c8b7111929eed3b8"),
}


def verify(folder, fetch=False):
    if fetch:
        folder.mkdir(parents=True, exist_ok=True)
    for key, (suffix, expected) in FILES.items():
        local = folder/key
        if fetch and not local.exists():
            with urlopen(ROOT+suffix, timeout=75) as response:
                data = response.read(1024*1024)
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Unexpected downloaded content for {key}")
            with local.open("xb") as handle:
                handle.write(data)
        if hashlib.sha256(local.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Check archive revision for {key}")


def terms(folder):
    # Read the published alias vectors as data. Line numbers refer to the immutable revision above.
    selections = {}
    for name, file, start, end, count in [
        ("wgs-main", "study.R", 16, 17, 5), ("wgs-range", "study.R", 23, 25, 7),
        ("ffpe-main", "study.R", 60, 61, 3), ("ffpe-range", "study.R", 68, 69, 5),
        ("extra", "extra.R", 95, 99, 9)
    ]:
        block = " ".join((folder/file).read_text(encoding="utf-8").splitlines()[start-1:end])
        sel = re.findall(r"'([^']+)'\s*=\s*'([^']+)'", block)
        if len(sel) != count or len({s[1] for s in sel}) != count:
            raise ValueError("Check script selection for " + name)
        selections[name] = [(term, label) for label, term in sel]
    return selections


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--fetch", action="store_true")
    a = parser.parse_args()
    try:
        verify(a.inputs, a.fetch)
        print("Verified five source files and", len(terms(a.inputs)), "coefficient lists")
    except (FileNotFoundError, URLError, TimeoutError) as exc:
        parser.exit(3, f"SKIP3. Restore the released inputs or use --fetch where permitted. {exc}\n")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"FAIL2. Check the release files and output path. {exc}\n")
