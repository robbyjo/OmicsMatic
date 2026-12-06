"""Archive only the five original open-access supplementary files used in the KIN paper review."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original


PAPERS = {"2024_8420": ("P025", "PMC11839475.1", "10.1038/s41586-024-08420-x"),
          "2025_9799": ("P071", "PMC12711557.1", "10.1038/s41586-025-09799-x")}
FILES = {
    "41586_2024_8420_MOESM3_ESM.xlsx": "dd48a5162af95363acc9e75293134aaeb06fbdf725fb91580efde442374bf755",
    "41586_2024_8420_MOESM4_ESM.xlsx": "a7afc4e11d3b728663b0631c4f8d8f12c0bec1b3a68e29222e311db0625931c7",
    "41586_2024_8420_MOESM1_ESM.pdf": "613e6e466fd12bb215b51a431697e7d063d3ae1b0e4676902bd57023432a83c7",
    "41586_2025_9799_MOESM3_ESM.xlsx": "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37",
    "41586_2025_9799_MOESM1_ESM.pdf": "6ccbae504a63eee17c5a305f40951484f04fcd2ea548abf801dc1a9d7d3c94bf"
}
BASE = "gs://fhs-data/joehanes/omicsmatic/references/kin/published-supplements-v1/"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.references.mkdir(parents=True, exist_ok=True)
    out = []
    for name, expected in FILES.items():
        paper, pmc, doi = next(v for k, v in PAPERS.items() if k in name)
        url = "https://pmc-oa-opendata.s3.amazonaws.com/" + pmc + "/" + name
        path = args.references / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=90) as stream:
                content = stream.read()
            if hashlib.sha256(content).hexdigest() != expected:
                raise ValueError("Publisher content has changed: " + name)
            with path.open("xb") as target:
                target.write(content)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Source fingerprint differs: " + name)
        meta = {"name": name, "paper": paper, "source": url, "doi": doi, "bytes": path.stat().st_size, "sha256": expected}
        out.append(mirror_original(path, name, meta, BASE))
    with args.out.open("x", encoding="utf-8") as dest:
        json.dump({"status": "PASS", "files": out, "scope": "Unmodified publicly released supplementary materials only."}, dest, indent=2)
        dest.write("\n")


if __name__ == "__main__":
    main()
