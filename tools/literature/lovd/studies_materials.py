"""Restore original AJHG supplements and optionally verify each complete immutable GCS object."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import urlopen

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
SOURCES = {
    "P206-apc.xlsx": "PMC11568752.1/mmc2.xlsx",
    "P206-supp.pdf": "PMC11568752.1/mmc1.pdf",
    "P232-truth.xlsx": "PMC11339624.1/mmc3.xlsx",
    "P232-assay.xlsx": "PMC11339624.1/mmc2.xlsx",
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mirror", action="store_true")
    args = parser.parse_args()
    args.refs.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, relative in SOURCES.items():
        url, file = BASE + relative, args.refs / name
        with urlopen(url, timeout=60) as remote:
            original = remote.read()
        if not file.exists():
            file.write_bytes(original)
        if file.read_bytes() != original:
            raise ValueError(f"Existing {name} differs from the published source")
        rows.append(dict(name=name, source_url=url, sha256=hashlib.sha256(original).hexdigest(), bytes=len(original)))
    if args.mirror:
        if not (Path(__file__).parent / "study_lock.py").exists():
            sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "washu"))
        from study_lock import mirror
        rows = mirror(args.refs, rows, "fhs-data", "joehanes/omicsmatic/references/lovd/human-studies-v1/")
    args.out.write_text(json.dumps(dict(status="PASS", objects=rows, bytes=sum(r["bytes"] for r in rows)),indent=2)+"\n")

if __name__=="__main__":
    main()
