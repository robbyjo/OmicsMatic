"""Fetch the seven P177 simulations privately and check the previously audited immutable sources."""
import argparse
import hashlib
import json
import urllib.request
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("companion", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    sources = json.loads(args.companion.read_text(encoding="utf-8"))["targeted_author_files"]
    selected = [x for x in sources if x["study"] == "P177-simulation" and
                "MendelianRandomization::mr_ivw" in x.get("code_calls", {})]
    assert len(selected) == 7
    args.out.mkdir(parents=True, exist_ok=True)
    for record in selected:
        raw = urllib.request.urlopen(record["url"], timeout=60).read()
        assert len(raw) == record["bytes"] and hashlib.sha256(raw).hexdigest() == record["sha256"]
        path = args.out / Path(record["file"]).name
        if path.exists() and path.read_bytes() != raw:
            raise ValueError(f"Different existing source {path}")
        path.write_bytes(raw)


if __name__ == "__main__":
    main()
