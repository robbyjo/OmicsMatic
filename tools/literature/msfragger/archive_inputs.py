"""Archive published supplementary workbooks used for the three-study audit."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.request import urlopen

from study_inputs import SUPPLEMENTS

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror


PREFIX = "joehanes/omicsmatic/references/msfragger/human-study-outputs-v1/"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a fresh receipt.")
    args.directory.mkdir(parents=True, exist_ok=True)
    objects = []
    for paper, (url, expected) in SUPPLEMENTS.items():
        name = url.rsplit("/", 1)[1]
        path = args.directory / name
        if not path.exists():
            with urlopen(url, timeout=90) as response:
                data = response.read()
            if sha256(data).hexdigest() != expected:
                raise ValueError("Upstream supplement changed: " + paper)
            with path.open("xb") as stream:
                stream.write(data)
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Local supplement differs from the paper: " + paper)
        objects.append(mirror(args.directory, (name, dict(study=paper, source_url=url)), destination=PREFIX))
    receipt = dict(verified_utc=datetime.now(timezone.utc).isoformat(), objects=objects)
    with args.receipt.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
