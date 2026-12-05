"""Mirror the 22 original public P117 inputs and fully verify each GCS generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

from adrenal_references import sources

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror

PREFIX = "joehanes/omicsmatic/references/rctd/P117-adrenal-v1/"


def archive(root):
    files = []
    for kind, folder, receipt in (("geo", "geo", "geo-downloads.json"), ("author", "original", "downloads.json")):
        items = json.loads((root / receipt).read_bytes())
        rows = items["files"] if isinstance(items, dict) else items
        indexed = {r["file"]: r for r in rows}
        origin = sources(kind)
        if len(indexed) != len(rows) or len(rows) != len(origin) or len(origin) != (19 if kind == "geo" else 3):
            raise ValueError("Unexpected source manifest population: " + kind)
        for name, url, size in origin:
            row = indexed[name]
            if row["source"] != url or row["bytes"] != size:
                raise ValueError("Original publisher or size differs: " + name)
            files.append((folder + "/" + name, {"source_url": url, "last_modified": row["last_modified"]}, row))

    def verify(item):
        name, meta, expected = item
        result = mirror(root, (name, meta), destination=PREFIX)
        if result["bytes"] != expected["bytes"] or result["sha256"] != expected["sha256"]:
            raise ValueError("Published reference failed download checksum comparison: " + name)
        return result

    with ThreadPoolExecutor(3) as pool:
        stored = list(pool.map(verify, files))
    return dict(paper="P117", series="GSE253852", checked_utc=datetime.now(timezone.utc).isoformat(),
                scope="Public raw count matrices, Visium positions and the three author-published atlas objects",
                objects=stored)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new receipt file.")
    record = archive(args.directory)
    with args.receipt.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
