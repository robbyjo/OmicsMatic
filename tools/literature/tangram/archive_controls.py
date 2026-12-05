"""Archive the three original Tangram 1.0.3 benchmark files from the matching source commit."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror

PIN = "5026048e8d057f1f54ec26fa9115c693a4caf09d"
FILES = {
    "test_ad_sc.h5ad": (27999723, "fa49de9d37a2cfcc57e28e4c4b341aa040b000568f91a931099e5e5364ece3e4"),
    "test_ad_sp.h5ad": (10763824, "4a66814ab1d714cf6105a860188ee1155e6aec0b2f65c6ee957bec4c7778914d"),
    "test_df.csv": (1482800, "a75d7c0dad44c90817d73ff43dcb3445a80fa7e724f6bab5caedf86029fab606")
}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    rows = []
    for name, (size, expected) in FILES.items():
        path = args.data / name
        if path.stat().st_size != size or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Unexpected original benchmark content: " + name)
        source = f"https://raw.githubusercontent.com/broadinstitute/Tangram/{PIN}/data/{name}"
        entry = mirror(args.data, (name, dict(source_url=source)), destination="joehanes/omicsmatic/references/tangram/1.0.3-benchmark/")
        rows.append(entry)
    with args.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(dict(source_commit=PIN, objects=rows), out, indent=2)
        out.write("\n")
