"""Fetch the four public P094 atlas H5ADs and verify their exact GCS generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rctd"))
from adrenal_references import download, file_digest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

HOST = "https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_Erickson_Gerstein_Galimullina/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/tangram/P094-face-v1/"
SOURCES = {"Visium/Periocular_wk9.h5ad": 386537613, "Visium/Anterior_wk11.h5ad": 672871002,
           "Visium/Frontal_nasomaxillary_wk8.h5ad": 530321327, "RNA_embedding.h5ad": 7290423408}


def save(path, record):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(record, stream, indent=2)
        stream.write("\n")


def capture(root, relative):
    name = Path(relative).name
    path = root / name
    url = HOST + relative
    expected = SOURCES[relative]
    local_receipt = root / (name + ".source.json")
    if local_receipt.exists():
        row = json.loads(local_receipt.read_bytes())
        if (row["source"], row["bytes"], path.stat().st_size, file_digest(path)) != (url, expected, expected, row["sha256"]):
            raise ValueError("Retained local source differs: " + name)
    else:
        row = download(root, (name, url, expected))
        save(local_receipt, row)
    return mirror_original(path, relative, row, GCS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new manifest path")
    args.directory.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(lambda n: capture(args.directory, n), SOURCES))
    save(args.receipt, dict(paper="P094", doi="10.1038/s41588-026-02748-y", collection_url=HOST, objects=rows))
