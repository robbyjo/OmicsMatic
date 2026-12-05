"""Mirror the authors' complete mouse brain RCTD map release and verify its immutable GCS generation."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

from adrenal_references import download, file_digest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror


SOURCE = "https://drive.usercontent.google.com/download?id=1evbFAPaf50EINjTy1eNSw7v1W4ZzQFhs&export=download&confirm=t"
NAME = "Mapping_Matrices.tar.gz"
SIZE = 1262224445
PREFIX = "joehanes/omicsmatic/references/rctd/P055-mouse-brain-v1/"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--viewer-comparison", type=Path,
                        help="Also mirror the complete puck 1 viewer snapshot from the successful comparison.")
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new receipt file.")
    args.directory.mkdir(exist_ok=True, parents=True)
    source_record = args.directory / "mapping-download.json"
    path = args.directory / NAME
    if source_record.exists():
        saved = json.loads(source_record.read_bytes())
        if (saved["file"], saved["source"], saved["bytes"]) != (NAME, SOURCE, SIZE):
            raise ValueError("Previous source does not identify the authors' complete release.")
        if path.stat().st_size != SIZE or file_digest(path) != saved["sha256"]:
            raise ValueError("Retained public input differs from its download receipt.")
    else:
        saved = download(args.directory, (NAME, SOURCE, SIZE))
        with source_record.open("x") as stream:
            json.dump(saved, stream, indent=2)
    provenance = dict(source_url=SOURCE, last_modified=saved["last_modified"],
                      data_portal="https://docs.braincelldata.org/downloads/",
                      public_folder="https://drive.google.com/drive/folders/19R0_JeKJirmV_k7qUfJmHrx3irCkbqS6",
                      role="Original published per-puck modified RCTD confidence matrices, metadata and cluster IDs")
    stored = mirror(args.directory, (NAME, provenance), destination=PREFIX)
    if stored["bytes"] != SIZE or stored["sha256"] != saved["sha256"]:
        raise ValueError("Archived release does not match the download.")
    objects = [stored]
    if args.viewer_comparison:
        comparison = json.loads(args.viewer_comparison.read_bytes())
        name = "viewer-puck-1.zip"
        if comparison["puck_number"] != 1 or comparison["objects"] != 1940 or comparison["archive_sha256"] != saved["sha256"]:
            raise ValueError("Unexpected viewer comparison or source archive.")
        snapshot = args.directory / name
        if file_digest(snapshot) != comparison["snapshot_sha256"]:
            raise ValueError("Viewer snapshot differs from the comparison.")
        objects.append(mirror(args.directory, (name, dict(
            source_url=comparison["viewer"], generations_manifest="generations.json inside " + name,
            role="Unmodified public viewer metadata and cluster-score chunks; every original GCS generation and SHA-256 is in the archive.")),
            destination=PREFIX))
        if objects[-1]["sha256"] != comparison["snapshot_sha256"]:
            raise ValueError("The complete archived viewer bytes differ.")
    with args.receipt.open("x") as stream:
        json.dump(dict(paper="P055", doi="10.1038/s41586-023-06818-7",
                       verified_utc=datetime.now(timezone.utc).isoformat(), objects=objects),
                  stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
