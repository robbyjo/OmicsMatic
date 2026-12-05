"""Recover two public, separately sequenced HipSci source lanes and the matching chromosome 1 reference."""
import argparse
import csv
import io
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import time
from urllib.parse import urlencode
from urllib.request import urlopen

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/souporcell/human-benchmark-v1/"
ORIGINALS = {
    "ERR3863865.cram": {"sample": "ERS2630502", "title": "euts_1", "run": "ERR3863865",
        "url": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR386/ERR3863865/26559_3%2316.cram",
        "bytes": 605976791, "md5": "725499686b58597bf38958fd9022fd91",
        "sha256": "07a2529df14cec7377103c4ffa4efa6f2eb4113e10a24f3b200bb63fe107a5d7"},
    "ERR3863869.cram": {"sample": "ERS2630503", "title": "nufh_3", "run": "ERR3863869",
        "url": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR386/ERR3863869/26559_3%2320.cram",
        "bytes": 432831583, "md5": "a6acb672db813c35e7a8bcb9ed674722",
        "sha256": "dc84b00c36b0c5d4d78a079eb5ebd02f2dfea3070f6756b95c6de8e3cd13e18e"},
    "Homo_sapiens.GRCh37.dna.chromosome.1.fa.gz": {
        "url": "https://ftp.ensembl.org/pub/grch37/release-87/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.1.fa.gz",
        "bytes": 68379704, "sha256": "2f13339ef278b05fd7d80d60052ba12dbd661b6396024b2043a2c5ada07aab96"},
}


def verify_lane_selection():
    for name, source in ORIGINALS.items():
        if "run" not in source:
            continue
        query = urlencode({"accession":source["sample"], "result":"read_run", "format":"tsv",
                           "fields":"run_accession,sample_accession,secondary_sample_accession,sample_title,library_layout,submitted_bytes,submitted_md5"})
        with urlopen("https://www.ebi.ac.uk/ena/portal/api/filereport?" + query, timeout=60) as response:
            rows = list(csv.DictReader(io.StringIO(response.read().decode()), delimiter="\t"))
        chosen = min(rows, key=lambda r: (int(r["submitted_bytes"]), r["run_accession"]))
        if (len(rows) != 32 or chosen["run_accession"] != source["run"] or chosen["submitted_md5"] != source["md5"]
                or chosen["secondary_sample_accession"] != source["sample"] or chosen["library_layout"] != "PAIRED"):
            raise ValueError("ENA lane inventory changed for " + name)


def verify(path, original):
    if path.stat().st_size != original["bytes"]:
        raise ValueError(f"Unexpected file size: {path.name}")
    for name in ("sha256", "md5"):
        if name in original:
            with path.open("rb") as f:
                if hashlib.file_digest(f, name).hexdigest() != original[name]:
                    raise ValueError(f"Unexpected {name}: {path.name}")


def recover(crams, fasta, receipt):
    records = []
    if receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
    for name, original in ORIGINALS.items():
        directory = crams if name.endswith(".cram") else fasta
        directory.mkdir(exist_ok=True, parents=True)
        path = directory / name
        if not path.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                temp = Path(tmp) / name
                for attempt in range(4):
                    try:
                        with urlopen(original["url"]+f"?download=1&attempt={attempt}",timeout=150) as src, temp.open("wb") as dst:
                            shutil.copyfileobj(src, dst, length=2**20)
                        verify(temp, original)
                        break
                    except OSError:
                        if attempt == 3:
                            raise
                        time.sleep(2)
                temp.replace(path)
        verify(path, original)
        if receipt:
            metadata = {k:v for k,v in original.items() if k != "url"}
            metadata["source"] = original["url"]
            records.append(mirror_original(path, name, metadata, PREFIX))
    if receipt:
        receipt.write_text(json.dumps({"objects":records},indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("crams",type=Path)
    p.add_argument("fasta_download",type=Path)
    p.add_argument("--public-reference-receipt",type=Path)
    p.add_argument("--verify-lane-selection",action="store_true",help="Verify the smallest of 32 ENA splits for each source preparation")
    a=p.parse_args()
    if a.verify_lane_selection:
        verify_lane_selection()
    recover(a.crams,a.fasta_download,a.public_reference_receipt)
