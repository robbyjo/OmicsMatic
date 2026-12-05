"""Inspect P032’s Zenodo ZIP directories and recover the authors' deposited donor assignment table."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from urllib.request import Request, urlopen
from zipfile import ZipFile

RECORD = "https://zenodo.org/api/records/13924126"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/souporcell/P032-v1/"
PIPELINE = "perturbseq_analysis_pipeline.zip"
BASE = "perturbseq_analysis_pipeline_final/"
TABLE = BASE + "meta_data/all_cells_donor_demux_out.csv"
SCRIPT = BASE + "ps01_20230730_Perturb_Seq_total_aggregate_processing_v2.R"


EXPECTED = {TABLE: (32481414, "85c0931c", "04a0b74c9cfcedac05e462febf7261ebed14dc58508b6e7f68621ac8445420fb"),
            SCRIPT: (31329, "1da40fd2", "8a497300f56d90393717ff1bef650f0e2094400a67c85256d43a5b5aaea0e8fd")}


class RangedArchive(io.RawIOBase):
    """Serve a seekable ZIP by exact byte ranges, retaining the last-read block in memory."""
    def __init__(self, url, size):
        self.url = url
        self.size = size
        self.position = 0
        self.start = 0
        self.buffer = b""

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (0, self.position, self.size)[whence] + offset
        if self.position < 0:
            raise ValueError("Negative archive offset")
        return self.position

    def read(self, n=-1):
        start = self.position
        stop = self.size if n < 0 else min(self.size, start + n)
        if stop <= start:
            return b""
        if start < self.start or stop > self.start + len(self.buffer):
            self.start = max(0, self.size - 131072) if start >= self.size - 131072 else start
            end = min(self.size, max(stop, self.start + 131072)) - 1
            interval = f"{self.start}-{end}"
            request = Request(self.url + "?range=" + interval, headers={"Range": "bytes=" + interval, "Accept-Encoding": "identity"})
            with urlopen(request, timeout=150) as response:
                if response.status != 206 or response.headers.get("Content-Range") != f"bytes {interval}/{self.size}":
                    raise IOError("Source does not support an exact bounded ZIP range")
                self.buffer = response.read(end - self.start + 2)
            if len(self.buffer) != end - self.start + 1:
                raise IOError("Incomplete archive range")
        self.position = stop
        return self.buffer[start - self.start:stop - self.start]


def inspect(originals):
    originals.mkdir(parents=True, exist_ok=True)
    with urlopen(RECORD, timeout=60) as stream:
        record = json.load(stream)
    archives = {}
    evidence = {}
    for entry in record["files"]:
        name = entry["key"]
        reader = RangedArchive(entry["links"]["self"], entry["size"])
        with ZipFile(reader) as archive:
            files = [v for v in archive.namelist() if not v.startswith("__MACOSX/") and not v.endswith("/")]
            candidates = [v for v in files if re.search(r"(?:^|/)(?:barcodes[.]tsv|clusters[.]tsv|(?:ref|alt)[.]mtx)(?:[.]gz)?$|[.]vcf(?:[.]gz)?$", v, re.I)]
            archives[name] = {"recorded_archive_bytes": entry["size"], "zenodo_archive_checksum": entry["checksum"],
                              "all_directory_entries": len(archive.infolist()), "possible_run_inputs": candidates}
            if name != PIPELINE:
                continue
            for member in (TABLE, SCRIPT):
                data = archive.read(member)  # zipfile checks the original member CRC32.
                info = archive.getinfo(member)
                evidence[member] = {"bytes": len(data), "member_crc32": f"{info.CRC:08x}",
                                    "member_sha256": hashlib.sha256(data).hexdigest(), "archive": name}
                if (len(data), f"{info.CRC:08x}", evidence[member]["member_sha256"]) != EXPECTED[member]:
                    raise ValueError("Published study member differs from the verified original: " + member)
                if member == TABLE:
                    path = originals / Path(member).name
                    if path.exists() and path.read_bytes() != data:
                        raise ValueError("Existing table differs from the published ZIP member")
                    if not path.exists():
                        with path.open("xb") as stream:
                            stream.write(data)
                else:
                    lines = data.decode("utf-8-sig").splitlines()
                    evidence[member]["donor_table_reference_lines"] = [
                        i for i, line in enumerate(lines, 1) if "all_cells_donor_demux_out" in line]
    return {"record": RECORD, "doi": "10.5281/zenodo.13924126", "archives": archives, "verified_members": evidence}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("originals", type=Path)
    parser.add_argument("source_receipt", type=Path)
    parser.add_argument("--public-reference-receipt", type=Path)
    args = parser.parse_args()
    source = inspect(args.originals)
    args.source_receipt.write_text(json.dumps(source, indent=2) + "\n", encoding="utf-8")
    if args.public_reference_receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        path = args.originals / Path(TABLE).name
        info = source["verified_members"][TABLE]
        row = {"source": RECORD + "/files/" + PIPELINE + "/content", "zip_member": TABLE,
               "member_crc32": info["member_crc32"], "bytes": info["bytes"], "sha256": info["member_sha256"]}
        receipt = mirror_original(path, path.name, row, PREFIX)
        args.public_reference_receipt.write_text(json.dumps({"objects": [receipt]}, indent=2) + "\n", encoding="utf-8")
