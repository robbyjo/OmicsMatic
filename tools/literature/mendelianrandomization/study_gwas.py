"""Extract requested P135 public fracture associations only after checking the full GWAS Catalog file."""
import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90281001-GCST90282000/GCST90281273/"
MD5 = "41991167575103fd2a84da12d33eacde"
SIZE = 457133033


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ids", type=Path, required=True, help="One variant ID per line, no header")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    wanted = set(args.ids.read_text().splitlines())
    if not wanted or "" in wanted:
        raise ValueError("Expected one nonempty identifier per line")
    url = BASE + "GCST90281273.tsv"
    md5, sha = hashlib.md5(), hashlib.sha256()
    nbytes = rows = 0
    hits = []
    with urllib.request.urlopen(url, timeout=150) as source:
        for line in source:
            md5.update(line)
            sha.update(line)
            nbytes += len(line)
            if rows == 0:
                header = line
                assert header.rstrip().split(b"\t")[-1] == b"rs_id"
            elif line.rstrip(b"\r\n").rsplit(b"\t", 1)[-1].decode() in wanted:
                hits.append(line)
            rows += 1
    if md5.hexdigest() != MD5 or nbytes != SIZE:
        raise ValueError(f"Incomplete or changed GWAS source ({nbytes} bytes, MD5 {md5.hexdigest()})")
    manifest = {"url": url, "bytes": nbytes, "source_md5": MD5, "source_sha256": sha.hexdigest(),
                "source_data_rows": rows - 1, "requested_unique_ids": len(wanted), "matched_rows": len(hits)}
    with args.output.open("xb") as handle:
        handle.writelines([header, *hits])
    manifest["subset_sha256"] = hashlib.sha256(args.output.read_bytes()).hexdigest()
    args.output.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
