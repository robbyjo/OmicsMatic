"""Preserve observed P131 data and models on the private host with full readback."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil


TRAITS = ["MDD_" + x + "_Factor" for x in ("CVD", "Gastro", "Immune", "Metab")]


def checksum(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def main(args):
    os.umask(0o077)
    sources = [Path("data/regional-magma-p.tsv"), Path("fig.record"),
               Path("annotations/gene-regional.tsv"), Path("annotations/gene-tests.tsv")]
    for trait in TRAITS:
        for suffix in (".json", ".tsv.gz", "_withQSNP.tsv.gz", ".mixer.tsv.gz"):
            sources.append(Path("data") / (trait + suffix))
        for name in ("base.json", "base.snps.csv", "base.weights", "base.log", "base.stages.json",
                     "full.json", "full.snps.csv", "full.go_test_enrich.csv", "full.log", "full.stages.json",
                     "trait.chr21.sumstats.gz", "trait.chr22.sumstats.gz"):
            sources.append(Path("fit") / trait / name)
    args.archive.mkdir(mode=0o700, exist_ok=False, parents=True)

    def save(rel):
        src = args.scratch / rel
        if src.is_symlink() or not src.is_file():
            raise ValueError("Unexpected scientific source: " + str(rel))
        compressed = src.suffix != ".gz"
        archived = Path(str(rel) + ".gz") if compressed else rel
        dest = args.archive / archived
        dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with src.open("rb") as fin, dest.open("xb") as fout:
            if compressed:
                with gzip.GzipFile(filename="", fileobj=fout, mode="wb", mtime=0, compresslevel=4) as stream:
                    shutil.copyfileobj(fin, stream, 4 << 20)
            else:
                shutil.copyfileobj(fin, fout, 4 << 20)
        dest.chmod(0o600)
        with src.open("rb") as fin, (gzip.open(dest, "rb") if compressed else dest.open("rb")) as restored:
            source_sha = checksum(fin)
            if checksum(restored) != source_sha:
                raise ValueError("Private scientific readback mismatch: " + str(rel))
        with dest.open("rb") as f:
            return dict(source=str(rel), source_bytes=src.stat().st_size, source_sha256=source_sha,
                        stored=str(archived), stored_bytes=dest.stat().st_size, stored_sha256=checksum(f),
                        restore="gzip-decompress" if compressed else "copy")

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        records = list(pool.map(save, sources))
    result = {"status": "PASS", "directory": str(args.archive.resolve()),
              "restore": "For each relative source, apply its indicated action and verify its source SHA-256. Access is limited to the private host.",
              "verified_files": len(records), "stored_bytes": sum(x["stored_bytes"] for x in records),
              "source_bytes": sum(x["source_bytes"] for x in records), "files": records}
    manifest = json.dumps(result, indent=2) + "\n"
    (args.archive / "PROVENANCE.json").write_text(manifest)
    public = {"status": "PASS", "scope": "Four publicly deposited European factor GWAS in both release variants, regional prepared inputs, paired baseline and full models, and their aggregate comparison inputs.",
              "verified_files": len(records), "stored_bytes": result["stored_bytes"], "source_bytes": result["source_bytes"],
              "full_private_readback": True}
    args.receipt.write_text(json.dumps(public, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for a in ("scratch", "archive", "receipt"):
        p.add_argument("--" + a, type=Path, required=True)
    main(p.parse_args())
