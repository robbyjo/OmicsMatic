"""Archive and independently read back the four original public PBMC/GRCh38 control inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

SOURCES = {
    "atac_pbmc_500.tsv.gz": ("https://doi.org/10.5281/zenodo.11352657",
        "https://zenodo.org/records/11352657/files/atac_pbmc_500_nextgem_fragments.tsv.gz?download=1",
        "196c5d7ee0169957417e9f4d5502abf1667ef99453328f8d290d4a7f3b205c6c"),
    "gencode_v41_GRCh38.gff3.gz": ("GENCODE v41 basic GRCh38 GFF3, identified by SnapATAC2 2.4.0",
        "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/gencode.v41.basic.annotation.gff3.gz",
        "b82a655bdb736ca0e463a8f5d00242bedf10fa88ce9d651a017f135c7c4e9285"),
    "hg38.chrom.sizes": ("UCSC GRCh38/hg38 chromosome sizes",
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes",
        "e1d9152418038457a959e949d99c9caf7ae3e4f87cfbb4ffe7d8b9a54ba1202b"),
    "hg38-blacklist.v2.bed.gz": ("Boyle Lab human GRCh38 ENCODE blacklist v2",
        "https://raw.githubusercontent.com/Boyle-Lab/Blacklist/d0527cdea356bf57d30535b48783804ca8d21031/lists/hg38-blacklist.v2.bed.gz",
        "c92e763af17271446194991e71917ac220593a5a3d40a06667be24178ef08cf2")
}


def hash_file(handle):
    h = hashlib.sha256()
    size = 0
    for part in iter(lambda: handle.read(1 << 20), b""):
        size += len(part)
        h.update(part)
    return size, h.hexdigest()


def archive(root, prefix, output):
    entries = []
    for name, (origin, url, expected) in SOURCES.items():
        local = root / name
        with local.open("rb") as f:
            size, digest = hash_file(f)
        if digest != expected:
            raise ValueError("Wrong input digest: " + name)
        obj = prefix.rstrip("/") + "/" + name
        describe = ["gcloud", "storage", "objects", "describe", obj, "--format=json"]
        current = subprocess.run(describe, capture_output=True)
        if current.returncode:
            subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(local), obj], check=True)
        stamp = json.loads(subprocess.check_output(describe))
        generation = str(stamp["generation"])
        exact = obj + "#" + generation
        with subprocess.Popen(["gcloud", "storage", "cat", exact], stdout=subprocess.PIPE) as p:
            actual = hash_file(p.stdout)
            if p.wait() or actual != (size, digest) or int(stamp["size"]) != size:
                raise ValueError("Pinned replacement readback failed: " + name)
        entries.append(dict(name=name, original=origin, source_url=url, bytes=size, sha256=digest, uri=obj,
                            generation=generation, crc32c=stamp["crc32c_hash"], full_generation_readback=True,
                            restore=f"gcloud storage cp '{exact}' '{name}'"))
    output.write_text(json.dumps(dict(references=entries), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument("prefix")
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    archive(args.sources, args.prefix, args.receipt)
