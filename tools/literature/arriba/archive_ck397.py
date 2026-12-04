"""Archive the public CK397 source run and exact GRCh38 reference files for replay."""
import argparse
from pathlib import Path
import json
from concurrent.futures import ThreadPoolExecutor

from mirror_references import mirror

ENA = "https://www.ebi.ac.uk/ena/browser/view/ERR13632337"
NCBI = "https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR13632337/ERR13632337"
ENSEMBL = "https://ftp.ensembl.org/pub/release-93/"
ASSEMBLY = "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
ANNOTATION = "Homo_sapiens.GRCh38.93.chr.gtf.gz"
GROUPS = {
    "run": [("reads/ERR13632337.sra", dict(source_url=NCBI, metadata_source="https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=ERR13632337",
            ena_record=ENA, ncbi_size=3063238257, ncbi_md5="66bfef74b0a6589562c6bdfa6b64c2af", sample="CK397", species="Homo sapiens"))],
    "genome": [("refs/" + filename, dict(source_url=ENSEMBL + directory + filename, checksum_source=ENSEMBL + directory + "CHECKSUMS",
              ensembl_bsd_sum=checksum, ensembl_release=93)) for filename, directory, checksum in (
              (ASSEMBLY, "fasta/homo_sapiens/dna/", "07119 860562"),
              (ANNOTATION, "gtf/homo_sapiens/", "05784 41909"))]}


def archive(work, group):
    def record(item):
        name, info = item
        if "ncbi_md5" in info:
            from hashlib import file_digest
            path = work / name
            with path.open("rb") as handle:
                if path.stat().st_size != info["ncbi_size"] or file_digest(handle, "md5").hexdigest() != info["ncbi_md5"]:
                    raise ValueError("Incomplete NCBI archive " + name)
        return mirror(work, item)
    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(record, GROUPS[group]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, required=True)
    cli.add_argument("--group", choices=GROUPS, required=True)
    cli.add_argument("--out", type=Path, required=True)
    opts = cli.parse_args()
    if opts.out.exists():
        cli.error("Choose an unused receipt path")
    objects = archive(opts.work, opts.group)
    with opts.out.open("x", encoding="utf-8") as f:
        json.dump({"source_study": "P082", "group": opts.group, "objects": objects}, f, indent=2)
        f.write("\n")
