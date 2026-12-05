"""Verify and mirror public assay and genotype benchmark originals for SEAK."""
import argparse
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BIOC = "GeuvadisTranscriptExpr_1.34.0.tar.gz"
CRAN = "SNPassoc_2.3.1.tar.gz"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/seak/observed-controls-v1/"
SOURCES = {
    "gencode.v12.annotation.gtf.gz": ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_12/gencode.v12.annotation.gtf.gz",
                                      "f51bdefd1ac4945602f746b3c47208ac46e5d458af0f316017e4e837e04c8633"),
    BIOC: ("https://bioconductor.posit.co/packages/3.20/data/experiment/src/contrib/" + BIOC,
           "02b9b418f033b034e5611afc76f3efc9c05964cbdfe722cd5e0a52496122f50a"),
    CRAN: ("https://cran.r-project.org/src/contrib/" + CRAN,
           "26ee310a82e91e656dbbebfbca22bc2d63a14c5c19bac46b4654dbe77c6eb0f1"),
}
SECONDARY = {
    "counts.rds":"2ec5ce5312dd15e30c871d3cec72deaed8bbc6aadd2310d0d31b30d4fb96f809",
    "genotypes.rds":"e886f821c53d3c9eca0208edbed2cab6ab8760149498e0d70068bcf471ec5ff5",
    "gene_id_subset.rds":"f5342bc76a4bf35616f74a8ce795d3899c9a9cabedf2f7c73cd3712cd731f7bc",
    "snp_ranges.rds":"61545255fa12383816191c4c5ece044632dac43c6c1fa779a2c4ad916ad8b322",
    "gene_ranges.rds":"4a663d77e94cb9a371d7b0d8544c30273a959383268708e8aceb570748e8a30e",
}
for filename, sha in SECONDARY.items():
    SOURCES[filename] = ("https://zenodo.org/records/23612905/files/"+filename,sha)


def ensure(originals, name):
    path = originals / name
    source, expected = SOURCES[name]
    with path.open("rb") as reader:
        if hashlib.file_digest(reader,"sha256").hexdigest() != expected:
            raise ValueError("Unexpected upstream release bytes: " + name)
    return path


def mirror(originals, name):
    path = ensure(originals, name)
    url, sha = SOURCES[name]
    role = "released study input"
    if name == "gene_id_subset.rds":
        role = "secondary repository FlyBase gene ID list, excluded from human analysis"
    elif name in SECONDARY:
        role = "secondary author GEUVADIS subset for source comparison"
    row = {"source":url,"bytes":path.stat().st_size,"sha256":sha,"role":role}
    return name, mirror_original(path, name, row, PREFIX)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("originals",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=2) as pool:
        data=dict(pool.map(lambda name:mirror(args.originals,name),SOURCES))
    args.output.write_text(json.dumps({"files":dict(sorted(data.items()))},indent=2)+"\n",encoding="utf-8")
