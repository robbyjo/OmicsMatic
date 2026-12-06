"""Archive only reusable public originals; read each exact GCS generation completely."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/yak/study-v1/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
ENA = "https://www.ebi.ac.uk/ena/browser/api/fasta/"
KG = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/"
SOURCES = {
    "P164-supplement.xlsx": PMC + "PMC12597820.1/41588_2025_2367_MOESM3_ESM.xlsx",
    "P164-notes.pdf": PMC + "PMC12597820.1/41588_2025_2367_MOESM1_ESM.pdf",
    "P235-supplement.xlsx": PMC + "PMC11344006.1/mmc2.xlsx",
    "P235-notes.pdf": PMC + "PMC11344006.1/mmc1.pdf",
    "P164-ena-runs.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB47108&result=read_run&fields=run_accession,study_accession,sample_alias,instrument_platform,library_strategy,submitted_format,submitted_bytes,fastq_bytes,fastq_ftp,submitted_ftp&format=tsv&limit=0",
    "P164-anchor-B6.fa": ENA + "CM001012.3",
    "P164-anchor-CAST.fa": ENA + "OW971835.1",
    "P164-t2t-B6.fa": ENA + "OZ077260.1",
    "P164-t2t-CAST.fa": ENA + "OZ077279.1",
    "P235-1KG-main.index": KG + "1000G_2504_high_coverage.sequence.index",
    "P235-1KG-related.index": KG + "1000G_698_related_high_coverage.sequence.index",
    "P235-1KG-pedigree.tsv": KG + "20130606_g1k_3202_samples_ped_population.txt",
    "hg38ToHs1.over.chain.gz": UCSC + "hg38/liftOver/hg38ToHs1.over.chain.gz",
    "GRCh38-chr11.fa.gz": UCSC + "hg38/chromosomes/chr11.fa.gz",
    "hifiasm-0.15.1.tgz": "https://codeload.github.com/chhylp123/hifiasm/tar.gz/80877b9d0d38bde563e10a5042b6a168786dfc5c",
    "hifiasm-0.15.2.tgz": "https://codeload.github.com/chhylp123/hifiasm/tar.gz/24e5453781db3682cbee9dbaff92090ba71b7c7d",
}


def pin(directory, name):
    path = directory / name
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 << 20), b""):
            digest.update(chunk)
    row = dict(name=name, original_url=SOURCES[name], bytes=path.stat().st_size, sha256=digest.hexdigest())
    return mirror_original(path, name, row, PREFIX)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(lambda n: pin(args.sources, n), sorted(SOURCES)))
    with args.out.open("x") as stream:
        json.dump(dict(schema_version=1, prefix=PREFIX, objects=rows, total_bytes=sum(r["bytes"] for r in rows)), stream, indent=2)
        stream.write("\n")
