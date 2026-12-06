"""Archive original, public reference documents, gene annotation and cohort-level summaries."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gtex-pipeline/study-v1/"
GEA = "https://ddbj.nig.ac.jp/public/ddbj_database/gea/experiment/E-GEAD-000/E-GEAD-759/"
NBDC = "https://humandbs-production.ddbj.nig.ac.jp/files/hum0343/"
PUBLIC = {
    "P157-code.zip": "https://codeload.github.com/QingboWang/japan_covid_taskforce_multi_omics/zip/c954290d5f31faa92e37a8d15bda69cf7cdfabe3",
    "P157-idf.txt": GEA + "E-GEAD-759.idf.txt",
    "P157-filelist.txt": GEA + "E-GEAD-759.filelist.txt",
    "P157-dictionary.txt": NBDC + "readme_wang_qs_et_al_2024_japan_covid19_taskforce.txt",
    "P157-qtl.zip": NBDC + "hum0343.v3.qtl.v1.zip",
    "P157-supplement.xlsx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11525184.1/41588_2024_1896_MOESM3_ESM.xlsx",
    "gencode.v30.annotation.gtf.gz": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_30/gencode.v30.annotation.gtf.gz",
    "P182-tableS2.xlsx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc3.xlsx",
    "P182-portal-data": "https://api.kpndataregistry.org/api/d/4oQxAy",
    "P182-portal-header": "https://api.kpndataregistry.org/api/d/6hVrrc",
}


def archive(name, sources, study):
    f = (study / "sources" if name == "P157-qtl.zip" else sources) / name
    h = hashlib.sha256()
    with f.open("rb") as value:
        for block in iter(lambda: value.read(4 << 20), b""):
            h.update(block)
    return mirror_original(f, name, dict(name=name, source=PUBLIC[name], bytes=f.stat().st_size, sha256=h.hexdigest()), PREFIX)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("sources", "study", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    with ThreadPoolExecutor(max_workers=5) as pool:
        objects = list(pool.map(lambda name: archive(name, a.sources, a.study), sorted(PUBLIC)))
    with a.out.open("x") as out:
        json.dump(dict(schema_version=1, prefix=PREFIX, objects=objects, total_bytes=sum(x["bytes"] for x in objects)), out, indent=2)
        out.write("\n")
