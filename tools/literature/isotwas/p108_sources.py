"""Recover the two released archives and the adult-brain source worksheet from their original publishers."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from urllib.request import urlopen
import zipfile

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/isotwas/P108-v1/"
SOFTWARE = "isotwas-1.0.0.zip"
MANUSCRIPT = "isotwas-manu-1.0.0.zip"
TABLE = "P108-SupplementaryData11.xlsx"
FILES = {
    SOFTWARE: ("https://zenodo.org/api/records/8322994/files/bhattacharya-a-bt/isotwas-v1.0.0.zip/content",
               11380054, "e08f69edb1a25153c373381d06a6b1b6b88b85e56fb29cfbcfd02550590bc4fe"),
    MANUSCRIPT: ("https://zenodo.org/api/records/8323002/files/bhattacharya-a-bt/isotwas_manu_scripts-v1.0.0.zip/content",
                 77379, "64d74509aae7cf7d00691ed478ccae0a77e56e12106bea656a8afe594d7132fb"),
    TABLE: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM15_ESM.xlsx",
            64555674, "af3676b700cd3f11f1584010ef0424a0fd32ad8230b8e9511e6e568970a3a544"),
}
GENES = ("ENSG00000070831", "ENSG00000162552", "ENSG00000230068")


def restore(directory, release, receipt):
    directory.mkdir(parents=True, exist_ok=True)
    records = []
    for name, (url, size, digest) in FILES.items():
        path = directory / name
        if not path.exists():
            temp = path.with_suffix(path.suffix + ".part")
            with temp.open("xb") as f, urlopen(url, timeout=120) as source:
                shutil.copyfileobj(source, f)
            if temp.stat().st_size != size or hashlib.sha256(temp.read_bytes()).hexdigest() != digest:
                raise IOError(f"Download differs from the published source: {name}")
            temp.replace(path)
        with path.open("rb") as f:
            if path.stat().st_size != size or hashlib.file_digest(f,"sha256").hexdigest() != digest:
                raise IOError(f"Unexpected source bytes: {name}")
        if receipt is not None:
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
            from pinned_reference import mirror_original
            records.append(mirror_original(path,name,{"source":url,"bytes":size,"sha256":digest},PREFIX))
    if receipt is not None:
        receipt.write_text(json.dumps({"objects":records},indent=2)+"\n",encoding="utf-8")
    if release is None:
        return
    release.mkdir()
    core = ["R/burdenTest.R", "DESCRIPTION", "vignettes/stageassoc.Rmd", "docs/articles/stageassoc.html",
            "inst/extdata/tutorial_SCZ_2022.hm3_filter.sumstats.gz"]
    core += [f"inst/extdata/{gene}_{suffix}.RDS" for gene in GENES for suffix in ("isoTWAS","LDMatrix")]
    paper = ["Real Data/Association Testing/runAdultNominalAssociations.R",
             "Real Data/Association Testing/ScreenConfirm_Adult.R"]
    for name, prefix, files in [(SOFTWARE,"bhattacharya-a-bt-isotwas-f9563cd/",core),
                                (MANUSCRIPT,"bhattacharya-a-bt-isotwas_manu_scripts-c0e9da9/",paper)]:
        with zipfile.ZipFile(directory/name) as z:
            for rel in files:
                dest = release / rel
                dest.parent.mkdir(exist_ok=True,parents=True)
                with z.open(prefix+rel) as source, dest.open("xb") as f:
                    shutil.copyfileobj(source,f)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path)
    p.add_argument("--new-release",type=Path)
    p.add_argument("--public-reference-receipt",type=Path)
    a=p.parse_args()
    restore(a.originals,a.new_release,a.public_reference_receipt)
