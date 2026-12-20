# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch the public processed expression controls and the authors' archived analysis code."""
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile
import urllib.request
import zipfile

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{}nnn/GSE{}/suppl/"
FILES = {}
for accession, filename, size, sha in [
    ("299740", "all_genes.csv.gz", 232323, "7c708a8760fb32ee09addefc0c46ff9749c2e12492249f7d30382f196117d5b9"),
    ("299740", "cell_metadata.csv.gz", 1473751, "d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c"),
    ("299740", "count_matrix.mtx.gz", 366321058, "f2661f42992979cf1e3b3d8c5536fa18c6858d2a9d44aabd4b07bf8adcae9d21"),
    ("299740", "Parse_Biosciences_Evercode_WT_Sample_Loading_Table_v2.xlsx", 116435,
     "b98e593b23a5192c22f5656ded4c06fbf36b74011dbcc0160fdb3551586d2200"),
    ("335423", "cell_metadata.csv.gz", 45355709, "9ca04766ab350c705cd71dd2c0e9bf21c4cb4dcce4fc92226e6dfaf6cceecb5a"),
    ("335423", "readme.txt", 782, "6220f88a8868c3d2773262e439368100485a52850ea18dc019456eef758ffbd7"),
]:
    key = f"GSE{accession}_{filename}"
    FILES[key] = (GEO.format(accession[:3], accession) + key, size, sha)
FILES["study-v1.1.1.zip"] = (
    "https://zenodo.org/api/records/16834060/files/allie-burns/2025_Coda_NatureGenetics-v1.1.1.zip/content",
    29262, "2a42be3f62ba3f29202c626080899a169d92f103337b3306acd7f7c0b61a21c5")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(folder):
    for k, (_, size, sha) in FILES.items():
        p = folder / k
        if p.stat().st_size != size or digest(p) != sha:
            raise ValueError(f"Check source or incomplete download of {k}")
    with zipfile.ZipFile(folder / "study-v1.1.1.zip") as z:
        root = "allie-burns-2025_Coda_NatureGenetics-3b37a39/code/2_singleNuclear-RNAseq/"
        align = z.read(root + "1_runAlignments.sh").decode()
        study = z.read(root + "2_seurat_processing.R").decode()
        if not all(t in align for t in ("--mode comb", "--chemistry v3", "sublibrary8")) or not all(
                t in study for t in ("ReadParseBio", "min.features = 100", "min.cells = 20", "percent.mt")):
            raise ValueError("Study methods changed")


def fetch(folder):
    if folder.exists():
        raise FileExistsError("Choose a new output directory")
    with tempfile.TemporaryDirectory(dir=folder.parent) as temp:
        stage = Path(temp) / "data"
        stage.mkdir()
        for k, (url, _, _) in FILES.items():
            with urllib.request.urlopen(url, timeout=300) as src, (stage / k).open("xb") as f:
                shutil.copyfileobj(src, f)
        verify(stage)
        stage.rename(folder)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--out", type=Path)
    g.add_argument("--verify", type=Path)
    a = p.parse_args()
    if a.out:
        fetch(a.out)
    else:
        verify(a.verify)
    print("All public inputs verified")
