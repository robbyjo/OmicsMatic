"""Recover and validate the complete original public SnapATAC and 10x inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

REVISION = "249f163482c6e4032233ae8dc46a911741de781a"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/snapatac-legacy/v1/"
MOUSE = "https://cf.10xgenomics.com/samples/cell-atac/1.1.0/atac_v1_adult_brain_fresh_5k/atac_v1_adult_brain_fresh_5k_"
PBMC = "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_"
SOURCES = {
    "SnapATAC-" + REVISION + ".tar.gz": ("https://codeload.github.com/r3fang/SnapATAC/tar.gz/" + REVISION, 27623044, "8914c04baa1bcaa0f036685e4296206632f0a8b1516988d12028564b4d1f9bf6"),
    "mouse-5k-fragments.tsv.gz": (MOUSE + "fragments.tsv.gz",1048625268,"81b37057f4a5c2e8fa2d4c39aa0ba4fbb1703fdb476761eb9973a033c5de6589"),
    "mouse-5k-singlecell.csv": (MOUSE + "singlecell.csv",28659854,"ff6c30df8f7464bf492ac4ade94022b055435ff8d18cb52e71fb60af627e7f8e"),
    "pbmc-3k-filtered.h5": (PBMC + "filtered_feature_bc_matrix.h5",38844318,"5fbff5a4d85e0df345f6502e966ec787a8a4c429fd6b88a8772c43fd915cf3ff"),
    "mm10.chrom.sizes": ("https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes",1405,"55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f"),
    "mm10-blacklist.bed.gz": ("https://raw.githubusercontent.com/Boyle-Lab/Blacklist/61a04d2c5e49341d76735d485c61f0d1177d08a8/lists/Blacklist_v1/mm10-blacklist.bed.gz",1263,"8cc8a1b3bea1741030e9144785d63dd58acb39f72d71ac47298c0b78328acac9"),
    "snaptools-1.4.8.tar.gz": ("https://files.pythonhosted.org/packages/aa/98/a3caf2674da1712280276d27f8e9bb1def1cca6eb30fc7213344dc363862/snaptools-1.4.8.tar.gz",31828,"76b9aa1d61024143f80b2de1aea751cd9edc693bfea78107847a4959de38a3e8"),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--mirror", action="store_true")
    a = p.parse_args()
    a.refs.mkdir(parents=True,exist_ok=True)

    def obtain(name):
        url, size, sha = SOURCES[name]
        path = a.refs / name
        if not path.exists():
            with urlopen(url,timeout=180) as src, path.open("xb") as dst:
                shutil.copyfileobj(src,dst,2 << 20)
        h = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(2 << 20), b""):
                h.update(block)
        if path.stat().st_size != size or h.hexdigest() != sha:
            raise ValueError("Incomplete or changed source: " + name)
        row = dict(name=name, source=url, bytes=size, sha256=sha)
        return mirror_original(path,name,row,PREFIX) if a.mirror else row

    with ThreadPoolExecutor(max_workers=4) as pool:
        objects = list(pool.map(obtain,SOURCES))
    with a.out.open("x") as f:
        json.dump(dict(status="PASS",revision=REVISION,objects=objects),f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
