"""Preserve the public study input bytes and verify every immutable GCS generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import quote
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/snapatac-legacy/studies-v1/"
P153 = "https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/K562_Xu/"
PIPELINE = "https://raw.githubusercontent.com/EngreitzLab/scE2G/754ce2af985d201cf1a2e3e692aed09d233a16f1/"
PREDICTIONS = "https://data.broadinstitute.org/scE2Gpredictions/"
OLD = PREDICTIONS + "old/K562_Xu/SnapATAC/"
SOURCE = {
    "P043-sample.h5ad.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7876nnn/GSM7876980/suppl/GSM7876980_CEMBA190711_8E_rm_dlt.h5ad.gz",
    "P043-cellmeta.txt": "https://catlas.org/catlasv1/wholemousebrain/data/Supplementary_Tables/" + quote(
        "SI Table 2 Metadata table for all the 2.3 million nuclei in the snATAC-seq data.txt"),
    "P153-Xu-scores.tsv.gz": PREDICTIONS + "K562_Xu/SnapATAC/pairs.E2G.res.tsv.gz",
    "P153-Xu-default.tsv.gz": OLD + "SnapATAC.K562_Xu_Default.predictions.tsv.gz",
    "P153-Xu-former.tsv.gz": OLD + "SnapATAC.K562_Xu.predictions.tsv.gz",
    "P153-Xu-default.ipynb": P153 + "SnapATAC.default/SnapATAC.250212.ipynb",
    "P153-Xu-uniform.ipynb": P153 + "SnapATAC/SnapATAC.250212.ipynb",
    "P153-GenesTSS500.tsv": PIPELINE + "resources/genome_annotations/CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed",
    "P153-supp.xlsx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM3_ESM.xlsx",
}
for cluster in (1, 2):
    for filename in ("atac_fragments.tsv.gz", "rna_count_matrix.csv.gz"):
        SOURCE[f"P153-cluster{cluster}-{filename}"] = PIPELINE + f"resources/example_chr22_multiome_cluster/cluster{cluster}/{filename}"


def hashfile(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--download", action="store_true", help="Download missing originals into the named source directory.")
    args = parser.parse_args()
    args.source_dir.mkdir(exist_ok=True, parents=True)
    def preserve(item):
        name, url = item
        path = args.source_dir/name
        if not path.exists() and args.download:
            with urlopen(url, timeout=120) as response, path.with_suffix(path.suffix+".partial").open("xb") as stream:
                for chunk in iter(lambda: response.read(1024*1024), b""):
                    stream.write(chunk)
            path.with_suffix(path.suffix+".partial").rename(path)
        size = path.stat().st_size
        assert size > 0
        return mirror_original(path, name, {"source": url, "relative_name": name, "bytes": size, "sha256": hashfile(path)}, PREFIX)
    with ThreadPoolExecutor(4) as pool:
        refs = list(pool.map(preserve, sorted(SOURCE.items())))
    assert len(refs) == 13 and all(r["full_generation_readback_verified"] for r in refs)
    result = {"status": "PASS", "objects": len(refs), "total_bytes": sum(r["bytes"] for r in refs),
              "scope": "Public original mouse atlas library and annotation, cell-line source matrices, archived genomic predictions, source notebooks and source annotations.", "files": refs}
    args.receipt.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
