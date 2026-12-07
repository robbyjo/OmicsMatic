"""Pin reusable original sources; record public upstream recovery for study-specific originals."""
import argparse
import hashlib
import importlib.util
import json
import tempfile
from pathlib import Path

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/cibersortx/study-sources-v1/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
CORTEX = "https://cells.ucsc.edu/cortex-dev/"
NEMO = "https://data.nemoarchive.org/publication_release/"
BAG = "Weill_Neurohub_Shen_3D_Epigenome_Human_Cortex-bag-2026-06-02"
RNA = "Analysis_bag_3_Weill_Neurohub_Shen_3D_Epigenome_Human_Cortex_Analysis_RNA-seq.tgz"
REUSABLE = {
    "P046-paper.pdf": PMC + "PMC13668669.1/PMC13668669.1.pdf",
    "P148-paper.pdf": PMC + "PMC13553305.1/PMC13553305.1.pdf",
    "P046-cellbrowser.json": CORTEX + "dataset.json",
    "P046-meta.tsv": CORTEX + "meta.tsv",
    "P046-exprMatrix.tsv.gz": CORTEX + "exprMatrix.tsv.gz",
    "P046-release.tgz": NEMO + BAG + ".tgz",
    "P046-public-RNA-bag.tgz": NEMO + BAG + "/" + RNA,
    "tximport-source.tar.gz": "https://codeload.github.com/bioc/tximport/tar.gz/b665ba9824ba7932e65c3113d67b975bee4206b3",
}
SUPPLEMENTS = {
    "P046-table.zip": PMC + "PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip",
    "P148-tables.xlsx": PMC + "PMC13553305.1/41588_2026_2692_MOESM4_ESM.xlsx",
}


def source(path, url):
    with path.open("rb") as stream:
        return dict(source_url=url, bytes=path.stat().st_size,
                    sha256=hashlib.file_digest(stream, "sha256").hexdigest())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for n in ("refs", "bulk_manifest", "mirror_helper", "receipt"):
        ap.add_argument(n, type=Path)
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("mirror", a.mirror_helper)
    mirror = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mirror)
    lock = {"gcs_bundle_prefix": PREFIX, "files": {n: source(a.refs/n, u) for n, u in REUSABLE.items()}}
    with tempfile.TemporaryDirectory(dir=a.receipt.parent) as temp:
        path = Path(temp)
        (path/"lock.json").write_text(json.dumps(lock))
        verified = mirror.mirror(a.refs, path/"lock.json", path/"readback.json", PREFIX, 90_000_000)
    for n, f in verified["files"].items():
        f["restore"] = ["gcloud", "storage", "cp", f["uri"] + "#" + f["generation"], n]
    upstream = {n: source(a.refs/n, u) for n, u in SUPPLEMENTS.items()}
    for f in json.loads(a.bulk_manifest.read_text()):
        restored = source(a.refs/"4dn"/f["name"], f["source_url"])
        assert restored["sha256"] == f["sha256"] and restored["bytes"] == f["bytes"]
        upstream[f["name"]] = dict(**restored, md5=f["md5"], public_drs_url=f["public_drs_url"])
    result = dict(status="PASS", original_reusable_objects=len(verified["files"]),
                  all_full_generations_verified=True, files=verified["files"],
                  gcs_bytes=sum(f["bytes"] for f in verified["files"].values()),
                  original_upstream_and_private=upstream, study_results_uploaded=False)
    with a.receipt.open("x") as output:
        output.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
