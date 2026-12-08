"""Restore four CC BY 4.0 GWAS releases from Morrison et al. and the two publications' results."""
import argparse
import concurrent.futures
import hashlib
import json
import time
from pathlib import Path
import requests

ZENODO = "https://zenodo.org/api/records/3351659"
GWAS = ("glg_ldl", "glg_hdl", "glg_tg", "vanderHarst_cad")
ORIGINAL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0255-0/MediaObjects/41588_2018_255_MOESM"
MORRISON = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-020-0631-4/MediaObjects/41588_2020_631_MOESM3_ESM.xlsx"


def download(job):
    entry, dest = job
    dest.parent.mkdir(exist_ok=True, parents=True)
    size = entry.get("bytes")
    for attempt in range(5):
        try:
            if not dest.exists():
                tmp = dest.with_suffix(dest.suffix + ".part")
                with requests.get(entry["url"], timeout=(25, 120), stream=True) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as out:
                        for chunk in r.iter_content(2**20):
                            out.write(chunk)
                if size is not None and tmp.stat().st_size != size:
                    raise IOError("Incomplete download " + str(tmp))
                if "md5" in entry and hashlib.md5(tmp.read_bytes()).hexdigest() != entry["md5"]:
                    raise IOError("Publisher MD5 mismatch " + str(tmp))
                tmp.replace(dest)
            assert size is None or dest.stat().st_size == size
            if "md5" in entry:
                assert hashlib.md5(dest.read_bytes()).hexdigest() == entry["md5"]
            entry.update(bytes=dest.stat().st_size, sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
            return entry
        except (OSError, requests.RequestException) as exc:
            if attempt == 4:
                raise
            print(dest.name, str(exc)[:140],flush=True)
            time.sleep(2**attempt)


def collect(root):
    root.mkdir(exist_ok=True,parents=True)
    record = requests.get(ZENODO, timeout=45)
    record.raise_for_status()
    meta = record.json()
    assert meta["metadata"]["license"]["id"] == "cc-by-4.0"
    jobs = []
    for name in GWAS:
        key = name + "_summary_statistics.tsv.gz"
        obj, = [v for v in meta["files"] if v["key"] == key]
        algorithm, digest = obj["checksum"].split(":")
        assert algorithm == "md5"
        jobs.append((dict(file=key,url=obj["links"]["self"],md5=digest,bytes=obj["size"],
                          license="CC BY 4.0",doi="10.5281/zenodo.3351659"), root/key))
    for key,url in [("original-S1.pdf",ORIGINAL+"1_ESM.pdf"),("original-S12.xlsx",ORIGINAL+"4_ESM.xlsx"),
                    ("morrison-supplement.xlsx",MORRISON)]:
        jobs.append((dict(file=key,url=url,scope="Published numeric table for research verification; retain the publisher citation."),root/key))
    with concurrent.futures.ThreadPoolExecutor(max_workers=7) as pool:
        receipts = list(pool.map(download,jobs))
    (root/"source-inventory.json").write_text(json.dumps(receipts,indent=2)+"\n")


def publication(root):
    """Restore both JATS articles, the original premerged R object and the exact analysis scripts."""
    prefix = "https://raw.githubusercontent.com/jean997/cause/6257e6c66e6c1518c8750d1e4d2b4d6e42644fa5/"
    entries = {
        "morrison_lcv.R": "pipeline_code/R/lcv.R", "format_data.R": "pipeline_code/R/format_data.R",
        "merge_data.R": "pipeline_code/R/merge_data.R", "R_gwas_format.R": "R/gwas_format.R",
        "R_gwas_merge.R": "R/gwas_merge.R", "pipeline_code_config.yaml": "pipeline_code/config.yaml",
        "pipeline_code_gwas_pairs.csv": "pipeline_code/gwas_pairs.csv"
    }
    jobs = [(dict(url=prefix+up), root/"publication"/name) for name,up in entries.items()]
    jobs.append((dict(url=prefix+"example_data/LDL_CAD_merged.RDS",bytes=34541038),root/"refs/published-LDL-CAD-merged.RDS"))
    for name,idx in [("article","PMC6684375.1"),("morrison.xml","PMC7343608.1")]:
        jobs.append((dict(url=f"https://pmc-oa-opendata.s3.amazonaws.com/{idx}/{idx}.xml"),root/"publication"/name))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(download,jobs))


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out",type=Path)
    dataset = ap.parse_args().out
    collect(dataset)
    publication(dataset.resolve().parent)
