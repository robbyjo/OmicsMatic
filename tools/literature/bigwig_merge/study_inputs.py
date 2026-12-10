"""Verify and archive four public CC71 EU-seq study tracks from GEO."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

import requests

SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262520/"
MATRIX = "GSE262520_series_matrix.txt.gz"
TRACK = "GSE262520_EUSeq.GFP.dTAG.1.577aa.CTCF_bTAG.Alfa.266.736aa.CTCF.ESC_"
CONDITIONS = {
    "control": ("Ctrl_TC0", ["GSM8970950", "GSM8970951"], "treatment: Control"),
    "agb1": ("AGB1_100nM_TC120", ["GSM8970952", "GSM8970953"], "treatment: 100nM AGB1 treatment for 2hr"),
}


def names(condition):
    return [TRACK + CONDITIONS[condition][0] + "_strand_CC71_" + strand + ".DEshiftNorm.bw"
            for strand in ("f", "r")]


def download(url, dest):
    part = dest.with_suffix(dest.suffix + ".part")
    if not dest.exists():
        with requests.get(url, stream=True, headers={"Accept-Encoding": "identity"}, timeout=(20, 120)) as resp:
            resp.raise_for_status()
            with part.open("wb") as out:
                for chunk in resp.iter_content(1024 * 1024):
                    out.write(chunk)
            length = resp.headers.get("Content-Length")
            if length and int(length) != part.stat().st_size:
                raise ValueError("Truncated response for " + url)
        part.replace(dest)
    # A second complete transfer also checks files reused after an interrupted run.
    with requests.get(url, stream=True, headers={"Accept-Encoding": "identity"}, timeout=(20, 120)) as resp:
        resp.raise_for_status()
        digest = hashlib.sha256()
        count = 0
        for chunk in resp.iter_content(1024 * 1024):
            count += len(chunk)
            digest.update(chunk)
        last_modified = resp.headers.get("Last-Modified")
    with dest.open("rb") as local:
        if dest.stat().st_size != count or hashlib.file_digest(local, "sha256").hexdigest() != digest.hexdigest():
            raise ValueError("Second source transfer differs for " + url)
    print(dest.name, count, digest.hexdigest(), flush=True)
    return {"url": url, "bytes": count, "sha256": digest.hexdigest(), "last_modified": last_modified}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("--prefix", required=True)
    args = p.parse_args()
    if not args.prefix.startswith("gs://"):
        p.error("Supply the reference bucket and prefix")
    stage = args.stage
    stage.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from biobambam2.capture_references import pin
    index = requests.get(SERIES + "suppl/", timeout=45)
    index.raise_for_status()
    inventory = sorted(re.findall(r'href="([^"/]+\.bw)"', index.text))
    if len(set(inventory)) != 22:
        raise ValueError("Inspect changed GEO series inventory")
    sources = {MATRIX: download(SERIES + "matrix/" + MATRIX, stage / MATRIX)}
    with gzip.open(stage / MATRIX, "rt") as f:
        rows = [row for row in csv.reader(f, delimiter="\t") if row]
    def fields(key):
        return [row[1:] for row in rows if row[0] == "!Sample_" + key]
    samples, = fields("geo_accession")
    titles, = fields("title")
    organism, = fields("organism_ch1")
    by_condition = {}
    if len(samples) != 60 or len(set(samples)) != 60:
        raise ValueError("Inspect changed GEO sample inventory")
    for key, (_, accessions, treatment) in CONDITIONS.items():
        sample_rows = []
        for acc in accessions:
            i = samples.index(acc)
            characteristics = [row[i] for row in fields("characteristics_ch1")]
            assert organism[i] == "Mus musculus" and treatment in characteristics and "batch: CC71" in characteristics
            assert any(row[i] == "Assembly: mm10" for row in fields("data_processing"))
            sample_rows.append(dict(accession=acc, title=titles[i], characteristics=characteristics))
        files = names(key)
        for name in files:
            assert name in inventory
            sources[name] = download(SERIES + "suppl/" + name, stage / name)
        by_condition[key] = {"files": files, "condition_metadata": sample_rows}
    refs = []
    for name, info in sources.items():
        obj = pin(stage / name, args.prefix.rstrip("/") + "/" + name)
        assert obj["sha256"] == info["sha256"] and obj["bytes"] == info["bytes"]
        refs.append(dict(obj, source=info))
    receipt = dict(status="PASS", series="GSE262520", assembly="mm10", sample_count=len(samples),
                   public_bigwigs=inventory, conditions=by_condition, references=refs,
                   scope="Series-level processed tracks. Sample accessions identify the corresponding conditions and do not establish per-replicate provenance.")
    out = stage / "references.json"
    data = (json.dumps(receipt, indent=2) + "\n").encode()
    if out.exists() and out.read_bytes() != data:
        raise ValueError("Existing reference receipt differs")
    out.write_bytes(data)


if __name__ == "__main__":
    main()
