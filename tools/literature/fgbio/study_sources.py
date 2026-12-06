"""Inventory published study inputs using public metadata. Do not fetch participant sequence files."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import urllib.error
import urllib.request


EGA = "https://metadata.ega-archive.org/"
MENDELEY = "https://data.mendeley.com/public-api/datasets/cjfmmc95dm"
EPICC = "elakatos/EPICC_immune_analysis"
EPICC_REF = "1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e"
PEACE = "oriolpich/normal_tissues_nature_2025"
PEACE_REF = "e7bbb9e48c41ddec2a87db557f1d937bfd6d5042"
PIPE = "src/duplex_nf/DuplexPipe/"
READS = re.compile(r"\.(?:bam|sam|cram|fastq|fq)(?:\.gz)?$", re.I)


def payload(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "*/*"}), timeout=30).read()


def metadata(url):
    request = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic literature audit", "Accept": "application/json"})
    with urllib.request.urlopen(request, timeout=30) as response:
        return json.load(response)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def ega(accession):
    info = metadata(EGA + "datasets/" + accession)
    files = metadata(EGA + "datasets/" + accession + "/files")
    rows = sorted([(f["accession_id"], f["extension"], f["filesize"], f["unencrypted_checksum"]) for f in files])
    assert len({r[0] for r in rows}) == len(rows) and all(r[2] > 0 for r in rows)
    return {"accession": accession, "dataset_url": EGA + "datasets/" + accession, "files_url": EGA + "datasets/" + accession + "/files",
            "source_description": info["description"], "samples_in_dataset_metadata": info["num_samples"],
            "access": info["access_type"], "released_flag": info["is_released"], "access_policy": info["policy_accession_id"],
            "file_counts": dict(sorted(Counter(r[1] for r in rows).items())), "file_count": len(rows),
            "bytes_listed": sum(r[2] for r in rows), "sorted_accession_extension_size_checksum_sha256": digest(json.dumps(rows).encode())}


def mendeley_listing(kind):
    last = None
    for host in (MENDELEY, MENDELEY.replace("data.mendeley.com", "elsevier.digitalcommonsdata.com")):
        default = {"User-Agent": "Mozilla/5.0", "Accept": "*/*"}
        variants = [default, {**default, "Referer": "https://data.mendeley.com/datasets/cjfmmc95dm/2"}]
        try:
            with urllib.request.urlopen(urllib.request.Request(host + kind, method="HEAD", headers=default), timeout=15) as head:
                length = int(head.headers.get("Content-Length", 0))
            if 0 < length < 16 * 1024 * 1024:
                variants.append({**default, "Range": f"bytes=0-{length - 1}"})
        except urllib.error.HTTPError:
            pass
        for headers in variants:
            request = urllib.request.Request(host + kind, headers=headers)
            try:
                return json.load(urllib.request.urlopen(request, timeout=25))
            except urllib.error.HTTPError as exc:
                last = exc
    raise RuntimeError("Could not retrieve the public Mendeley index " + kind) from last


def mendeley():
    folders = mendeley_listing("/folders/2")
    by_id = {x["id"]: x for x in folders}
    def path(folder):
        parts = []
        while folder in by_id:
            parts.insert(0, by_id[folder]["name"])
            folder = by_id[folder].get("parent_id")
        return "/".join(parts)
    def get(folder):
        endpoint = "/files?folder_id=" + folder + "&version=2"
        try:
            rows = mendeley_listing(endpoint + "&$start=0&$limit=1000")
        except RuntimeError:
            rows = mendeley_listing(endpoint)
        assert isinstance(rows, list) and len(rows) < 1000
        return [{"path": "/".join(filter(None, (path(folder), r["filename"]))), "id": r["id"], "bytes": r["size"],
                 "sha256": r["content_details"]["sha256_hash"]} for r in rows]
    with ThreadPoolExecutor(max_workers=5) as pool:
        files = sorted([row for batch in pool.map(get, ["root", *sorted(by_id)]) for row in batch], key=lambda r: r["path"])
    assert len({r["id"] for r in files}) == len(files)
    return {"doi": "10.17632/cjfmmc95dm.2", "folder_index": MENDELEY + "/folders/2",
            "file_index_template": MENDELEY + "/files?folder_id={folder_id}&version=2", "folders": len(folders),
            "files": len(files), "listed_bytes": sum(r["bytes"] for r in files), "sorted_file_index_sha256": digest(json.dumps(files).encode()),
            "file_counts_by_extension": dict(sorted(Counter(Path(r["path"]).suffix.lower() for r in files).items())),
            "gzip_inner_suffixes": dict(sorted(Counter(Path(r["path"][:-3]).suffix.lower() for r in files if r["path"].lower().endswith(".gz")).items())),
            "other_extension_names": [r["path"] for r in files if Path(r["path"]).suffix.lower() not in (".csv", ".gz", ".rds", ".txt", ".xlsx")],
            "potential_sequence_files": [r["path"] for r in files if READS.search(r["path"])],
            "archives": [r for r in files if r["path"].lower().endswith((".zip", ".tar", ".tgz", ".tar.gz", ".7z"))],
            "files_with_umi_or_molecule_in_name": [r["path"] for r in files if re.search("umi|molecul|grouped", r["path"], re.I)]}


def sources():
    ffpe = ega("EGAD50000001650")
    peace = ega("EGAD00001015726")
    assert ffpe["access"] == peace["access"] == "controlled" and ffpe["file_counts"] == {"bam": 94}
    assert [row["accession_id"] for row in metadata(EGA + "studies/EGAS50000001154/datasets")] == [ffpe["accession"]]
    tree_url = "https://api.github.com/repos/" + EPICC + "/git/trees/" + EPICC_REF + "?recursive=1"
    tree = metadata(tree_url)
    files = sorted(r["path"] for r in tree["tree"] if r["type"] == "blob")
    assert not tree["truncated"] and not any(READS.search(f) for f in files)
    release = metadata("https://zenodo.org/api/records/16599726")
    scripts = {}
    for name in ("modules/preprocessing.nf", "subworkflows/preprocessing.nf", "conf/config.conf"):
        url = f"https://raw.githubusercontent.com/{PEACE}/{PEACE_REF}/{PIPE}{name}"
        source = payload(url)
        scripts[name] = {"source": url, "bytes": len(source), "sha256": digest(source)}
    return {"P137": {"doi": "10.1038/s41588-025-02349-1", "ffpe_study": "EGAS50000001154", "ffpe_panel": ffpe,
                     "distinct_fresh_frozen_wgs": "EGAS00001005230", "public_downstream_data": mendeley(),
                     "author_repository": {"url": tree_url, "commit": EPICC_REF, "tag": "publication", "files": files,
                                           "release": release["doi"], "zenodo_archive": [{k: r[k] for k in ("key", "size", "checksum")} for r in release["files"]]}},
            "P036": {"doi": "10.1038/s41586-025-09792-4", "dataset": peace, "author_pipeline": scripts, "pipeline_commit": PEACE_REF}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    result = json.dumps(sources(), indent=2, ensure_ascii=False) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8", newline="\n") as dest:
        dest.write(result)
