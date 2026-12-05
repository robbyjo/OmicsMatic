"""Verify the public study archives and retain the original membership-lookup scripts with attribution."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/msigdbr/study-code-v1/"
P092 = "Crohns-Disease-scATAC-seq-Analysis-main/"
SOURCES = {
    "P032": ("13924126", "Statistical_analyses.zip", 32489,
             "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78", {
                 "Statistical_analyses/10_GSEA_analysis_MED12_KO.R":
                     "6e43f327290353b2f9357ece08b3ced83062269c72ae57d02351811ee2cd588f"}),
    "P092": ("21508422", "Crohns-Disease-scATAC-seq-Analysis_github.zip", 458808,
             "82652234f3a18613ded4d79adfbc1b7e0c95b4c0bc6674ff39e6df4017cbf67a", {
                 P092 + "21helper scripts/deg_dep_utils.R":
                     "d0dd99b56407235d7ffab87148f1965b853f4a6c60e1120aae30f492e05aee39",
                 P092 + "10topic analysis/6gene_score/6.1union_calculate.R":
                     "465d3eaa6f884593f3f5127a72e5259819055dd571396ffe04114bd57636544b",
                 P092 + "22manuscript preparation/4fasttopic_pathway.Rmd":
                     "31a4188b767ff40916f007209afefd64b7f911d77818aa38a0f9a3af8870e7f6"}),
}


def retrieve(url):
    request = Request(url, headers={"User-Agent": "OmicsMatic literature audit"})
    with urlopen(request, timeout=90) as response:
        return response.read()


def source_evidence(mirror):
    result = {"scope": "Original author code for the published human membership lookups. Archives are identified by DOI and hash. Each selected file retains the original deposited bytes.", "archives": {}, "objects": []}
    with TemporaryDirectory(prefix="omicsmatic-msigdbr-study-code-") as folder:
        for pid, (rid, archive_name, size, digest, members) in SOURCES.items():
            api = "https://zenodo.org/api/records/" + rid
            record = json.loads(retrieve(api))
            metadata = record["metadata"]
            if metadata.get("license", {}).get("id") != "cc-by-4.0" or metadata.get("access_right") != "open":
                raise ValueError("The public deposit terms changed: " + rid)
            original = next(f for f in record["files"] if f["key"] == archive_name)
            data = retrieve(original["links"]["self"])
            if len(data) != size or int(original["size"]) != size or hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Archive checksum or size changed: " + rid)
            attribution = dict(creator=[c["name"] for c in metadata["creators"]], title=metadata["title"],
                               doi="10.5281/zenodo." + rid, license="CC BY 4.0", license_url="https://creativecommons.org/licenses/by/4.0/")
            result["archives"][pid] = dict(attribution, archive=archive_name, bytes=size, sha256=digest, source=original["links"]["self"])
            with ZipFile(io.BytesIO(data)) as opened:
                for member, expected in members.items():
                    raw = opened.read(member)
                    if hashlib.sha256(raw).hexdigest() != expected:
                        raise ValueError("Study source differs: " + member)
                    file = Path(folder) / Path(member).name
                    row = dict(paper=pid, source=original["links"]["self"], archive_member=member,
                               source_doi=attribution["doi"], bytes=len(raw), sha256=expected)
                    if mirror:
                        file.write_bytes(raw)
                        row = mirror_original(file, pid + "/" + file.name, row, PREFIX)
                    result["objects"].append(row)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirror", action="store_true", help="Create missing GCS objects and check exact generations by full readback")
    args = cli.parse_args()
    print(json.dumps(source_evidence(args.mirror), indent=2, ensure_ascii=False))
