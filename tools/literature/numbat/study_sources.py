"""Identify the exact authors' archived notebook and pin reusable source materials."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from urllib.parse import quote
from zipfile import ZipFile

import fsspec
import requests

SRC = "https://zenodo.org/api/records/20258071/files/adrenalglandscatlas-main.zip/content"
COMMIT = "5eb548cf9eaa330819fe6441bebefdacbb2dfbf1"
BASE = "gs://fhs-data/joehanes/omicsmatic/references/numbat/P117-v1/"


def audit(stage):
    refs = stage / "refs"
    with fsspec.open(SRC, "rb", block_size=524288) as active, ZipFile(active) as archive:
        paths = archive.namelist()
        members = [p for p in paths if p.endswith("/HumanAdult/ClonalAnalysis.Rmd")]
        assert len(members) == 1
        data = archive.read(members[0])
        gitlab = (refs / "ClonalAnalysis.Rmd").read_bytes()
        (refs / "Zenodo-ClonalAnalysis.Rmd").write_bytes(data)
        pattern = r"^dat(?:_count)? <- data.frame\(Aberrant = sapply.*?^\}\)\)"
        before = re.findall(pattern, data.decode(), re.M | re.S)
        after = re.findall(pattern, gitlab.decode(), re.M | re.S)
        assert len(before) == 4 and before == after
        fitted = re.search(r'nb <- readRDS\("([^"]+)"\)', data.decode()).group(1).split("/")[-1]
        names = [k for k in paths if k.split("/")[-1] in (fitted, "Numbat_Female_64_years.rds")]
        assert not names
        result = dict(doi="10.5281/zenodo.20258071", archive_bytes=active.size,
                      published_archive_md5="58902d856aa3b3fdbb21619e8c1b98d6",
                      entries=len(paths), notebook=members[0],
                      notebook_member_crc32=format(archive.getinfo(members[0]).CRC, "08x"),
                      notebook_sha256=hashlib.sha256(data).hexdigest(),
                      gitlab_commit=COMMIT, gitlab_notebook_sha256=hashlib.sha256(gitlab).hexdigest(),
                      notebook_bytes_identical=data == gitlab, four_count_and_fraction_expressions_identical=True,
                      version_difference="The archived notebook uses earlier donor aliases and the later GitLab notebook uses F64/F18. Both contain the same four cluster expressions. The older notebook is retained privately with its original bytes.",
                      donor_fitted_rds_found=False, full_archive_downloaded=False)
    report = dict(status="PASS", archive=result, objects=[])
    items = {"ClonalAnalysis.Rmd": "Authors' GitLab notebook at " + COMMIT + "; four scientific expressions match the archived CC BY 4.0 notebook",
             "zenodo-20258071.json": "Zenodo DOI record 10.5281/zenodo.20258071",
             "figshare-25158701.json": "Figshare public file metadata, including Fig. S31 checksum",
             "gitlab-tree.json": "GitLab commit " + COMMIT + " file inventory"}
    # Use only the authorized VM's identity. No credential is stored in a study output.
    identity = requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",
                            headers={"Metadata-Flavor":"Google"}, timeout=10)
    identity.raise_for_status()
    cloud = requests.Session()
    cloud.headers["Authorization"] = "Bearer " + identity.json()["access_token"]
    for name, role in items.items():
        path = refs / name
        uri = BASE + name
        key = uri.split("/", 3)[3]
        api = "https://storage.googleapis.com/storage/v1/b/fhs-data/o/" + quote(key, safe="")
        known = cloud.get(api,timeout=30)
        if known.status_code == 404:
            put = cloud.post("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o",
                             params={"uploadType":"media","name":key,"ifGenerationMatch":0},
                             headers={"Content-Type":"application/octet-stream"},data=path.read_bytes(),timeout=60)
            if put.status_code != 412: put.raise_for_status()
            known = cloud.get(api,timeout=30)
        known.raise_for_status()
        generation = known.json()["generation"]
        assert generation.isdigit()
        version = uri + "#" + generation
        readback = cloud.get(api,params={"alt":"media","generation":generation},timeout=30)
        readback.raise_for_status()
        data = readback.content
        assert data == path.read_bytes()
        report["objects"].append(dict(uri=uri, generation=generation, bytes=len(data),
            sha256=hashlib.sha256(data).hexdigest(), source=role, complete_generation_readback=True,
            restore=["gcloud","storage","cp",version,name]))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", type=Path)
    audit(p.parse_args().stage)
