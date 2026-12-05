"""Identify official UCSC release tags and fingerprint the converter and range-handling sources."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import urllib.request

REPO = "ucscGenomeBrowser/kent"
TAGS = {
    "v479_base":"864846249d1323e9d51366ea37d6b3684b0abc9b",
    "v479_branch.1":"864846249d1323e9d51366ea37d6b3684b0abc9b",
    "v506_base":"7d874dc87acddfe2d8e7bd5dba46d6bda5f270ce",
    "v506_branch.1":"d6a09c069b4f60211c82d9a3535d1c9be17e2dcd",
    "v506_branch.2":"00daf048d97cc8f1b41731fb726f209e3a9a1588",
}
FILES = ["src/utils/bigWigToWig/bigWigToWig.c","src/lib/bwgQuery.c",
         "src/lib/bigBedCmdSupport.c","src/inc/bigBedCmdSupport.h","LICENSE"]


def load(tag):
    ref = f"https://api.github.com/repos/{REPO}/git/ref/tags/{tag}"
    with urllib.request.urlopen(ref) as f:
        commit = json.load(f)["object"]["sha"]
    if commit != TAGS[tag]:
        raise ValueError(f"Tag changed: {tag}")
    result = {}
    for path in FILES:
        url=f"https://raw.githubusercontent.com/{REPO}/{commit}/{path}"
        with urllib.request.urlopen(url) as data:
            result[path] = hashlib.sha256(data.read()).hexdigest()
    return tag, {"commit":commit, "file_sha256":result}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as pool:
        tags=dict(pool.map(load,TAGS))
    for group in (("v479_base","v479_branch.1"),("v506_base","v506_branch.1","v506_branch.2")):
        assert all(tags[g]["file_sha256"] == tags[group[0]]["file_sha256"] for g in group)
    receipt={"upstream":"https://github.com/ucscGenomeBrowser/kent", "tags":tags,
             "license":"MIT applies to these UCSC utility and library source directories.",
             "licensing_page":"https://genome.ucsc.edu/license/",
             "binary_version_evidence":"Original ELF strings identify kent source version 479 and 506. The executable paths and byte digests appear in ORIGINAL-CONTROLS.json. The precise binary build commit is unreported; the checked conversion, interval, and range files agree across the corresponding release tags."}
    a.out.write_text(json.dumps(receipt,indent=2)+"\n")
