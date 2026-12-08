"""Check the pinned ancIBD author release for IBDseq commands in text and notebook input cells."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re

import requests

REVISION = "96cba990b29fde5b0e2a8275a05463a34e86e898"
REPOSITORY = "hringbauer/ancIBD"
PATTERN = re.compile(r"ibd[\s_-]*seq\b", re.I)

def get_json(url):
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    return r.json()

def inspect(blob):
    path = blob["path"]
    r = requests.get(f"https://raw.githubusercontent.com/{REPOSITORY}/{REVISION}/{path}", timeout=60)
    r.raise_for_status()
    data = r.content
    oid = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
    assert oid == blob["sha"] and len(data) == blob["size"]
    if path.endswith(".ipynb"):
        notebook = json.loads(data)
        body = [("cell_" + str(i), "".join(cell.get("source", [])))
                for i, cell in enumerate(notebook["cells"], 1)]
    else:
        body = [("text", data.decode("utf-8", "replace"))]
    hits = []
    for part, content in body:
        for i, line in enumerate(content.splitlines(), 1):
            if PATTERN.search(line):
                hits.append({"path":path, "part":part, "line":i})
    return hits

def main(output):
    response = get_json(f"https://api.github.com/repos/{REPOSITORY}/git/trees/{REVISION}?recursive=1")
    assert not response["truncated"]
    blobs = [x for x in response["tree"] if x.get("type") == "blob"]
    text = [x for x in blobs if x["path"].lower().endswith((".ipynb", ".r", ".py", ".sh", ".md", ".txt"))]
    with ThreadPoolExecutor(max_workers=8) as pool:
        hits = [r for rows in pool.map(inspect, text) for r in rows]
    result = dict(status="PASS", source=f"https://github.com/{REPOSITORY}/tree/{REVISION}",
                  revision=REVISION, complete_tree=True, all_blobs=len(blobs), searched_files=len(text),
                  searched_bytes=sum(x["size"] for x in text), examined_extensions=["ipynb","R","py","sh","md","txt"],
                  notebooks=sum(x["path"].endswith(".ipynb") for x in text), git_blob_sha1_verified=True,
                  method="Case-insensitive search for IBDseq, IBD-seq, IBD seq or IBD_seq in notebook source cells and text files. Cell execution outputs are excluded.",
                  matching_paths=[x["path"] for x in blobs if PATTERN.search(x["path"])], matching_lines=hits)
    with output.open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    main(p.parse_args().output)
