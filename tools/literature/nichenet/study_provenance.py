"""Check the P005 code deposit's complete R/command-history corpus against its public Git tree."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

COMMIT="d85ec36ca82bf22ef5cd6b48e7e68f3f9b73508a"
REPO="chopralab/Lesion-remote_astrocytes_govern_microglia-mediated_white_matter_repair"


def run(stage):
    refs=stage/"refs";tree=json.loads((refs/"study-tree.json").read_bytes())
    assert tree["sha"]==COMMIT and not tree["truncated"]
    blobs={item["sha"]:item for item in tree["tree"] if item["type"]=="blob"
           and item["path"].lower().endswith((".r",".rhistory",".md",".txt",".py",".ipynb",".rmd",".sh"))}
    directory=refs/"public-code";directory.mkdir(exist_ok=True)
    hits=0;records=[]
    for sha,item in blobs.items():
        f=directory/sha
        if not f.exists():
            with urlopen("https://raw.githubusercontent.com/"+REPO+"/"+COMMIT+"/"+quote(item["path"]),timeout=60) as req:
                f.write_bytes(req.read())
        b=f.read_bytes()
        assert hashlib.sha1(b"blob "+str(len(b)).encode()+bytes([0])+b).hexdigest()==sha
        hits+=int(b"nichenet" in b.lower())
        records.append({"path":item["path"],"git_blob":sha,"sha256":hashlib.sha256(b).hexdigest()})
    assert len(blobs)==14 and hits==0
    (stage/"analysis"/"verified-source-blobs.json").write_text(json.dumps(records,indent=2)+"\n")
    (stage/"STUDY-SOURCE.json").write_text(json.dumps(dict(status="PASS",commit=COMMIT,repository="https://github.com/"+REPO,
        tree_entries=len(tree["tree"]),distinct_text_or_code_blobs=len(blobs),nichenet_mentions=hits,
        conclusion="The paper links custom code for lipidomics. The pinned tree's scripts, command histories and README contain no NicheNet invocation. Source-data workbooks provide measured ligand and receiver data.",
        GEO="GSE312880",GEO_manifest_entries=len((refs/"GSE312880-filelist.tsv").read_text().splitlines())-2),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
