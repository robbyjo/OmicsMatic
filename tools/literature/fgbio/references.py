"""Retrieve the versioned public validation fixture, verify Git object bytes, and optionally archive reusable references."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import urlopen

REVISION="2ca9f8176f1f40ec1124c5182c58524766c95411"
FILES=("references/chr17.fa","references/chr17.dict","references/chr17.fa.fai",
       "testdata/fastqs/tiny/SRR6109255_1.fastq.gz","testdata/fastqs/tiny/SRR6109255_2.fastq.gz",
       "testdata/samplesheets/samplesheet.tiny.csv","LICENSE","README.md")
URL="https://raw.githubusercontent.com/nf-core/test-datasets/"+REVISION+"/"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--archive-references",action="store_true")
    args=p.parse_args()
    args.dir.mkdir(exist_ok=True)
    tree_url="https://api.github.com/repos/nf-core/test-datasets/git/trees/"+REVISION+"?recursive=1"
    tree={x["path"]:x for x in json.load(urlopen(tree_url,timeout=60))["tree"] if x["type"]=="blob"}
    files=[]
    for rel in FILES:
        name=Path(rel).name
        path=args.dir/name
        if not path.exists():
            with urlopen(URL+rel,timeout=90) as stream,path.open("xb") as out:
                for part in iter(lambda:stream.read(4<<20),b""):out.write(part)
        data=path.read_bytes()
        digest=hashlib.sha256(data).hexdigest()
        blob=hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()
        assert len(data)==tree[rel]["size"] and blob==tree[rel]["sha"],"Original git input mismatch: "+name
        row={"name":name,"bytes":len(data),"sha256":digest,"git_blob":blob,"source":URL+rel}
        if args.archive_references and not name.endswith(".fastq.gz"):
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
            from pinned_reference import mirror_original
            row=mirror_original(path,name,row,"gs://fhs-data/joehanes/omicsmatic/references/fgbio/fastquorum-"+REVISION[:12]+"/")
        files.append(row)
    with args.out.open("x",encoding="utf-8") as stream:
        json.dump({"status":"PASS","public_source_revision":REVISION,"source_fixture":"nf-core/fastquorum software test data",
                   "external_human_reads":"SRR6109255 (public 1% subset, peritoneal fluid). Recover both inputs from the pinned upstream URLs and verify SHA-256.",
                   "reference_scope":"The GCS reference bundle contains the human chr17 FASTA and sidecars, upstream layout and notices. Human sample reads remain available from their original public repository.",
                   "files":files},stream,indent=2);stream.write("\n")


if __name__=="__main__":
    main()
