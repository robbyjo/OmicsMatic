"""Verify released P003 calls against the author code deposit, 4DN downloads and pinned components."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request
import zipfile
from study_roles import archive_metadata


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--code-zip",type=Path,required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    result=archive_metadata(args.code_zip)
    for filename,stats in result["compared_members"].items():
        local="P003-combine.py" if filename=="calculate-union-loops.py" else filename
        assert sha((args.reference/local).read_bytes())==stats["sha256"],local
    result["all_39_members_equal_pinned_reference"]=True
    releases=json.load(urllib.request.urlopen("https://zenodo.org/api/records/17451616",timeout=90))
    result["released_unions"]={}
    with zipfile.ZipFile(args.code_zip) as z:
        for source in releases["files"]:
            name=source["key"]
            data=urllib.request.urlopen(source["links"]["self"],timeout=120).read()
            assert len(data)==source["size"] and "md5:"+hashlib.md5(data).hexdigest()==source["checksum"]
            cell="H1" if name.startswith("H1ESC.") else "HFF" if name.startswith("HFFc6.") else None
            assert cell
            elsewhere=z.read("4DN-Joint-Analysis/benchmark-of-loop-detection/"+name)
            fourdn=gzip.decompress((args.reference/f"P003-{cell}-released-union.bedpe.gz").read_bytes())
            original=Counter(data.splitlines())
            assert original==Counter(elsewhere.splitlines())==Counter(fourdn.splitlines())
            result["released_unions"][cell]={"zenodo":source["links"]["self"],"bytes":len(data),"sha256":sha(data),
                "md5":source["checksum"],"rows":sum(original.values()),"unique_full_rows":len(original),
                "row_and_multiplicity_identical":True,"code_deposit_byte_identical":data==elsewhere,
                "fourdn_uncompressed_byte_identical":data==fourdn}
    assert len(result["released_unions"])==2
    args.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
