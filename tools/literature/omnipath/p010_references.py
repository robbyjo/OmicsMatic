"""Archive the original CC-BY expression reference and the shareable control response with its notices."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import urllib.request
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BASE = "gs://fhs-data/joehanes/omicsmatic/references/omnipath/"
EXPECTED_H5 = "4935faf997b3f78fdbe4c8ecdedfe04e01aec1c719dccacc794f05474dec2fa4"


def hexdigest(path):
    total = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(8 << 20), b""):
            total.update(block)
    return total.hexdigest()


def attribution_sources(path):
    sources = set()
    for key, field in (("interactions","sources"),("transmitters","database"),("receivers","database")):
        with (path/(key+".tsv")).open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sources.update(filter(None, row[field].split(";")))
    return sources


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", required=True, type=Path)
    p.add_argument("--academic", required=True, type=Path)
    p.add_argument("--cellphonedb", required=True, type=Path)
    p.add_argument("--resource-terms", required=True, type=Path, help="Complete response from https://omnipathdb.org/resources?format=json")
    p.add_argument("--out", required=True, type=Path, help="New folder for receipt and attribution notices")
    args = p.parse_args()
    args.out.mkdir()
    assert args.h5ad.name == "thymuscombined_xy.h5ad" and hexdigest(args.h5ad) == EXPECTED_H5
    h = {"name":args.h5ad.name,"bytes":args.h5ad.stat().st_size,"source":"https://zenodo.org/api/records/17525729/files/thymuscombined_xy.h5ad/content",
         "doi":"10.5281/zenodo.17525729","license":"CC-BY-4.0","upstream_md5":"93f85935fffb8a85c67fe210736f00f4","sha256":EXPECTED_H5}
    files = [mirror_original(args.h5ad,h["name"],h,BASE+"zenodo-17525729-v1/")]
    terms = json.loads(args.resource_terms.read_text())
    share = attribution_sources(args.cellphonedb)
    assert share == {"CellPhoneDB","CellPhoneDB_Cellinker"}
    assert all(terms[k]["license"]["name"] == "MIT" and terms[k]["license"]["sharing"] == "free" for k in share)
    snapshots = json.loads((args.cellphonedb/"CAPTURE.json").read_text())
    assert snapshots["resource_filter"] == "CellPhoneDB" and snapshots["license_request"] == "commercial"
    dest = BASE+"p010-cellphonedb-"+snapshots["original_network"]["sha256"][:12]+"/"
    metadata_url = "https://api.github.com/repos/ventolab/CellphoneDB/commits/master"
    revision = json.load(urllib.request.urlopen(metadata_url,timeout=30))["sha"]
    notice_url = "https://raw.githubusercontent.com/ventolab/CellphoneDB/"+revision+"/LICENSE"
    notice = args.out/"CellPhoneDB-LICENSE.txt"
    notice.write_bytes(urllib.request.urlopen(notice_url,timeout=30).read())
    assert b"MIT License" in notice.read_bytes()
    for path,link,license_text in ((notice,notice_url,"MIT notice for CellPhoneDB"),
                                   (args.resource_terms,"https://omnipathdb.org/resources?format=json","Original per-source terms supplied by OmniPath")):
        row = {"name":path.name,"source":link,"license":license_text,"bytes":path.stat().st_size,"sha256":hexdigest(path)}
        files.append(mirror_original(path,path.name,row,dest))
    for key,meta in snapshots["providers"].items():
        path = args.cellphonedb/(key+".tsv")
        assert hexdigest(path) == meta["sha256"] and path.stat().st_size == meta["bytes"]
        row = {"name":path.name,"source":"https://omnipathdb.org/","bytes":meta["bytes"],"sha256":meta["sha256"],
               "license":"MIT per OmniPath for both contributing resource names. Restore the accompanying copyright/permission notice.",
               "resources":sorted(share),"provider":key,"capture_parameters":snapshots["effective_parameters"]}
        files.append(mirror_original(path,path.name,row,dest))
    all_sources = attribution_sources(args.academic)
    unknown = all_sources-set(terms)
    assert not unknown
    flags = {}
    for name in sorted(all_sources):
        label = terms[name]["license"]["sharing"]
        flags[label] = flags.get(label,0)+1
    doc = {"status":"PASS","files":files,"academic_capture_source_sharing":flags,
           "academic_capture_retention":"The unrestricted eligible academic capture includes share-alike and no-derivatives sources. The complete frozen tables are retained in the private study directory. Use p010_capture.py for a new authorized live snapshot.",
           "terms":"https://omnipathdb.org/info","notices":"Retain the OmniPath provenance columns and accompanying original licenses and notices."}
    (args.out/"P010-REFERENCES.json").write_text(json.dumps(doc,indent=2)+"\n")


if __name__ == "__main__":
    main()
