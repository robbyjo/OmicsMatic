"""Archive the seven measured public chromosome maps with provenance and read back the complete GCS generation."""
import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

URI="gs://fhs-data/joehanes/omicsmatic/references/peakachu/p003-chromosome-maps-v1/public-maps.zip"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    args=p.parse_args()
    stage=args.stage
    sources=[*sorted((stage/"maps").glob("*/map.json")),*sorted((stage/"plac-train-input").glob("*/map.json"))]
    assert len(sources)==7
    bundle=stage/"public-maps.zip"
    members={}
    with zipfile.ZipFile(bundle,"x") as f:
        for source in sources:
            meta=json.loads(source.read_text())
            for path in [source,source.with_name("chr.cool")]:
                data=path.read_bytes()
                name=path.relative_to(stage).as_posix()
                if path.suffix==".cool":
                    assert sha(data)==meta["projection_sha256"]
                members[name]={"bytes":len(data),"sha256":sha(data),"source":meta["url"],"portal_accession":meta["accession"]}
                info=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
                info.create_system=3
                info.external_attr=0o100644<<16
                f.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    cli=["gcloud","storage"]
    subprocess.run(cli+["cp","--no-clobber",str(bundle),URI],check=True)
    record=json.loads(subprocess.check_output(cli+["objects","describe",URI,"--format=json"]))
    exact=URI+"#"+str(record["generation"])
    checked=subprocess.check_output(cli+["cat",exact])
    if checked!=bundle.read_bytes() or int(record["size"])!=len(checked):
        raise ValueError("Incomplete generation readback")
    with zipfile.ZipFile(io.BytesIO(checked)) as z:
        assert set(z.namelist())==set(members)
        for k,v in members.items(): assert sha(z.read(k))==v["sha256"]
    result={"status":"PASS","scope":"Complete public cis chromosomes from 4DN processed Cooler maps; original sparse counts and available genome-wide weights.",
            "object":exact,"generation":str(record["generation"]),"bytes":len(checked),"sha256":sha(checked),
            "crc32c":record["crc32c_hash"],"complete_exact_generation_readback":True,"members":members,
            "restore":["gcloud","storage","cp",exact,bundle.name],"unpack":["python3","-m","zipfile","-e",bundle.name,"restored"],
            "other_sources":"See ../maps/STUDY-REFERENCES.json for the existing exact-generation label BEDPEs.",
            "public_projection_receipts":"The seven archived map.json files record all HTTP byte ranges and their SHA-256, portal release MD5/size, S3 ETag, depth QC, aggregate counts and verified numeric column hashes."}
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
