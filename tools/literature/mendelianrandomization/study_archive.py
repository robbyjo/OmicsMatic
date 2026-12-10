"""Preserve exact P135 public reference bytes and verify full GCS generation readback."""
import argparse
import hashlib
import json
import subprocess
import zipfile
from pathlib import Path

URI="gs://fhs-data/joehanes/omicsmatic/references/mendelianrandomization/p135-bmd-v1/fracture-inputs.zip"
WB="https://pmc-oa-opendata.s3.amazonaws.com/PMC10632131.1/41588_2023_1527_MOESM3_ESM.xlsx"
MEMBERS={
    "fracture.xlsx":"2870dc5668869ce6f42ea7a511e29ba8bd8c559b4273baa8795674e33231498f",
    "fracture-lookup.tsv":"dacc0fbc95188ce66b9566ac1cac5e113ff5bc9cc47258b76944a7f74a2efd8c",
    "forearm-significant.tsv":"b1d9b8a397b2741a3646f5d3c5f613f0765499e407ea56c05b8423d47ab67a25",
}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",type=Path)
    args=parser.parse_args()
    root=args.stage
    zip_path=root/"fracture-inputs.zip"
    members={}
    with zipfile.ZipFile(zip_path,"x") as z:
        for name,expected in sorted(MEMBERS.items()):
            data=(root/name).read_bytes()
            if hashlib.sha256(data).hexdigest()!=expected:
                raise ValueError(f"Source mismatch for {name}")
            meta={"url":WB} if name=="fracture.xlsx" else json.loads((root/Path(name).with_suffix(".json")).read_text())
            members[name]={"input":meta,"bytes":len(data),"sha256":expected}
            item=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
            item.create_system=3
            item.external_attr=0o100644<<16
            z.writestr(item,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    g=["gcloud","storage"]
    subprocess.run(g+["cp","--no-clobber",str(zip_path),URI],check=True)
    obj=json.loads(subprocess.check_output(g+["objects","describe",URI,"--format=json"]))
    exact=URI+"#"+str(obj["generation"])
    raw=subprocess.check_output(g+["cat",exact])
    if raw!=zip_path.read_bytes() or int(obj["size"])!=len(raw):
        raise ValueError("Complete generation readback differs")
    record={"status":"PASS","scope":"Published workbook and compact reusable aggregate GWAS inputs",
        "generation":str(obj["generation"]),"object":exact,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),
        "crc32c":obj["crc32c_hash"],"complete_exact_generation_readback":True,"members":members,
        "restore":["gcloud","storage","cp",exact,zip_path.name],
        "unpack":["python3","-m","zipfile","-e",zip_path.name,"restored"]}
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
