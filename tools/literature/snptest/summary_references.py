"""Archive or restore the exact public lead-row subset used for P107."""
import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

from summary_sources import MD5

URI = "gs://fhs-data/joehanes/omicsmatic/references/snptest/P107/gwas-catalog-v1/published-lead-rows.zip"
NAMES = sorted(["sources.json","gwas-study-inventory.json"] +
               [a+ext for a in MD5 for ext in (".leads.tsv",".yaml")])


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_members(files):
    if sorted(files)!=NAMES:
        raise ValueError("Expected six original lead tables, six metadata files, release records and catalog metadata")
    manifest=json.loads(files["sources.json"])
    if manifest["paper"]!="P107" or {r["accession"] for r in manifest["datasets"]}!=set(MD5):
        raise ValueError("Incomplete or incorrect release")
    if set(json.loads(files["gwas-study-inventory.json"])["studies"])!=set(MD5):
        raise ValueError("Incomplete GWAS Catalog metadata")
    for r in manifest["datasets"]:
        a=r["accession"]
        if r["source_md5"]!=MD5[a] or len(r["source_sha256"])!=64:
            raise ValueError(f"Wrong release for {a}")
        for ext,field in ((".leads.tsv","subset_sha256"),(".yaml","metadata_sha256")):
            if digest(files[a+ext])!=r[field]:
                raise ValueError(f"Invalid reference member {a}{ext}")
    return manifest


def archive(sources, api, scratch):
    files={name:(api if name=="gwas-study-inventory.json" else sources/name).read_bytes() for name in NAMES}
    manifest=verify_members(files)
    payload=io.BytesIO()
    with zipfile.ZipFile(payload,"w") as out:
        for name in NAMES:
            member=zipfile.ZipInfo(name,date_time=(1980,1,1,0,0,0))
            member.external_attr=0o600<<16
            out.writestr(member,files[name])
    data=payload.getvalue()
    path=scratch/"published-lead-rows.zip"
    if path.exists() and path.read_bytes()!=data:
        raise ValueError("A different reference bundle is present")
    path.write_bytes(data)
    put=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),URI],capture_output=True)
    if put.returncode and not any(tag in put.stderr.lower() for tag in (b"412",b"precondition",b"conditionnotmet")):
        raise RuntimeError(put.stderr.decode(errors="replace")[:400])
    metadata=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",URI,"--format=json"]))
    version=str(metadata["generation"])
    saved=subprocess.check_output(["gcloud","storage","cat",f"{URI}#{version}"])
    if saved!=data or int(metadata["size"])!=len(data):
        raise ValueError("Existing generation has different content")
    return {"paper":"P107","uri":URI,"generation":version,"bytes":len(data),"sha256":digest(data),
            "crc32c":metadata.get("crc32c_hash",metadata.get("crc32c")),"full_generation_readback":True,
            "members":{name:{"bytes":len(files[name]),"sha256":digest(files[name])} for name in NAMES},
            "full_streamed_sources":manifest["datasets"],"article_xml_sha256":manifest["article_xml_sha256"],
            "restore":["gcloud","storage","cp",f"{URI}#{version}","published-lead-rows.zip"]}


def restore(manifest,dest):
    if manifest["uri"]!=URI:
        raise ValueError("Unexpected reference URI")
    data=subprocess.check_output(["gcloud","storage","cat",URI+"#"+str(manifest["generation"])])
    if len(data)!=manifest["bytes"] or digest(data)!=manifest["sha256"]:
        raise ValueError("Restored bundle differs from published record")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        if sorted(z.namelist())!=NAMES:
            raise ValueError("Unexpected archive members")
        files={name:z.read(name) for name in NAMES}
    verify_members(files)
    for name,content in files.items():
        evidence=manifest["members"][name]
        if evidence["bytes"]!=len(content) or evidence["sha256"]!=digest(content):
            raise ValueError(f"Reference mismatch for {name}")
    dest.mkdir()
    for name,content in files.items():
        (dest/name).write_bytes(content)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    actions=p.add_subparsers(dest="action",required=True)
    freeze=actions.add_parser("archive")
    freeze.add_argument("--sources",type=Path,required=True)
    freeze.add_argument("--catalog-metadata",type=Path,required=True)
    freeze.add_argument("--scratch",type=Path,required=True)
    load=actions.add_parser("restore")
    load.add_argument("--manifest",type=Path,required=True)
    load.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.action=="archive":
        print(json.dumps(archive(args.sources,args.catalog_metadata,args.scratch),indent=2))
    else:
        restore(json.loads(args.manifest.read_bytes()),args.out)


if __name__=="__main__":
    main()
