"""Archive only reusable public genomic annotations and verify every member at an immutable GCS generation."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
from study_prepare import digest,P

URI="gs://fhs-data/joehanes/omicsmatic/references/ataqv/p187-well1-v1/annotations.zip"


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args()
    raw=a.root/"public";ann=a.root/"annotations";archive=a.root/"annotations.zip"
    paths=[raw/P,raw/"gencode.v32.annotation.gtf.gz",*sorted(ann.glob("*.bed"))]
    assert len(paths)==10
    members={}
    with zipfile.ZipFile(archive,"x") as z:
        for f in paths:
            n=f.relative_to(a.root).as_posix();b=f.read_bytes();h=hashlib.sha256(b).hexdigest()
            info=zipfile.ZipInfo(n,date_time=(1980,1,1,0,0,0));info.create_system=3;info.external_attr=0o100644<<16
            z.writestr(info,b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=5);members[n]={"bytes":len(b),"sha256":h}
    cli=["gcloud","storage"]
    subprocess.run(cli+["cp","--no-clobber",archive,URI],check=True)
    meta=json.loads(subprocess.check_output(cli+["objects","describe",URI,"--format=json"]))
    pin=URI+"#"+str(meta["generation"]);data=subprocess.check_output(cli+["cat",pin])
    assert hashlib.sha256(data).hexdigest()==digest(archive) and int(meta["size"])==len(data)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert set(z.namelist())==set(members)
        for n in members:assert z.read(n)==(a.root/n).read_bytes()
    whole={}
    for f in sorted((a.root/"ref").glob("*.receipt.json")):
        d=json.loads(f.read_text());key=f.name.split(".")[1];assert digest(a.root/"ref"/("GRCh38."+key))==d["sha256"];whole[key]=d
    assert len(whole)==6
    rpt={"status":"PASS","exact_object":pin,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"crc32c":meta["crc32c_hash"],
         "members":members,"complete_generation_readback":True,"whole_genome_bwa_reference":whole,
         "whole_genome_reference_source":"Provider's public GCS generations; all six were downloaded from their exact generation and checked against provider MD5 plus computed SHA256.",
         "curated_annotation_sources":json.loads((a.root/"annotation-sources.json").read_text()),"public_measurement_sources":{
           "GEO":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875","SRA":"https://www.ncbi.nlm.nih.gov/sra/SRR33538858",
           "bounded_fastq_pair":json.loads((a.root/"fastq/READ-PREFIX.json").read_text()),
           "technical_spots_source":"https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR33538858/SRR33538858",
           "technical_spots_sha256":digest(a.root/"sratools/spots.private.tsv.gz"),
           "seurat_object_sha256":json.loads((a.root/"rds/source.json").read_text())["sha256"]},
         "restore":["gcloud","storage","cp",pin,"annotations.zip"],"unpack":["python3","-m","zipfile","-e","annotations.zip","."],
         "scope":"Only original public peak coordinates, GENCODE feature annotations and derived BED masks are in the archive. Participant alignments, barcode mappings and person-level QC are not distributed in this bundle."}
    (a.root/"STUDY-REFERENCES.json").write_text(json.dumps(rpt,indent=2)+"\n")


if __name__=="__main__":main()
