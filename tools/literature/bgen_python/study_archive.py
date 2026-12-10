"""Archive public GENCODE intervals, allele counts and their sources. Read back the exact GCS generation."""
import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

URI = "gs://fhs-data/joehanes/omicsmatic/references/bgen-python/p154-1000g-v1/genes-and-sites.zip"
NAMES = ["genes.gtf", "rare-sites.tsv", "source.json"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args()
    sha=lambda b: hashlib.sha256(b).hexdigest()
    members={}
    with zipfile.ZipFile(a.archive,"x") as z:
        for name in NAMES:
            data=(a.source/name).read_bytes()
            m=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
            m.create_system=3
            m.external_attr=0o100644<<16
            z.writestr(m,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
            members[name]={"bytes":len(data),"sha256":sha(data)}
    g=["gcloud","storage"]
    subprocess.run(g+["cp","--no-clobber",str(a.archive),URI],check=True)
    meta=json.loads(subprocess.check_output(g+["objects","describe",URI,"--format=json"]))
    exact=URI+"#"+str(meta["generation"])
    readback=subprocess.check_output(g+["cat",exact])
    if readback!=a.archive.read_bytes():raise ValueError("GCS copy differs from local source")
    with zipfile.ZipFile(io.BytesIO(readback)) as z:
        assert set(NAMES)==set(z.namelist())
        for name,r in members.items():assert sha(z.read(name))==r["sha256"]
    a.receipt.write_text(json.dumps({"scope":"Public panel-level allele counts, GENCODE intervals and original VCF provenance. Private control BGENs, burdens, samples, genotypes and phenotype/covariate companions remain outside this archive.",
      "source_freeze":"GENCODE v38, IGSR 20220422 high-coverage phased 3202-sample release",
      "exact_object":exact,"bytes":len(readback),"sha256":sha(readback),"crc32c":meta["crc32c_hash"],
      "members":members,"complete_generation_and_all_members_reread":True,
      "restore":["gcloud","storage","cp",exact,"genes-and-sites.zip"],"unpack":["python3","-m","zipfile","-e","genes-and-sites.zip","restored"],
      "original_sources":{"paper_software_archive":"../deeprvat/REFERENCES.json","public_association_summaries":"../deeprvat/STUDIES-REFERENCES.json",
      "regeneration":"Use study_inputs.py, the GENCODE release SHA and chromosome-specific VCF/TBI URLs and hashes in source.json. The 8 queried VCF region SHA-256 digests cover all variant and participant fields read from the original public files."}},indent=2)+"\n")


if __name__=="__main__":
    main()
