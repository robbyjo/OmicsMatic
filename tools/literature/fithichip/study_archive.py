"""Publish only reusable P013 contact and peak inputs and reread their exact GCS generation."""
import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

URI="gs://fhs-data/joehanes/omicsmatic/references/fithichip/p013-nanog-8mb-v1/panel.zip"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args()
    names=[f"{c}/{n}" for c in ["MEF","mESC"] for n in ["source.mcool","contacts.tsv.gz","chrom.sizes","map.json"]]
    names+=["peaks/"+n for n in ["peaks.json","OSKM48hrOCT4_peaks.broadPeak","OSKM48hrSOX2_peaks.broadPeak",
                                "OSKM48hrKLF4_peaks.broadPeak","OSKM48hrallOSKM_merge.broadPeak"]]
    sha=lambda b:hashlib.sha256(b).hexdigest()
    entries={}
    with zipfile.ZipFile(a.archive,"x") as z:
        for n in sorted(names):
            b=(a.panel/n).read_bytes()
            i=zipfile.ZipInfo(n,(1980,1,1,0,0,0));i.create_system=3;i.external_attr=0o100644<<16
            z.writestr(i,b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
            entries[n]={"bytes":len(b),"sha256":sha(b)}
    cli=["gcloud","storage"]
    subprocess.run(cli+["cp","--no-clobber",str(a.archive),URI],check=True)
    d=json.loads(subprocess.check_output(cli+["objects","describe",URI,"--format=json"]))
    pin=URI+"#"+str(d["generation"])
    b=subprocess.check_output(cli+["cat",pin])
    assert b==a.archive.read_bytes() and len(b)==int(d["size"])
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert set(z.namelist())==set(entries)
        for n,r in entries.items(): assert sha(z.read(n))==r["sha256"]
    r={"status":"PASS","source_study":"https://doi.org/10.1038/s41586-024-08333-9",
       "contact_source":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201852",
       "peak_source":"https://git.ecdf.ed.ac.uk/soufi_lab/motif_nucleosome_arrays/-/tree/d92ddfe98a2a8c8b1adf55956ef4d4d85349614b",
       "scope":"Observed 1-kb mm9 chr6 118500000-126500000 cis squares from the MEF and mESC releases, with original TF-peak subsets. The archive also carries separate checksums of every HTTP contact-source range.",
       "exact_object":pin,"bytes":len(b),"crc32c":d["crc32c_hash"],"sha256":sha(b),"members":entries,
       "full_generation_readback":True,"restore":["gcloud","storage","cp",pin,"panel.zip"],"unpack":["python3","-m","zipfile","-e","panel.zip","panel"]}
    a.receipt.write_text(json.dumps(r,indent=2)+"\n")


if __name__=="__main__": main()
