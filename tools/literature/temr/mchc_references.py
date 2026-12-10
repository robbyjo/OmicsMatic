"""Archive public GWAS hits and target LD reference inputs with exact-generation readback."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED

URI="gs://fhs-data/joehanes/omicsmatic/references/temr/mchc-hypertension-v1/public-gwas-and-1kg.zip"

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    root=args.stage
    args.out.mkdir()
    names=["bbj-mchc.zip","pan/hits.tsv","pan/source.json","neale-verified/hits.tsv","neale-verified/source.json",
           "hypertension/outcome-hits.tsv","hypertension/source.json","ld/selection.tsv","ld/panel.json",
           "ld/integrated_call_samples_v3.20130502.ALL.panel"]
    groups=["EAS","AFR","AMR","EUR"]
    names += ["ld/"+p+"."+ext for p in groups for ext in ("bed","bim","fam")]
    pdf=json.loads((root/"ld/panel.json").read_bytes())
    sources=json.loads((root/"hypertension/source.json").read_bytes())
    pins={"bbj-mchc.zip":sources["bbj_archive"]["sha256"],"ld/selection.tsv":pdf["selection_sha256"],
          names[9]:pdf["sample_annotation"]["sha256"],"hypertension/outcome-hits.tsv":sources["outcome"]["selected_rows_sha256"]}
    for p in groups:
        for e,h in pdf["reference_populations"][p]["files"].items():pins["ld/"+p+"."+e]=h
    for k in ("pan","neale-verified"):
        pins[k+"/hits.tsv"]=json.loads((root/k/"source.json").read_bytes())["hits_sha256"]
    members={}
    zfile=args.out/"public-gwas-and-1kg.zip"
    with ZipFile(zfile,"x") as z:
        for name in sorted(names):
            f=root/name
            content=f.read_bytes()
            h=hashlib.sha256(content).hexdigest()
            if name in pins and pins[name]!=h:raise ValueError("Reference checksum mismatch: "+name)
            entry=ZipInfo(name);entry.create_system=3;entry.external_attr=0o100644<<16;entry.compress_type=ZIP_DEFLATED
            z.writestr(entry,content,compresslevel=6)
            members[name]={"bytes":len(content),"sha256":h}
    submit=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(zfile),URI],capture_output=True,text=True)
    if submit.returncode and "412" not in submit.stderr:raise RuntimeError(submit.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",URI,"--format=json"]))
    exact=URI+"#"+str(meta["generation"])
    with subprocess.Popen(["gcloud","storage","cat",exact],stdout=subprocess.PIPE) as proc:
        readback=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        if proc.wait()!=0:raise ValueError("Reference readback failed")
    if readback!=digest(zfile) or zfile.stat().st_size!=int(meta["size"]):raise ValueError("Full GCS readback mismatch")
    result={"status":"PASS","scope":"Public aggregate GWAS source rows and public 1000 Genomes reference subsets for the MCHC benchmark",
            "object":exact,"generation":str(meta["generation"]),"bytes":int(meta["size"]),"sha256":readback,"crc32c":meta["crc32c_hash"],
            "complete_exact_generation_readback":True,"source_receipts":["MCHC-PAN-EXPOSURE.json","MCHC-NEALE-EXPOSURE.json","MCHC-RELEASE-COMPARISON.json","MCHC-LD-PANELS.json"],
            "members":members,"restore":["gcloud","storage","cp",exact,zfile.name],"unpack":["python3","-m","zipfile","-e",zfile.name,"restored"]}
    (args.out/"MCHC-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
