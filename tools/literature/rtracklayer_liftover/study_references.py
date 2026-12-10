"""Register or fully verify generation-addressed public P201 reference inputs."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

BASE="gs://fhs-data/joehanes/omicsmatic/references/"
EBI="https://ftp.ebi.ac.uk/pub/databases/blueprint/blueprint_Epivar/qtl_as/QTL_RESULTS/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/"
GIT="https://gitlab.svi.edu.au/api/v4/projects/388/repository/files/scripts%2Fanalysis_code%2FsQTL_mapping%2FmashR_sharing.R/raw?ref=035c9cf8c55bca4aa09152ff713eb2a54125b7df"
OLD=[
 ("hg19ToHg38.over.chain.gz","https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz","rtracklayer/5c0598e500ceb5a7/hg19ToHg38.over.chain.gz","1796332739452745","5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d"),
 ("raw/mmc2.zip",PMC+"mmc2.zip","dexseq/P201/mmc2.zip","1796673787682964","2bb0b719299b77e864a0589e0065d5191968c6a7cc2f626a2611326a784ce565"),
 ("raw/P201.pdf",PMC+"PMC11568790.1.pdf","suppa2/P201/PMC11568790.1.pdf","1796682101981843","6064e54c1fde3c4c02e0f47a9ac5ac5f09d4dc2cc98bb0e7bc31cdf8b6fd7ea3"),
 ("raw/Homo_sapiens.GRCh38.110.gtf.gz","https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz","suppa2/P201/Homo_sapiens.GRCh38.110.gtf.gz","1796682029846231","5d3c363835bda4cf8ba025f728b190f69d454e894514bb3c81123efdb15ef1b9")]
BROAD="gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
for suffix,gen,checksum in [("","1575676516681666","93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564"),(".fai","1575676516578189","edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b")]:
    OLD.append(("raw/GRCh38.fa"+suffix,BROAD+suffix,BROAD+suffix,gen,checksum))
NEW=[("raw/"+c+"_psi_peer_10_all_summary.txt.gz",EBI+c+"_psi_peer_10_all_summary.txt.gz") for c in ("mono","neut","tcel")]
NEW += [("raw/README.QTL",EBI+"README.QTL"),("mashR_sharing.R",GIT)]

def digest(stream):
    h=hashlib.sha256()
    size=0
    for b in iter(lambda:stream.read(4<<20),b""):
        h.update(b)
        size+=len(b)
    return size,h.hexdigest()

def verify(uri,size,sha):
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as p:
        found=digest(p.stdout)
        p.stdout.close()
        if p.wait() or found!=(size,sha):
            raise ValueError("Readback failed for "+uri)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",type=Path,required=True)
    ap.add_argument("--manifest",type=Path,required=True)
    ap.add_argument("--register",action="store_true")
    a=ap.parse_args()
    if not a.register:
        for r in json.loads(a.manifest.read_text())["objects"]:
            verify(r["uri"]+"#"+r["generation"],r["bytes"],r["sha256"])
        return
    records=[]
    for path,source,key,gen,expected in OLD+[(p,s,None,None,None) for p,s in NEW]:
        local=a.stage/path
        with local.open("rb") as f:
            size,sha=digest(f)
        if expected and expected!=sha:
            raise ValueError("Input differs from prior source: "+path)
        uri=key if key and key.startswith("gs://") else BASE+(key or "rtracklayer-liftover/P201/"+sha[:16]+"/"+local.name)
        if gen is None:
            desc=["gcloud","storage","objects","describe",uri,"--format=value(generation)"]
            reply=subprocess.run(desc,capture_output=True,text=True)
            if reply.returncode:
                subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),uri],check=True)
                gen=subprocess.check_output(desc,text=True).strip()
            else:
                gen=reply.stdout.strip()
        if not gen or not gen.isdecimal():
            raise ValueError("Missing exact GCS generation")
        verify(uri+"#"+gen,size,sha)
        records.append({"path":path,"source":source,"uri":uri,"generation":gen,"bytes":size,"sha256":sha,"full_generation_readback":True,"restore":["gcloud","storage","cp",uri+"#"+gen,path]})
    record={"status":"PASS","objects":records,
            "figshare_members":[{"table":"S4","doi":"10.26188/25770246.v1","URL":"https://ndownloader.figshare.com/files/46170585","file":"TableS4_INDO_sQTL_perm_GRCh38_allchrs_full.tsv","bytes":46339921,"md5":"574050333eb1a2ccdb5ddbe14e48927a","sha256":"a61cdbbf6f549523295991fb80e372be1425f54b9fafa2b5f5da4bff03a50929"},
                                {"table":"S5","doi":"10.26188/25770249.v1","URL":"https://ndownloader.figshare.com/files/46170258","file":"TableS5_INDO_sQTL_nominal_GRC38_allchrs.tsv","bytes":489776912,"md5":"4e7bba57882587a6095ec6e274e5c152","sha256":"87e553545b398bd848499fa2cc47867afa9e67f8013494e5e5532ba7bcb4d88c"}],
            "restore_note":"Create raw/ and run each restore command relative to the study directory. Extract the S4 and S5 files under Supplementary_Tables_and_Files/Supplementary_Tables/ in raw/mmc2.zip to raw/S4.tsv and raw/S5.tsv. Their bytes match the independently acquired Figshare deposits. Figshare specifies CC BY-NC-SA 4.0."}
    a.manifest.write_text(json.dumps(record,indent=2)+"\n")

if __name__=="__main__":
    main()
