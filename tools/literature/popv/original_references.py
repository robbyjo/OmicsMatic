"""Preserve and fully re-read reusable public mouse assay, annotations, ontology and software."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def save(p, obj):
    p.write_text(json.dumps(obj,indent=2)+"\n")

def publish(item):
    p, source = item
    uri="gs://fhs-data/joehanes/omicsmatic/references/popv/0.2.2/"+p.name
    probe=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True)
    if probe.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
    m=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    key=uri+"#"+str(m["generation"])
    with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as child:
        digest=hashlib.file_digest(child.stdout,"sha256").hexdigest()
        assert child.wait()==0 and digest==sha(p)
    assert p.stat().st_size==int(m["size"])
    return dict(source=source,object=uri,generation=str(m["generation"]),bytes=int(m["size"]),sha256=digest,
        crc32c=m.get("crc32c_hash") or m.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",key,p.name])

def main(d):
    git="https://raw.githubusercontent.com/YosefLab/PopV/47b42f52e303d97e9bf16ba19787851cf44e1dc5/ontology/"
    env="https://raw.githubusercontent.com/YosefLab/popv-reproducibility/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/reproducibility.yml"
    install=Path.home()/".local/opt/omicsmatic/popv/0.2.2"
    meta=json.load(urllib.request.urlopen("https://pypi.org/pypi/popv/0.2.2/json"))
    assets=[(d/"reproducibility.yml",env),(d/"GSE60361_C1-3005-Expression.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60361/suppl/GSE60361_C1-3005-Expression.txt.gz"),
        (d/"coldata.rds","https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/scRNAseq/zeisel-brain/2.0.0/coldata.rds")]
    for s in meta["urls"]:
        p=d/s["filename"]
        if not p.exists():urllib.request.urlretrieve(s["url"],p)
        assert sha(p)==s["digests"]["sha256"]
        assets.append((p,s["url"]))
    assets.extend((install/"ontology"/n,git+n) for n in ("cl.obo","cl.ontology","cl.ontology.nlp.emb"))
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        records=list(pool.map(publish,assets))
    save(d/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=records,scope="Public software, paper environment, ontology and mouse atlas reference counts and annotation."))
if __name__=="__main__":main(Path(sys.argv[1]))
