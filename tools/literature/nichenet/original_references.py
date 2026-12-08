"""Verify the GPL release archive and the CC BY 4.0 human model priors on exact GCS generations."""
import concurrent.futures,hashlib,json,subprocess,sys
from pathlib import Path
from original_install import PIN,SOURCE,digest,get,save

def main(root):
    rec=json.loads(get("https://zenodo.org/api/records/7074291"));assert rec["metadata"]["license"]["id"]=="cc-by-4.0"
    models={"ligand_target_matrix_nsga2r_final.rds","weighted_networks_nsga2r_final.rds","lr_network_human_21122021.rds"}
    public=[(root/"nichenetr-v2.2.0-official.tar.gz",SOURCE,"GPL-3",None)]
    assert digest(public[0][0])=="1889b076e08f59290ea2d6263e835ca2026b4245ed383e8834390858f3604251"
    for f in rec["files"]:
        name=f["key"]
        if name not in models:continue
        p=root/"refs"/name;url="https://zenodo.org/records/7074291/files/"+name+"?download=1"
        if not p.exists():p.write_bytes(get(url))
        with p.open("rb") as b:assert "md5:"+hashlib.file_digest(b,"md5").hexdigest()==f["checksum"]
        assert p.stat().st_size==f["size"]
        public.append((p,url,"CC-BY-4.0",f["checksum"]))
    assert len(public)==4
    def keep(item):
        p,url,license,md5=item;g="gs://fhs-data/joehanes/omicsmatic/references/nichenet/original-2.2.0/"+p.name
        probe=["gcloud","storage","objects","describe",g]
        if subprocess.run(probe+["--format=value(generation)"],capture_output=True).returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",p,g],check=True)
        meta=json.loads(subprocess.check_output(probe+["--format=json"]));key=g+"#"+str(meta["generation"])
        with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as proc:
            sha=hashlib.file_digest(proc.stdout,"sha256").hexdigest();assert proc.wait()==0 and sha==digest(p)
        assert int(meta["size"])==p.stat().st_size
        return dict(source=url,license=license,uri=g,generation=str(meta["generation"]),crc32c=meta.get("crc32c_hash") or meta["crc32c"],
            bytes=p.stat().st_size,sha256=sha,publisher_md5=md5,fully_reread=True,restore=["gcloud","storage","cp",key,p.name])
    with concurrent.futures.ThreadPoolExecutor(2) as pool:items=list(pool.map(keep,public))
    save(root/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=items))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
