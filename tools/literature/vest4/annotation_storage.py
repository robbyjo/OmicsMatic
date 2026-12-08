"""Retain the original academic chromosome reference and the measured study readouts separately."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile


def digest(f):
    return hashlib.file_digest(f,"sha256").hexdigest()


def sha(path):
    with path.open("rb") as f:return digest(f)


def reference(root):
    names=["dbNSFP4.7a-chr11-measured.tsv.gz","dbNSFP4.7a.readme.txt","REFERENCE-SLICE.json"]
    payload=root/"dbNSFP4.7a-chr11-vest4-reference.tar"
    with tarfile.open(payload,"w") as out:
        for name in names:
            p=root/name;info=out.gettarinfo(str(p),name)
            info.uid=info.gid=info.mtime=0;info.uname=info.gname="";info.mode=0o644
            with p.open("rb") as f:out.addfile(info,f)
    hashes={n:sha(root/n) for n in names}
    with tarfile.open(payload) as tf:
        assert {m.name:digest(tf.extractfile(m)) for m in tf.getmembers()}==hashes
    uri="gs://fhs-data/joehanes/omicsmatic/references/vest4/dbNSFP-4.7a/"+payload.name
    command=["gcloud","storage","objects","describe",uri,"--format=json"]
    proc=subprocess.run(command,capture_output=True)
    if proc.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(payload),uri],check=True)
    info=json.loads(subprocess.check_output(command));generation=str(info["generation"]);pinned=uri+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as p:
        restored=digest(p.stdout);assert p.wait()==0 and restored==sha(payload)
    assert int(info["size"])==payload.stat().st_size
    return dict(status="PASS",uri=uri,generation=generation,bytes=payload.stat().st_size,sha256=restored,
                crc32c=info.get("crc32c_hash") or info["crc32c"],full_generation_readback=True,members=hashes,
                reference_release="March 3, 2024 dbNSFP 4.7a, original GENCODE 29 / Ensembl 94 GRCh38 coordinates",
                restore=["gcloud","storage","cp",pinned,payload.name])


def retain(root,profiles,conflicts):
    names=["P174-S5.tsv","P103-query.tsv","conflicts-chr11.tsv.gz","conflicts-chr19.tsv.gz","P103-CONFLICTS-DIRECT.json",
           "conflicts-grch38-11.tsv","conflicts-grch38-19.tsv","coords.tsv","all-queries.tsv","GRCh37-selected.tsv","GRCh38-selected.tsv"]
    paths=[root/name for name in names]
    paths.extend(sorted(p for p in (root/profiles).glob("*/*.tsv") if p.name in {"annotations.tsv","transcripts.tsv"} and p.parent.name not in {"secondary-index","zero-based"}))
    paths.extend(sorted(p for p in (root/conflicts).glob("observed-*/*.tsv") if p.name in {"annotations.tsv","transcripts.tsv"}))
    def member(p):
        parts=p.relative_to(root).parts
        replacement={profiles:"qualified",conflicts:"P103-qualified"}.get(parts[0],parts[0])
        return "/".join((replacement,*parts[1:]))
    inventory={member(p):sha(p) for p in paths}
    key=hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest()
    target=Path.home()/".local/share/omicsmatic/vest4/annotation";target.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=target/("two-study-annotations-"+key[:16]+".tar.gz")
    if not archive.exists():
        with tarfile.open(archive,"x:gz") as tf:
            for p in paths:tf.add(p,member(p),recursive=False)
        archive.chmod(0o600)
    with tarfile.open(archive) as tf:
        assert {m.name:digest(tf.extractfile(m)) for m in tf.getmembers()}==inventory
    return dict(status="PASS",full_member_sha256_readback=True,files=len(paths),logical_bytes=sum(p.stat().st_size for p in paths),
                private_archive=archive.name,archive_bytes=archive.stat().st_size,archive_sha256=sha(archive),
                scope="Two published studies' annotation input, raw source checks and measured transcript-score tables; constrained original P103 numerical subsets remain on the private authorized host.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["reference","retain"]);p.add_argument("root",type=Path);p.add_argument("--profiles",default="qualified");p.add_argument("--conflicts",default="P103-qualified");a=p.parse_args()
    result=reference(a.root) if a.mode=="reference" else retain(a.root,a.profiles,a.conflicts)
    name="ANNOTATION-REFERENCES.json" if a.mode=="reference" else "ANNOTATION-RETENTION.json"
    (a.root/name).write_text(json.dumps(result,indent=2)+"\n")
