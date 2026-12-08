"""Retain the source reference in the academic project bucket and measured P174 comparisons privately."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def sha(path):
    with path.open("rb") as stream:
        return digest(stream)


def reference(root):
    data = root / "data"
    source = data / "GRCh38-noAF.tsv"
    rows = source.read_text().splitlines()[1:]
    positions = [int(row.split("\t")[1]) for row in rows]
    assert len(rows) == 5194 and all(row.startswith("11\t") for row in rows)
    fname = "BayesDel_170824_noAF.GRCh38.chr11-" + str(min(positions)) + "-" + str(max(positions)) + ".tsv.gz"
    payload = root / fname
    payload.write_bytes(gzip.compress(source.read_bytes(), mtime=0))
    uri = "gs://fhs-data/joehanes/omicsmatic/references/bayesdel/170824/GRCh38/" + fname
    described = subprocess.run(["gcloud","storage","objects","describe",uri,"--format=json"], capture_output=True)
    if described.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(payload),uri],check=True)
    info = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    pinned = uri+"#"+str(info["generation"])
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        matched = digest(proc.stdout) == sha(payload)
        assert proc.wait() == 0 and matched
    assert int(info["size"]) == payload.stat().st_size
    return dict(status="PASS",url=uri,generation=str(info["generation"]),bytes=payload.stat().st_size,
                sha256=sha(payload),crc32c=info.get("crc32c_hash") or info["crc32c"],
                complete_generation_readback=True,uncompressed_sha256=sha(source),rows=len(rows),
                assembly="GRCh38",model="noAF",chromosome=11,first_position=min(positions),last_position=max(positions),
                source_ranges=json.loads((data/"source-transport.json").read_bytes()),restore=["gcloud","storage","cp",pinned,fname],
                scope="Indexed subset of the original author-provided academic BayesDel GRCh38 noAF score reference; positions inclusive.")


def retention(root):
    data = root/"data"
    files = [data/name for name in ("S5.tsv","GRCh37-noAF.tsv","dbnsfp-study.tsv","queries-37.tsv","queries-38.tsv","ucsc-direct.tsv")]
    files.extend(root/"qualified"/profile/"annotations.tsv" for profile in ("author37","author38","dbnsfp","ucsc"))
    target = Path.home()/".local/share/omicsmatic/bayesdel/annotation"
    target.mkdir(mode=0o700,parents=True,exist_ok=True)
    inventory = {str(path.relative_to(root)):sha(path) for path in files}
    key = hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest()
    archive = target/("P174-"+key[:16]+".tar.gz")
    if not archive.exists():
        with tarfile.open(archive,"x:gz") as out:
            for path in files:
                out.add(path,arcname=str(path.relative_to(root)),recursive=False)
        archive.chmod(0o600)
    with tarfile.open(archive) as restored:
        assert {item.name:digest(restored.extractfile(item)) for item in restored.getmembers()} == inventory
    return dict(status="PASS",scope="P174 published input variants, two released coordinate systems, study score fields, direct UCSC comparisons and four qualified numerical outputs.",
                logical_files=len(files),logical_bytes=sum(p.stat().st_size for p in files),archive_bytes=archive.stat().st_size,
                archive_sha256=sha(archive),full_member_sha256_readback=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=["reference","retention"])
    parser.add_argument("work",type=Path)
    args=parser.parse_args()
    result = reference(args.work) if args.operation=="reference" else retention(args.work)
    name="ANNOTATION-REFERENCES.json" if args.operation=="reference" else "ANNOTATION-RETENTION.json"
    (args.work/name).write_text(json.dumps(result,indent=2)+"\n")
