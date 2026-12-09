"""Register public study references with create-only GCS writes or restore a pinned generation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gwas-sumstats-harmoniser/"
VCF = "ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
ZIP = "hum0197.v31.MS-gwas.v1.zip"
FTP = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
FILES = {
    ZIP: ("study-hum0197-v31/"+ZIP, "https://humandbs.dbcls.jp/files/hum0197/"+ZIP,
          1156348648, "064c1587f28f810ed6ddd71aded2fe0ca07b5d2b87b844f716ffd66c9d9f2ea9"),
    "supplement.xlsx": ("study-hum0197-v31/41588_2026_2741_MOESM3_ESM.xlsx",
                        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553293.1/41588_2026_2741_MOESM3_ESM.xlsx",
                        214164, "090e36d8e639c2846359bdac311e82ff23f033b009ca0df3007f454a6bfb989e"),
    VCF: ("phase3-grch37-v5c/"+VCF, FTP+VCF, 1458224240, None),
    VCF+".tbi": ("phase3-grch37-v5c/"+VCF+".tbi", FTP+VCF+".tbi", None, None),
}


def copy_hash(stream, target=None):
    h = hashlib.sha256()
    length = 0
    while chunk := stream.read(4*1024*1024):
        h.update(chunk)
        length += len(chunk)
        if target is not None:
            target.write(chunk)
    return length,h.hexdigest()


def readback(uri, target=None):
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as p:
        observed = copy_hash(p.stdout, target)
        if p.wait():
            raise RuntimeError("Incomplete GCS readback: "+uri)
        return observed


def register(refs, name):
    prefix, source, size, digest = FILES[name]
    file = refs/name
    with file.open("rb") as inp:
        identity = copy_hash(inp)
    if (size is not None and size!=identity[0]) or (digest is not None and digest!=identity[1]):
        raise ValueError("Original study source identity differs: "+name)
    uri = PREFIX+prefix
    describe = ["gcloud","storage","objects","describe",uri,"--format=json"]
    meta = subprocess.run(describe,capture_output=True)
    if meta.returncode:
        if not any(s in meta.stderr.lower() for s in (b"not found",b"no urls matched",b"404",b"does not exist",b"matched no objects")):
            raise RuntimeError(meta.stderr.decode())
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],check=True)
        meta = subprocess.run(describe,capture_output=True,check=True)
    info = json.loads(meta.stdout)
    generation = str(info["generation"])
    if readback(uri+"#"+generation)!=identity:
        raise ValueError("Cloud bytes differ from source: "+name)
    crc = info.get("crc32c_hash",info.get("crc32c"))
    if not crc or int(info["size"])!=identity[0]:
        raise ValueError("Cloud metadata mismatch: "+name)
    return dict(name=name,source=source,uri=uri,generation=generation,bytes=identity[0],sha256=identity[1],
                gcs_crc32c=crc,gcs_md5=info.get("md5_hash",info.get("md5Hash")),
                complete_generation_readback=True)


def restore(refs, inventory):
    objects = json.loads(inventory.read_bytes())["objects"]
    if set(objects)!=set(FILES):
        raise ValueError("Incomplete or unexpected study reference inventory")
    refs.mkdir(exist_ok=True,parents=True)
    for name,r in objects.items():
        expected = r["bytes"],r["sha256"]
        dest = refs/name
        if dest.exists():
            with dest.open("rb") as f:
                if copy_hash(f)!=expected:
                    raise ValueError("Existing local reference differs: "+name)
            continue
        if r["uri"]!=PREFIX+FILES[name][0] or not str(r["generation"]).isdigit():
            raise ValueError("Invalid reference location or generation")
        temp = refs/(name+".restoring")
        with temp.open("xb") as f:
            actual = readback(r["uri"]+"#"+str(r["generation"]),f)
        if actual!=expected:
            raise ValueError("Restored bytes differ: "+name)
        if dest.exists():
            raise FileExistsError(dest)
        temp.rename(dest)


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--refs",type=Path,required=True)
    command=a.add_mutually_exclusive_group(required=True)
    command.add_argument("--register",nargs="+",choices=list(FILES))
    command.add_argument("--restore",type=Path)
    command.add_argument("--combine",nargs=2,type=Path)
    a.add_argument("--inventory",type=Path)
    args=a.parse_args()
    if args.restore:
        restore(args.refs,args.restore)
    else:
        if not args.inventory:
            a.error("--inventory is required for registration")
        if args.register:
            objects={name:register(args.refs,name) for name in args.register}
        else:
            objects={}
            for p in args.combine:
                for name,r in json.loads(p.read_bytes())["objects"].items():
                    if name in objects:
                        raise ValueError("Duplicate object")
                    objects[name]=r
            if set(objects)!=set(FILES):
                raise ValueError("Missing reference objects")
        with args.inventory.open("x") as f:
            json.dump(dict(assembly="GRCh37/hg19",study_version="hum0197.v31.MS-gwas.v1",
                publication_doi="10.1038/s41588-026-02741-5",objects=objects),f,indent=2,sort_keys=True)
            f.write("\n")
        print("Verified",len(objects),"reference generations.",flush=True)
