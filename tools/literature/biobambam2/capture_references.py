"""Archive and fully verify the P056 ENA headers and reusable mouse reference."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest()


def readback(uri):
    h=hashlib.sha256()
    count=0
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as proc:
        while chunk:=proc.stdout.read(2**20):
            h.update(chunk)
            count+=len(chunk)
        if proc.wait():raise RuntimeError("Exact-generation readback failed: "+uri)
    return count,h.hexdigest()


def describe(uri):
    r=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=json"],capture_output=True,text=True)
    if r.returncode:
        if "not found" in r.stderr.lower() or "404" in r.stderr or "matched no objects" in r.stderr.lower():
            return None
        raise RuntimeError(r.stderr[-700:])
    return json.loads(r.stdout)


def pin(path,uri):
    local=(path.stat().st_size,digest(path))
    info=describe(uri)
    if info is None:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
        info=describe(uri)
        if info is None:raise RuntimeError("Upload did not create the intended object")
    gen=str(info["generation"])
    if int(info["size"])!=local[0] or readback(uri+"#"+gen)!=local:
        raise RuntimeError("Existing reference content differs: "+uri)
    return {"file":path.name,"uri":uri,"generation":gen,"bytes":local[0],"sha256":local[1],
            "crc32c":info.get("crc32c_hash",info.get("crc32c")),"complete_generation_readback":True,
            "restore":"gcloud storage cp '"+uri+"#"+gen+"' '"+path.name+"'"}

def pack_headers(root):
    census=json.loads((root/"census.json").read_bytes())
    records=json.loads((root/"run-headers.json").read_bytes())
    if census["runs"]!=len(records):raise ValueError("Incomplete census")
    names=["ena-runs.json","run-headers.json","census.json"]
    for r in records:
        prefix="headers/"+r["run"]
        raw=root/(prefix+".cram-header")
        sam=root/(prefix+".sam")
        if digest(raw)!=r["cram_header_sha256"] or digest(sam)!=r["sam_header_sha256"]:
            raise ValueError("Changed header "+r["run"])
        with raw.open("rb") as f:
            replay=subprocess.run(["samtools","view","-H","--no-PG","-"],stdin=f,capture_output=True,check=True)
        if replay.stdout!=sam.read_bytes():raise ValueError("Original CRAM header decodes differently: "+r["run"])
        names.extend([prefix+".cram-header",prefix+".sam"])
    bundle=root/"PRJEB26559-headers.zip"
    if not bundle.exists():
        tmp=bundle.with_suffix(".tmp")
        with zipfile.ZipFile(tmp,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for n in sorted(names):
                i=zipfile.ZipInfo(n,(1980,1,1,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED
                z.writestr(i,(root/n).read_bytes(),compresslevel=6)
        tmp.replace(bundle)
    with zipfile.ZipFile(bundle) as z:
        if sorted(z.namelist())!=sorted(names) or z.testzip() is not None:raise ValueError("Incomplete header bundle")
        for n in names:
            if z.read(n)!=(root/n).read_bytes():raise ValueError(n)
    return bundle,len(names)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["headers","genome","source"])
    parser.add_argument("folder",type=Path)
    parser.add_argument("--prefix",required=True)
    args=parser.parse_args()
    if not args.prefix.startswith("gs://"):parser.error("Provide a GCS reference prefix")
    root=args.folder
    if args.mode=="headers":
        archive,n=pack_headers(root)
        files=[archive]
        scope={"source":"ENA PRJEB26559","members_verified":n,"restore_contents":"Unzip PRJEB26559-headers.zip; the headers directory contains exact first CRAM containers and decoded SAM headers."}
    elif args.mode=="source":
        file=root/"Mus_musculus.GRCm38.68.dna.toplevel.fa.gz"
        if file.stat().st_size!=805986671 or subprocess.check_output(["sum",file],text=True).split()[:2]!=["63430","787097"]:
            raise ValueError("Release-68 source checksum failed")
        files=[file]
        scope={"source":"https://ftp.ensembl.org/pub/release-68/fasta/mus_musculus/dna/"+file.name}
    else:
        genome=json.loads((root/"genome.json").read_bytes())
        if genome["status"]!="PASS":raise ValueError("Complete and verify the original genome index first")
        files=[]
        for row in genome["files"]:
            file=root/row["name"]
            if file.stat().st_size!=row["bytes"] or digest(file)!=row["sha256"]:raise ValueError("Changed local file: "+str(file))
            if file.suffix != ".fa":files.append(file)
        scope={"source":genome["source"],"alignment_program":genome["bwa"],"genome_receipt":genome,
               "restore_contents":"Use gzip -dk on the restored toplevel.fa.gz file. Use genome as the BWA index prefix. Verify the uncompressed FASTA and all components against genome_receipt."}
    result={"status":"PASS","references":[pin(file,args.prefix.rstrip("/")+"/"+file.name) for file in files],**scope}
    destination=root/(args.mode+"-references.json")
    temp=destination.with_suffix(".tmp");temp.write_text(json.dumps(result,indent=2)+"\n");temp.replace(destination)
    print(destination)


if __name__=="__main__":
    main()
