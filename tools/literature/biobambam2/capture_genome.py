"""Restore and index the Ensembl release 68 mouse genome recorded by the P056 sequencing center."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time
import requests


BASE = "https://ftp.ensembl.org/pub/release-68/fasta/mus_musculus/dna/"
NAME = "Mus_musculus.GRCm38.68.dna.toplevel.fa.gz"
SIZE = 805986671
BLOCK = 8 * 1024 * 1024


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download_part(job):
    root, begin = job
    end = min(begin + BLOCK, SIZE) - 1
    outfile = root / f"chunk-{begin:09d}"
    if outfile.is_file() and outfile.stat().st_size == end-begin+1:
        return outfile
    last = ""
    for attempt in range(5):
        try:
            with requests.get(BASE+NAME, headers={"Range":f"bytes={begin}-{end}", "Accept-Encoding":"identity"},
                              stream=True, timeout=(8,60)) as r:
                if r.status_code!=206 or r.headers.get("Content-Range") != f"bytes {begin}-{end}/{SIZE}":
                    raise ValueError(f"Unexpected partial download for {begin}: {r.status_code}")
                with outfile.with_suffix(".part").open("wb") as handle:
                    for chunk in r.iter_content(1048576): handle.write(chunk)
            if outfile.with_suffix(".part").stat().st_size != end-begin+1:
                raise OSError("Incomplete Ensembl range")
            outfile.with_suffix(".part").replace(outfile)
            return outfile
        except (requests.RequestException,ValueError,OSError) as exc:
            last = str(exc)
            time.sleep(attempt+1)
    raise RuntimeError(last)


def dictionary(text):
    out={}
    for line in text.splitlines():
        if line.startswith("@SQ\t"):
            tags=dict(k.split(":",1) for k in line.split("\t")[1:])
            if tags["SN"] in out: raise ValueError("Repeated sequence name")
            out[tags["SN"]] = (int(tags["LN"]),tags["M5"].lower())
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("--deposited-header",type=Path,required=True)
    p.add_argument("--bwa",type=Path,required=True)
    args=p.parse_args()
    root=args.directory.resolve()
    root.mkdir(parents=True,exist_ok=True)
    bwa=args.bwa.resolve()
    version=subprocess.run([bwa],capture_output=True).stderr.decode()
    if "Version: 0.7.17-r1188" not in version: raise ValueError("Require BWA 0.7.17-r1188")
    source=requests.get(BASE+"CHECKSUMS",timeout=30)
    source.raise_for_status()
    exact=[l.split() for l in source.text.splitlines() if l.split()[-1:]==[NAME]]
    if exact != [["63430","787097",NAME]]: raise ValueError("Published Ensembl checksum changed")
    archive=root/NAME
    if not archive.is_file():
        chunks=root/"chunks"
        chunks.mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=5) as pool:
            pieces=list(pool.map(download_part, [(chunks,n) for n in range(0,SIZE,BLOCK)]))
        with archive.with_suffix(".part").open("wb") as f:
            for piece in pieces:
                with piece.open("rb") as src: shutil.copyfileobj(src,f,1048576)
        archive.with_suffix(".part").replace(archive)
    result=subprocess.check_output(["sum",archive],text=True).split()[:2]
    if archive.stat().st_size!=SIZE or result!=exact[0][:2]: raise ValueError("Reconstructed Ensembl archive failed size or checksum")
    if (root/"chunks").is_dir():
        for n in range(0,SIZE,BLOCK): (root/"chunks"/f"chunk-{n:09d}").unlink(missing_ok=True)
        (root/"chunks").rmdir()
    fasta=root/NAME.removesuffix(".gz")
    if not fasta.is_file():
        with gzip.open(archive,"rb") as src, fasta.with_suffix(".tmp").open("wb") as out:
            shutil.copyfileobj(src,out,1048576)
        fasta.with_suffix(".tmp").replace(fasta)
    sam=subprocess.check_output(["samtools","dict",fasta],text=True)
    original=dictionary(args.deposited_header.read_text())
    restored=dictionary(sam)
    missing=sorted(original.keys()-restored.keys())
    extra=sorted(restored.keys()-original.keys())
    mismatch=sorted(k for k in original.keys() & restored.keys() if original[k]!=restored[k])
    (root/"dictionary.json").write_text(json.dumps({"reference":restored,"deposited":original,"missing":missing,
        "extra":extra,"mismatched_length_or_MD5":mismatch,"same_order":list(original)==list(restored)},indent=2)+"\n")
    if missing or extra or mismatch:
        raise ValueError("Reference sequences differ from the archive; inspect dictionary.json before building an index")
    subprocess.run(["samtools","faidx",fasta],check=True)
    print(f"Verified {len(restored)} reference sequences and {sum(x[0] for x in restored.values())} bases",flush=True)
    prefix=root/"genome"
    with (root/"bwa-index.log").open("wb") as log:
        subprocess.run([bwa,"index","-a","bwtsw","-p",prefix,fasta],stdout=log,stderr=log,check=True)
    files=[archive,fasta,Path(str(fasta)+".fai"),*(Path(str(prefix)+ext) for ext in (".amb",".ann",".bwt",".pac",".sa"))]
    result={"status":"PASS","source":BASE+NAME,"source_checksums":BASE+"CHECKSUMS","bsd_sum":exact[0][:2],
            "source_header_sha256":sha(args.deposited_header),"reference_sequences":len(restored),
            "bases":sum(x[0] for x in restored.values()),"same_sequence_order":list(original)==list(restored),
            "bwa":"0.7.17-r1188","bwa_executable_sha256":sha(bwa),
            "files":[{"name":f.name,"bytes":f.stat().st_size,"sha256":sha(f)} for f in files]}
    (root/"genome.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
