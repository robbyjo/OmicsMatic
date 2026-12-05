"""Select a reproducible partition of genuine P043 paired reads and prepare an independent BWA-MEM alignment."""
import argparse
import gzip
import hashlib
import json
import subprocess
import tarfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ARCHIVE = "CEMBA200305_9L.demultiplexed.fastq.tar"
PREFIX = "CEMBA200305_9L.demultiplexed"


def extract_mate(args):
    archive, dest, mate = args
    known = {}
    selected = {}
    total = kept = 0
    names = hashlib.sha256()
    member = f"{PREFIX}/{PREFIX}.R{mate}.fastq.gz"
    with tarfile.open(archive, "r:") as bundle, gzip.open(bundle.extractfile(member),"rb") as source:
        with (dest / f"R{mate}.fastq").open("xb",buffering=2**20) as output:
            for header in source:
                seq, plus, qualities = source.readline(), source.readline(), source.readline()
                if not header.startswith(b"@") or not plus.startswith(b"+") or len(seq)!=len(qualities):
                    raise ValueError("Incomplete source FASTQ")
                key=header[1:].split(b":",1)[0]
                if len(key)!=22:
                    raise ValueError("Unexpected original barcode field")
                if key not in known:
                    known[key]=hashlib.sha256(key).digest()[0]==0
                total+=1
                if known[key]:
                    output.writelines((header,seq,plus,qualities))
                    read=header.split(b" ",1)[0].rstrip()
                    names.update(read+b"\n")
                    selected[key]=selected.get(key,0)+1
                    kept+=1
    return total,kept,len(known),selected,names.hexdigest()


def prepare(originals,out,bwa,samtools):
    out.mkdir()
    items=[(originals/ARCHIVE,out,mate) for mate in (1,2)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        left,right=pool.map(extract_mate,items)
    if left!=right:
        raise ValueError("Mate counts, retained names, or barcode populations differ")
    total,kept,nbar,counts,_=left
    (out/"selection.json").write_text(json.dumps({"source_pairs":total,"source_barcodes":nbar,
        "selected_pairs":kept,"selected_barcodes":len(counts),
        "selection":"first SHA-256 byte of exact raw barcode is zero"},indent=2)+"\n")
    with (out/"read-counts.tsv").open("w") as f:
        f.write("barcode\tread_pairs\n")
        for key in sorted(counts):
            f.write(key.decode()+"\t"+str(counts[key])+"\n")
    # SnapTools align-paired-end with its BWA defaults runs bwa mem. The authors' private index is unavailable.
    cmd=[str(bwa),"mem","-t","4",str(originals/"genome.fa"),str(out/"R1.fastq"),str(out/"R2.fastq")]
    with (out/"bwa.log").open("w") as log:
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log) as align:
            sorted_bam=subprocess.run([str(samtools),"sort","-@","2","-m","384M","-o",str(out/"aligned.bam"),"-"],
                                      stdin=align.stdout,stderr=log)
            align.stdout.close()
            if align.wait() or sorted_bam.returncode:
                raise RuntimeError("BWA-MEM or coordinate sorting failed; inspect bwa.log")
    subprocess.run([str(samtools),"quickcheck",str(out/"aligned.bam")],check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--bwa",type=Path,required=True)
    p.add_argument("--samtools",type=Path,required=True)
    a=p.parse_args()
    prepare(a.originals,a.output,a.bwa,a.samtools)
