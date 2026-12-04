"""Prepare the public chromosome 1 benchmark from the authors' pooled blood RNA-seq data."""
import csv
import hashlib
import subprocess as sp
from pathlib import Path
import sys

BAM="https://sra-pub-src-1.s3.amazonaws.com/SRR5398235/A.merged.bam.1"
END=50_000_000
N_BARCODES=384
def derive(root):
    root=root.resolve()
    original=(root/"barcodes.tsv").read_text().splitlines()
    selected=sorted(original,key=lambda x:(hashlib.sha256(x.encode()).digest(),x))[:N_BARCODES]
    assert len(set(selected))==N_BARCODES
    (root/"panel.barcodes.tsv").write_text("\n".join(selected)+"\n")
    with (root/"author.best").open() as f:
        calls={r["BARCODE"]:r["BEST"] for r in csv.DictReader(f,delimiter="\t")}
    (root/"panel.original.tsv").write_text("barcode\toriginal_call\n"+"".join(f"{x}\t{calls[x]}\n" for x in selected))
    selected={("CB:Z:"+b).encode() for b in selected}
    reader=sp.Popen(["samtools","view","--no-PG","-h",BAM],stdout=sp.PIPE)
    writer=sp.Popen(["samtools","view","--no-PG","-bo",root/"panel.bam","-"],stdin=sp.PIPE)
    reached=False
    n=0
    try:
        for line in reader.stdout:
            if line.startswith(b"@"):
                writer.stdin.write(line)
                continue
            row=line.rstrip(b"\n").split(b"\t")
            if row[2]!=b"1" or int(row[3])>END:
                reached=True
                break
            if selected.intersection(row[11:]):
                writer.stdin.write(line)
                n+=1
        writer.stdin.close()
    finally:
        reader.stdout.close()
        if reader.poll() is None:reader.terminate()
        reader.wait()
        if not writer.stdin.closed:writer.stdin.close()
    assert writer.wait()==0 and reached and n>0
    sp.run(["samtools","index",root/"panel.bam"],check=True)
    sp.run(["bcftools","view","--no-version","-t",f"1:1-{END}","-m2","-M2","-v","snps","-Oz","-o",root/"panel.vcf.gz",root/"author.vcf.gz"],check=True)
    sp.run(["tabix","-p","vcf",root/"panel.vcf.gz"],check=True)
    write_sites(root)
    print(f"{n} reads in the selected barcode panel",flush=True)

def write_sites(root):
    sp.run(["bcftools","+fill-tags",root/"panel.vcf.gz","--no-version","-Oz","-o",root/"panel.sites.vcf.gz","--","-t","AC,AN,AF"],check=True)
    sp.run(["tabix","-p","vcf",root/"panel.sites.vcf.gz"],check=True)
if __name__=="__main__":
    derive(Path(sys.argv[1]))
