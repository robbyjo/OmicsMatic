"""Write measured FASTQs and valid BGZF BAM prefixes at complete original record boundaries."""
import struct
import pysam
from study_probe import decode

def write_fastq(path,records):
    with path.open("xb") as f:
        for h,s,plus,q in records:f.write(b"\n".join((h,s,plus,q))+b"\n")

def complete_bam(raw,dest):
    # Keep complete BGZF members. Truncate decoded bytes at a BAM record boundary and write a valid stream.
    d=decode(raw);assert d[:4]==b"BAM\1";n=struct.unpack_from("<i",d,4)[0];k=8+n;num=struct.unpack_from("<i",d,k)[0];k+=4
    for _ in range(num):
        ln=struct.unpack_from("<i",d,k)[0];k+=8+ln
    while k+4<=len(d):
        size=struct.unpack_from("<i",d,k)[0]
        if k+4+size>len(d):break
        assert size>=32;k+=4+size
    with pysam.BGZFile(str(dest),"wb") as f:f.write(d[:k])
