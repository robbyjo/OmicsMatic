"""Extract real, allele-specific UCSC BigWig intervals and coordinate-preserving hg19 FASTA prefixes."""
import concurrent.futures as cf
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request
import struct
import pyBigWig

root=Path(sys.argv[1]).resolve();data=root/"data";dest=data/"tracks";dest.mkdir(exist_ok=True)
# Bounds use UCSC 0-based half-open intervals. chr11 covers the study's published KDM2A substitutions.
regions={"chr9":(14806,25000),"chr11":(66975094,67017932),"chr13":(19748002,19760000)}
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        while True:
            chunk=f.read(1024*1024)
            if not chunk:break
            h.update(chunk)
    return h.hexdigest()
def extract(key):
    flavor,allele=key
    name=flavor+"BayesDelMut"+allele+".bw"
    url="https://hgdownload.soe.ucsc.edu/gbdb/hg19/bayesDel/"+name
    src=pyBigWig.open(url)
    path=dest/name
    target=pyBigWig.open(str(path),"w")
    target.addHeader([(c,src.chroms(c)) for c in regions],maxZooms=0)
    summary={}
    for chrom,(left,right) in regions.items():
        entries=src.intervals(chrom,left,right) or []
        if entries:
            target.addEntries([chrom]*len(entries),[x[0] for x in entries],ends=[x[1] for x in entries],values=[x[2] for x in entries])
        summary[chrom]=len(entries)
    target.close()
    clone=pyBigWig.open(str(path))
    for chrom,(left,right) in regions.items():
        assert (src.intervals(chrom,left,right) or [])==(clone.intervals(chrom,left,right) or [])
    clone.close();src.close()
    meta=urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=40).headers
    return dict(filename=name,source=url,source_last_modified=meta.get("Last-Modified"),
                source_bytes=meta.get("Content-Length"),clipped_intervals=summary,sha256=sha(path),bytes=path.stat().st_size)
with cf.ThreadPoolExecutor(4) as pool:
    tracks=list(pool.map(extract,[(f,a) for f in ("MaxAF","NoAF") for a in "ACGT"]))
# Preserve real hg19 bases from 1 through the maximum tested position, retaining the default genome coordinate system.
fasta=data/"GRCh37.fa"
fasta_sources=[]
with fasta.open("wb") as f:
    for chrom,(_,end) in regions.items():
        url="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/"+chrom+".fa.gz"
        with urllib.request.urlopen(url,timeout=120) as remote:
            with gzip.GzipFile(fileobj=remote) as fa:
                header=fa.readline()
                assert header.rstrip()==(">"+chrom).encode()
                f.write(header);n=0
                while n<end:
                    # Keep complete contiguous FASTA lines and the terminal line's true prefix.
                    lines=fa.read(1024*1024)
                    if not lines:raise EOFError(chrom)
                    bases=lines.replace(b"\n",b"").replace(b"\r",b"")
                    remaining=end-n
                    if n==0: prefix=bytearray()
                    new=bases[:remaining];prefix.extend(new);n+=len(new)
                for i in range(0,n,60):f.write(prefix[i:i+60]+b"\n")
                fasta_sources.append(dict(chrom=chrom,first_pos=1,last_pos=end,source=url,sequence_sha256=hashlib.sha256(prefix).hexdigest()))
subprocess.run(["samtools","faidx",str(fasta)],check=True)
fasta_gz=data/"GRCh37.fa.gz"
with fasta_gz.open("wb") as out:
    subprocess.run(["bgzip","-c",str(fasta)],stdout=out,check=True)
subprocess.run(["samtools","faidx",str(fasta_gz)],check=True)
for k in ("GRCh37-addAF","GRCh37-noAF","GRCh37-chr9-noAF"):
    f="MaxAF" if "addAF" in k else "NoAF"
    handles={a:pyBigWig.open(str(dest/(f+"BayesDelMut"+a+".bw"))) for a in "ACGT"}
    n=0;max_abs=0;zeros=0
    with gzip.open(data/(k+".tsv.gz"),"rt") as fd:
        next(fd)
        for line in fd:
            c,p,ref,alt,v=line.strip().split("\t");pos=int(p)
            actual=handles[alt].values("chr"+c,pos-1,pos)[0]
            assert actual==struct.unpack("f",struct.pack("f",float(v)))[0],(k,c,p,ref,alt,v,actual)
            if handles[ref].values("chr"+c,pos-1,pos)[0]==0:zeros+=1
            max_abs=max(max_abs,abs(actual-float(v)));n+=1
    assert zeros==n
    for h in handles.values():h.close()
    if k=="GRCh37-addAF":numerical={}
    numerical[k]=dict(checked=n,source_to_float32_exact=n,maximum_abs_error_double=max_abs,reference_channel_zero=n)
report=dict(status="PASS",source="UCSC hg19 BayesDel v1, created by marker and alternate channel from GRCh37 author files",
            backend=dict(pyBigWig=pyBigWig.__version__,remote=pyBigWig.remote),regions_0_based_half_open=regions,
            source_tracks=tracks,chromosome_reference_prefixes=fasta_sources,fasta_sha256=sha(fasta),fasta_bgzf_sha256=sha(fasta_gz),
            numerical_comparison=numerical,
            reference_channel="UCSC conversion explicitly inserts 0 for the reference allele at annotated bases. An input REF/ALT pair must match the actual reference and have distinct alleles.")
(root/"ORIGINAL-UCSC.json").write_text(json.dumps(report,indent=2)+"\n")
