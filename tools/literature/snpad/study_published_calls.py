"""Test the printed diploid calls in P025 Supplementary Table 20.2 on actual aligned reads."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

from openpyxl import load_workbook

BUCKET = "https://storage.googleapis.com/gcp-public-data--broad-references/hg19/v0/"
FASTA = "Homo_sapiens_assembly19.fasta"
FASTA_GEN, INDEX_GEN = "1575676516091053", "1575676515993281"
HALF_WINDOW = 1000


def targets(text,book):
    lines=text.read_text().split("Supplementary Table 20.2: Read counts")[1].split("References")[0].splitlines()
    rx=re.compile(r"(\d+|X)\s+([\d,]+)\s+(rs\d+)\s+([ACGT])\s+([ACGT])\s+(\d+)\s+(\d+)\s+(NA|[01]/[01])\s+(\d+)\s+(\d+)\s+(NA|[01]/[01])")
    wb=load_workbook(book,read_only=True,data_only=True)
    table={str(r[3]):r for r in wb.worksheets[1].values if isinstance(r[2],(float,int))}
    loci=[]
    for l in lines:
        if not re.search(r"rs\d+",l):continue
        match=rx.search(l)
        assert match,l
        chrom,pos,id_,a,b,c1,c2,gt1,c3,c4,gt2=match.groups()
        pos=int(pos.replace(",",""))
        row=table[id_]
        assert int(row[2])==pos and str(row[1]).split(".")[0]==chrom and [a,b]==list(row[4:6])
        loci.append((chrom,pos,id_,gt1,gt2))
    wb.close()
    assert len(loci)==len({x[2] for x in loci})==31
    return loci


def reference(loci,out):
    with urlopen(BUCKET+FASTA+".fai?generation="+INDEX_GEN,timeout=60) as r:
        assert r.headers["x-goog-generation"]==INDEX_GEN
        index=r.read()
    (out/"source.fai").write_bytes(index)
    by_chrom={c:list(map(int,x)) for c,*x in (row.split() for row in index.decode().splitlines())}
    def one(row):
        c,pos,id_,_,_=row
        start,end=pos-HALF_WINDOW,pos+HALF_WINDOW
        _,offset,bases,width=by_chrom[c]
        physical=lambda p:offset+(p-1)//bases*width+(p-1)%bases
        a,b=physical(start),physical(end)
        req=Request(BUCKET+FASTA+"?generation="+FASTA_GEN,headers={"Range":f"bytes={a}-{b}"})
        with urlopen(req,timeout=60) as response:
            assert response.status==206 and response.headers["x-goog-generation"]==FASTA_GEN
            assert response.headers["Content-Range"]==f"bytes {a}-{b}/3140756381"
            data=response.read()
        sequence=b"".join(data.split())
        assert len(data)==b-a+1 and len(sequence)==2*HALF_WINDOW+1 and set(sequence)<=set(b"ACGTN")
        return (id_,sequence,dict(chr=c,start_1based=start,end_1based=end,physical_bytes=[a,b],
                  source_response_sha256=sha256(data).hexdigest()))
    with ThreadPoolExecutor(6) as pool:
        ref=list(pool.map(one,loci))
    with (out/"slices.fa").open("xb") as fa:
        for id_,seq,_ in ref: fa.write(b">"+id_.encode()+b"\n"+seq+b"\n")
    (out/"range-source.json").write_text(json.dumps(dict(object=BUCKET+FASTA,generation=FASTA_GEN,
        index_generation=INDEX_GEN,index_sha256=sha256(index).hexdigest(),slices=[v[2] for v in ref]),indent=2)+"\n")


def projected_bam(loci,files,out):
    # The original reader loads FASTA into RAM. Translate each selected local
    # interval and its overlapping alignments by the same offset. All bases,
    # qualities, CIGAR operations, mapQ and strand flags stay as deposited.
    sam=out/"slices.sam"
    with sam.open("x") as target:
        target.write("@HD\tVN:1.6\tSO:unsorted\n")
        for _,_,id_,_,_ in loci:target.write(f"@SQ\tSN:{id_}\tLN:{2*HALF_WINDOW+1}\n")
        for chrom,pos,id_,_,_ in loci:
            for bam in files:
                lines=subprocess.check_output(["samtools","view","-F","3844","-q","25","-e","length(seq)>=35",
                                               str(bam),f"{chrom}:{pos}-{pos}"],text=True)
                for row in lines.splitlines():
                    f=row.split("\t")
                    new_pos=int(f[3])-(pos-HALF_WINDOW)+1
                    end=new_pos+sum(int(n) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",f[5]) if op in "MDN=X")-1
                    assert 1<=new_pos<=HALF_WINDOW+1<=end<=2*HALF_WINDOW+1
                    f[2],f[3]=id_,str(new_pos)
                    f[6:9]=["*","0","0"]
                    target.write("\t".join(f)+"\n")
    bam=out/"slices.bam"
    subprocess.run(["samtools","sort","--no-PG","-o",bam,sam],check=True)
    subprocess.run(["samtools","index",bam],check=True)
    return bam


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("text","workbook","selected","fit1","fit2","runtime","jar","out"):
        p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    loci=targets(a.text,a.workbook)
    reference(loci,a.out)
    assert len(loci)==31
    regions=a.out/"sites.tsv"
    regions.write_text("".join(f"{r[2]}\t{HALF_WINDOW+1}\t{HALF_WINDOW+1}\n" for r in loci))
    counts=Counter()
    detailed=[]
    for fit, nums, gt_ix in [(a.fit1,range(24,28),4),(a.fit2,range(28,33),3)]:
        d=a.out/str(gt_ix);d.mkdir()
        bam=projected_bam(loci,[a.selected/("ERR134753"+str(n))/"selected.bam" for n in nums],d)
        observations=d/"sites.snpAD"
        with observations.open("xb") as out:
            subprocess.run([a.runtime/"Bam2snpAD","-i",str(bam)+".bai","-F",regions,"-f",a.out/"slices.fa",
                            "-s","15","-Q","25","-q","30",bam],stdout=out,check=True)
        direct=d/"original.vcf"
        with direct.open("xb") as out:
            subprocess.run([a.runtime/"snpADCall","-N","study","-e",fit/"errors.txt","-p",
                            (fit/"priors.txt").read_text().strip(),observations],stdout=out,check=True)
        subprocess.run(["java","-jar",a.jar,"snpad","call","--input",observations,"--errors",fit/"errors.txt",
                        "--priors",fit/"priors.txt","--name","study","--out",d/"native"],check=True)
        read=lambda v:{f[0]:f for f in (row.rstrip().split("\t") for row in v.open() if not row.startswith("#"))}
        full=read(direct)
        assert full==read(d/"native/calls.vcf") and len(full)==31
        for locus in loci:
            _,_,id_,_,_=locus
            record=full[id_]
            assert int(record[1])==HALF_WINDOW+1
            gt=dict(zip(record[8].split(":"),record[9].split(":")))["GT"]
            historical=locus[gt_ix]
            counts["sample_sites"]+=1
            counts["native_original_records_exact"]+=1
            if historical=="NA":
                counts["publisher_missing"]+=1
            else:
                counts["publisher_reported"]+=1
                counts["reported_GT_exact"]+=gt==historical
                counts["reported_GT_different"]+=gt!=historical
            detailed.append([gt_ix,id_,historical,gt])
    (a.out/"private-genotypes.json").write_text(json.dumps(detailed)+"\n")
    result=dict(**counts,pdf_loci=len(loci),workbook_coordinates_confirmed=len(loci),
                reference_fasta_generation=FASTA_GEN,reference_fai_generation=INDEX_GEN,
                interval_half_width=HALF_WINDOW,parameters="Independent donor-specific chromosome-22 regional matrices and priors transferred to the printed loci. Genome-wide fits and final exclusion masks are unavailable.")
    (a.out/"published-calls.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
