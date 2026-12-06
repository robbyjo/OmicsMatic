"""Recreate or verify the paired-read inputs for the original GATK caller and index controls."""
import argparse
import csv
import gzip
from pathlib import Path
import subprocess


def selected(annotation):
    with annotation.open(newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    out=[]
    for dilution in ("100","80"):
        for replicate in ("a","b"):
            groups=[r for r in rows if r["perc_DNA"]==dilution and r["Replicate"]==replicate]
            if len(groups)!=1:raise ValueError("Missing or ambiguous deposited aliquot")
            out.append(groups[0])
    return out


def truncate_pair(source, output, verify):
    with gzip.open(source[0],"rb") as r1, gzip.open(source[1],"rb") as r2, \
         gzip.open(output[0],"rb" if verify else "xb") as o1, gzip.open(output[1],"rb" if verify else "xb") as o2:
        for _ in range(50000):
            a=[r1.readline() for _ in range(4)];b=[r2.readline() for _ in range(4)]
            if not all(a+b) or not a[0].startswith(b"@") or not b[0].startswith(b"@"):
                raise ValueError("Incomplete source FASTQ pair")
            first=a[0].split()[0].removesuffix(b"/1");second=b[0].split()[0].removesuffix(b"/2")
            if first!=second:raise ValueError("Read mate names differ")
            for group,out in ((a,o1),(b,o2)):
                if verify:
                    if group!=[out.readline() for _ in range(4)]:raise ValueError("Bounded FASTQ differs from deposited reads")
                else:out.writelines(group)
        if verify and (o1.read(1) or o2.read(1)):raise ValueError("Excess records in bounded FASTQ")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("annotation","reads","reference","out","full-panel","eight-target-panel"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--bwa",default="bwa");p.add_argument("--samtools",default="samtools")
    p.add_argument("--verify-inputs",action="store_true")
    a=p.parse_args();root=a.out.resolve()
    if not a.verify_inputs:root.mkdir(parents=True,exist_ok=False)
    records=[]
    for row in selected(a.annotation):
        label=row["Barcode"];sample=row["ID"]
        stem=f"{row['Pool']}.{label}.{row['Run']}.s_{row['Lane']}"
        reads=[a.reads/f"{stem}.r_{i}.fq.gz" for i in (1,2)]
        bounded=[root/f"{label}.{i}.fq.gz" for i in (1,2)]
        truncate_pair(reads,bounded,a.verify_inputs)
        bam=root/(label+".bam")
        if not a.verify_inputs:
            rg=r"@RG\tID:"+label+r"\tSM:"+sample+r"\tPL:ILLUMINA"
            with (root/(label+".log")).open("xb") as log:
                align=subprocess.Popen([a.bwa,"mem","-t","3","-R",rg,a.reference,*bounded],stdout=subprocess.PIPE,stderr=log)
                sort=subprocess.Popen([a.samtools,"sort","-@","1","-o",bam,"-"],stdin=align.stdout,stderr=log)
                align.stdout.close();sort_rc=sort.wait();align_rc=align.wait()
                if sort_rc or align_rc:raise RuntimeError("Alignment or sort failed")
            subprocess.run([a.samtools,"index",bam],check=True)
        subprocess.run([a.samtools,"quickcheck",bam],check=True)
        if int(subprocess.check_output([a.samtools,"view","-c","-F","2304",bam]))!=100000:
            raise ValueError("Expected two primary alignments per restored template")
        records.append([label,sample,str(bam)])
    if a.verify_inputs:
        with (root/"samples.tsv").open(newline="") as f:
            if list(csv.reader(f,delimiter="\t"))!=[["ID","Sample","BAM"],*records]:raise ValueError("Sample order differs")
    else:
        with (root/"samples.tsv").open("x",newline="") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerows([["ID","Sample","BAM"],*records])
    with a.full_panel.open("rb") as f:panel=b"".join(f.readline() for _ in range(9))
    if a.verify_inputs:
        if a.eight_target_panel.read_bytes()!=panel:raise ValueError("Bounded panel differs")
    else:
        with a.eight_target_panel.open("xb") as f:f.write(panel)
    print("Verified four libraries, 200000 paired templates, and eight source panel targets")


if __name__=="__main__":
    main()
