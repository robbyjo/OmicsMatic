"""Prepare sorted hg19 BAMs from the public P011 single-end vehicle control."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ACC = "SRR39990697"
SPOTS = 47856302


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(cmd, log):
    with log.open("xb") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, check=True)


def records(file):
    with file.open("rb") as f:
        while header:=f.readline():
            seq, plus, qual=f.readline(),f.readline(),f.readline()
            if not header.startswith(b"@") or not plus.startswith(b"+") or not seq.rstrip() or len(seq.rstrip())!=len(qual.rstrip()):
                raise ValueError("Incomplete FASTQ record in "+str(file))
            yield header,seq,plus,qual


def chain(cmds,out,log):
    with log.open("xb") as errors, out.open("xb") as f:
        jobs=[]
        for i,cmd in enumerate(cmds):
            job=subprocess.Popen(cmd,stdin=jobs[-1].stdout if jobs else subprocess.DEVNULL,
                                 stdout=f if i==len(cmds)-1 else subprocess.PIPE,stderr=errors)
            if jobs:jobs[-1].stdout.close()
            jobs.append(job)
        codes=[j.wait() for j in jobs]
        if any(codes):raise RuntimeError("Pipeline failed: "+str(codes)+"; see "+str(log))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",choices=["extract","trim","align","filter"])
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--sample",choices=["first250k","whole"],default="whole")
    parser.add_argument("--sra-bin",type=Path)
    parser.add_argument("--index",type=Path)
    parser.add_argument("--threads",type=int,default=6)
    a=parser.parse_args()
    root=a.root.resolve()
    inputs=root/"inputs"
    dest=root/a.sample
    dest.mkdir(exist_ok=True)
    raw=dest/(ACC+".fastq")
    trimmed=dest/"trimmed.fastq"
    bam=dest/"aligned.sorted.bam"
    retained=dest/"filtered.bam"
    if not (inputs/"sources.json").is_file():raise ValueError("Restore verified sources first")
    if a.threads<1:raise ValueError("Thread count must be positive")
    receipt=dest/(a.step+".json")
    if receipt.exists():raise FileExistsError(receipt)
    if a.step=="extract":
        if a.sample!="whole" or a.sra_bin is None:raise ValueError("Extract the whole accession once")
        source=inputs/(ACC+".sra")
        run([a.sra_bin/"vdb-validate",source],dest/"vdb.log")
        run([a.sra_bin/"fasterq-dump","-e",str(a.threads),"--split-spot","-t",dest,"-O",dest,source],dest/"fasterq.log")
        preview=root/"first250k";preview.mkdir(exist_ok=True)
        n=0
        with (preview/raw.name).open("xb") as sample:
            for n,record in enumerate(records(raw),1):
                if n<=250000:sample.writelines(record)
        if n!=SPOTS:raise ValueError("Incomplete accession: "+str(n))
        (preview/"extract.json").write_text(json.dumps(dict(status="PASS",reads=250000,sampling="first 250000 complete SRA reads in accession order"))+"\n")
        result=dict(reads=n,file_sha256=sha(raw),sra_sha256=sha(source))
    elif a.step=="trim":
        before=json.loads((dest/"extract.json").read_bytes())["reads"]
        cmd=["java","-Xmx2g","-jar",inputs/"trimmomatic-0.39.jar","SE","-threads",str(a.threads),"-phred33",raw,trimmed,
             "ILLUMINACLIP:"+str(inputs/"TruSeq3-SE.fa")+":2:30:7","LEADING:3","TRAILING:3","SLIDINGWINDOW:4:15","MINLEN:32"]
        run(cmd,dest/"trimmomatic.log")
        count=sum(1 for _ in records(trimmed))
        if not 0<count<=before:raise ValueError("Inconsistent retained read count")
        result=dict(input_reads=before,retained_reads=count,command=list(map(str,cmd)),trimmed_sha256=sha(trimmed))
    elif a.step=="align":
        before=json.loads((dest/"trim.json").read_bytes())["retained_reads"]
        if a.index is None:raise ValueError("An hg19 Bowtie2 index is required")
        cmd=[inputs/"bowtie2-align-s","-N","1","-L","25","-p",str(a.threads),"-x",a.index,"-U",trimmed]
        sort=["samtools","sort","--no-PG","-@","2","-m","512M","-T",str(dest/"sort"),"-O","BAM","-"]
        chain([cmd,sort],bam,dest/"bowtie2.log")
        run(["samtools","quickcheck",bam],dest/"quickcheck.log")
        run(["samtools","index","-@", "2",bam],dest/"index.log")
        stats=json.loads(subprocess.check_output(["samtools","flagstat","-O","json",bam]))
        if stats["QC-passed reads"]["primary"]!=before:raise ValueError("BAM primary count differs from trimmed reads")
        result=dict(flagstat=stats,bam_sha256=sha(bam),command=list(map(str,cmd)))
    else:
        if json.loads((dest/"align.json").read_bytes())["bam_sha256"]!=sha(bam):raise ValueError("Changed alignment")
        mask=inputs/"hg19.BLACKLISTED.MERGED.bed"
        cmd1=["samtools","view","-b","-q","3",bam]
        # P011 reads carry accession identifiers, so the contig exclusions affect the chromosome field.
        awk=["awk",r'/^@/ || $3 !~ /(hap|random|chrUn|chrM)/']
        cmds=[cmd1,["bedtools","intersect","-v","-abam","stdin","-b",mask],["samtools","view","-h","-"],
              awk,["samtools","view","--no-PG","-b","-"]]
        chain(cmds,retained,dest/"filter.log")
        run(["samtools","index",retained],dest/"filter-index.log")
        with (dest/"filtered.bed").open("xb") as bed:
            subprocess.run(["bedtools","bamtobed","-i",retained],stdout=bed,check=True)
        source_bed=dest/"source.bed"
        author=[cmd1,["bedtools","bamtobed","-i","stdin"],["bedtools","intersect","-v","-a","stdin","-b",mask],
                ["awk",r'$0 !~ /(hap|random|chrUn|chrM)/']]
        chain(author,source_bed,dest/"source-filter.log")
        if sha(source_bed)!=sha(dest/"filtered.bed"):raise ValueError("Published BED filtering and retained BAM disagree")
        counts={"+":0,"-":0}
        with source_bed.open() as f:
            for line in f:counts[line.rstrip().split("\t")[5]]+=1
        total=sum(counts.values())
        if total==0:raise ValueError("No retained alignments")
        result=dict(retained_records=total,strands=counts,bed_sha256=sha(source_bed),bam_sha256=sha(retained),
                    author_bed_filter_equals_bam_filter=True,rpm_factor=1e6/total)
    result.update(status="PASS",accession=ACC,scope=a.sample)
    receipt.write_text(json.dumps(result,indent=2)+"\n")
    print(a.step,a.sample,"PASS",flush=True)


if __name__=="__main__":
    main()
