"""Reconstruct P023 Jurkat fragments from both technical runs of one public control."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from jurkat_inputs import RUNS, hash_file


def run(cmd, log):
    with log.open("xb") as stream:
        subprocess.run(list(map(str,cmd)),stdout=stream,stderr=subprocess.STDOUT,check=True)


def fastq_count(path):
    lines=0
    with path.open("rb") as f:
        while block:=f.read(8*1024*1024):
            lines+=block.count(b"\n")
    if not lines or lines%4:
        raise ValueError("Invalid FASTQ line count: "+str(path))
    return lines//4


def lane(args,accession):
    root=args.out/accession
    root.mkdir(exist_ok=True)
    source=args.inputs/(accession+".sra")
    prefix=args.inputs
    originals=[root/(accession+f"_{i}.fastq") for i in (1,2)]
    trimmed=[root/(accession+f"_{i}_val_{i}.fq") for i in (1,2)]
    if args.step=="convert":
        if source.stat().st_size!=RUNS[accession][0] or hash_file(source,"md5")!=RUNS[accession][1]:
            raise ValueError("Accession checksum mismatch "+accession)
        if any(x.exists() for x in originals):
            raise ValueError("Existing FASTQ: verify or choose a fresh destination")
        run([args.sra_bin/"vdb-validate",source],root/"vdb.log")
        tmp=root/"fasterq-tmp"
        tmp.mkdir()
        run([args.sra_bin/"fasterq-dump","--split-files","-e",args.threads,"-t",tmp,"-O",root,source],root/"fasterq.log")
        counts=[fastq_count(f) for f in originals]
        if counts[0]!=counts[1]:
            raise ValueError("Mate counts differ for "+accession)
        result={"pairs":counts[0],"SRA_md5":RUNS[accession][1]}
    elif args.step=="trim":
        before=json.loads((root/"convert.json").read_text())["pairs"]
        run(["perl",prefix/"trim_galore","--paired","--path_to_cutadapt",args.cutadapt,
             "--output_dir",root,*originals],root/"trim.log")
        counts=[fastq_count(f) for f in trimmed]
        if not 0<counts[0]==counts[1]<=before:
            raise ValueError("Unmatched or missing trimmed pairs")
        result={"input_pairs":before,"output_pairs":counts[0],"settings":"Original paired defaults with adapter autodetection; Cutadapt 1.18"}
    else:
        before=json.loads((root/"trim.json").read_text())["output_pairs"]
        bam=root/"mapped.bam"
        if bam.exists():
            raise ValueError("Existing BAM: use a fresh destination")
        cmd=[str(prefix/"bowtie2"),"-p",str(args.threads),"-x",str(prefix/"hg19"),"-1",str(trimmed[0]),"-2",str(trimmed[1])]
        with (root/"bowtie2.log").open("xb") as log, subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log) as align:
            with subprocess.Popen(["samtools","view","--no-PG","-b","-o",bam,"-"],stdin=align.stdout,stderr=log) as compress:
                align.stdout.close()
                compress_code=compress.wait()
            if align.wait() or compress_code:
                raise ValueError("Alignment failed. Inspect bowtie2.log in "+str(root))
        subprocess.run(["samtools","quickcheck",bam],check=True)
        stats=json.loads(subprocess.check_output(["samtools","flagstat","-O","json",bam]))
        if stats["QC-passed reads"]["primary"]!=2*before:
            raise ValueError("Unexpected number of primary records")
        result={"input_pairs":before,"bam_bytes":bam.stat().st_size,"bam_sha256":hash_file(bam),"flagstat":stats,"command":cmd}
    result.update(status="PASS",run=accession)
    (root/(args.step+".json")).write_text(json.dumps(result,indent=2)+"\n")
    print(args.step,accession,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",choices=["convert","trim","align"])
    for name in ["inputs","out","sra-bin","cutadapt"]:
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--threads",type=int,default=4,help="Threads per sequencing run")
    args=parser.parse_args()
    for key in ["inputs","out","sra_bin","cutadapt"]:
        setattr(args,key,getattr(args,key).resolve())
    args.out.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as workers:
        list(workers.map(lambda accession:lane(args,accession),RUNS))


if __name__=="__main__":
    main()
