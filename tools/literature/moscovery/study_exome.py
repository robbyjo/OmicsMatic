"""Generate paired, duplicate-marked GRCh38 alignments and original mosdepth regional medians for public GIAB HG002."""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
from pathlib import Path

ACCESSION = "SRR2962669"
FIRST_SPOT = 1
LAST_SPOT = 4_000_000


def sha(path):
    with path.open('rb') as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def main(stage, sratool, bwa, mosdepth):
    stage=stage.resolve()
    for p in (sratool,bwa,mosdepth):
        if not p.is_file(): raise ValueError(f"Missing runtime: {p}")
    work=stage/"exome"
    work.mkdir(exist_ok=True)
    if any(work.iterdir()): raise ValueError("Exome output directory must be empty")
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    def run(args, **kwargs):
        return subprocess.run([str(x) for x in args],cwd=work,env=env,check=True,**kwargs)
    arc=stage/(ACCESSION+".sra")
    refs=json.loads((stage/"reference-source-checks.json").read_bytes())
    selected=next(r for r in refs if r["file"]==arc.name)
    assert selected["md5"]=="c3907365aa48760fdfdedde60b67f068" and arc.stat().st_size==selected["bytes"]
    run([sratool,"--split-files","--skip-technical","--origfmt","-N",str(FIRST_SPOT),"-X",str(LAST_SPOT),arc])
    reads=[work/f"{ACCESSION}_{i}.fastq" for i in (1,2)]
    sizes=[p.stat().st_size for p in reads]
    with (work/'alignment.log').open('w') as log:
        ref=stage/'ref/Homo_sapiens_assembly38.fasta.64'
        procs=[]
        for cmd in ([str(bwa),"mem","-K","10000000","-t","8","-R","@RG\\tID:Oslo\\tSM:HG002\\tLB:SureSelectV5\\tPL:ILLUMINA",str(ref),*map(str,reads)],
                    ["samtools","fixmate","-m","-u","-","-"],
                    ["samtools","sort","-@","2","-m","512M","-o","positions.bam","-"]):
            previous=procs[-1].stdout if procs else None
            p=subprocess.Popen(cmd,cwd=work,env=env,stdin=previous,stdout=subprocess.PIPE if cmd[1]!="sort" else None,stderr=log)
            if previous:previous.close()
            procs.append(p)
        outcomes=[p.wait() for p in procs]
        if any(outcomes):raise RuntimeError(f"Alignment failed: {outcomes}")
        run(["samtools","markdup","-@","2","-s","positions.bam","HG002.bam"],stderr=log)
    run(["samtools","index","-@","2","HG002.bam"])
    run(["samtools","quickcheck","-v","HG002.bam"])
    summary=json.loads(run(["samtools","flagstat","-O","json","HG002.bam"],stdout=subprocess.PIPE).stdout)
    calls=[mosdepth,"-n","-t","4","--by",stage/"v5.bed","-m","1","HG002.bam"]
    run(calls)
    regions=work/"1.regions.bed.gz"
    with gzip.open(regions,'rt') as f: num=sum(1 for _ in f)
    assert num==20167
    provenance=dict(accession=ACCESSION,kit="Agilent SureSelect Human All Exon V5",reference="Broad GRCh38 with alternate contigs",
        first_spot=FIRST_SPOT,last_spot=LAST_SPOT,fastq_sizes=sizes,fastq_sha256=[sha(p) for p in reads],
        sra_sha256=selected['sha256'],flagstat=summary,mosdepth_rows=num,regions_sha256=sha(regions),
        commands={"read_extraction":"fastq-dump --split-files --skip-technical --origfmt -N 1 -X 4000000",
        "alignment":"bwa mem -K 10000000 -t 8 with a common read group; samtools fixmate -m; samtools sort; samtools markdup",
        "coverage":"mosdepth 0.3.3 -n -t 4 --by v5.bed -m"},
        input_sha256={p.name:sha(p) for p in [sratool.resolve(),bwa.resolve(),mosdepth.resolve(),stage/'v5.bed',stage/'v5.groups.bed']})
    (work/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--stage",type=Path,required=True)
    for n in ["sratool","bwa","mosdepth"]:p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();main(a.stage,a.sratool.absolute(),a.bwa.absolute(),a.mosdepth.absolute())
