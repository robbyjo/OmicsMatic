"""Run the study-pinned BWA-meth/BWA/SAMtools programs directly on three reference panels."""
import collections, concurrent.futures, gzip, json, os, shutil, subprocess, sys
from pathlib import Path
from original_install import sha
PREFIX=Path.home()/".local/opt/omicsmatic/bwa-meth/0.2.2/bin"
ENV={**os.environ,"PATH":str(PREFIX)+":"+os.environ["PATH"],"PYTHONNOUSERSITE":"1"}
REFS={"tutorial":"src/example/ref.fa","human":"human/chr21.fa","locus":"human/locus/chr1.fa"}
READS={"tutorial-pair":("src/example/t_R1.fastq.gz","src/example/t_R2.fastq.gz"),"human-pair":("human/gm12878_R1.fastq.gz","human/gm12878_R2.fastq.gz"),
       "tutorial-single":("src/example/t_R1.fastq.gz",),"human-single":("human/gm12878_R1.fastq.gz",),"locus-single":("human/locus/gm12878-GEM.fastq.gz",),
       "human-interleaved":("human/interleaved.fastq.gz",)}
PROFILES={"tutorial-paired":("tutorial","tutorial-pair",[],4),"tutorial-single":("tutorial","tutorial-single",[],2),
          "human-paired":("human","human-pair",[],8),"human-single":("human","human-single",[],2),
          "human-failed-forward":("human","human-pair",["--set-as-failed","f"],2),
          "human-failed-reverse":("human","human-pair",["--set-as-failed","r"],2),
          "human-interleaved":("human","human-interleaved",["-p","--read-group",r"@RG\tID:ENCODE\tSM:GM12878"],2),
          "published-GEM-locus":("locus","locus-single",[],2)}

def run(argv,output,error):
    with output.open("wb") as dest,error.open("wb") as log:
        subprocess.run([str(s) for s in argv],stdout=dest,stderr=log,env=ENV,check=True)
def flags(path):
    count=collections.Counter();strand=collections.Counter()
    with path.open() as f:
        for line in f:
            if line.startswith("@"):continue
            r=line.rstrip("\n").split("\t");flag=int(r[1]);count["records"]+=1
            for bit,name in ((1,"paired"),(2,"proper"),(4,"unmapped"),(16,"reverse"),(64,"read1"),(128,"read2"),(256,"secondary"),(512,"qc_failed"),(2048,"supplementary")):
                if flag&bit:count[name]+=1
            if not flag&4:
                count["mapped"]+=1
                for item in r[11:]:
                    if item.startswith("YD:Z:"):strand[item[5:]]+=1
    return {"flags":dict(count),"mapped_YD":dict(strand)}

def main(work):
    for name,path in REFS.items():
        idx=work/"direct"/(name+"-index");idx.mkdir(parents=True,exist_ok=True)
        fasta=idx/"reference.fa"
        if not fasta.exists():shutil.copyfile(work/path,fasta)
        if not Path(str(fasta)+".bwameth.c2t.sa").is_file():
            run([PREFIX/"bwameth.py","index",fasta],idx/"index.out",idx/"index.log")
        assert all(Path(str(fasta)+".bwameth.c2t."+ext).stat().st_size>0 for ext in ("bwt","sa","ann","amb","pac"))
    with gzip.open(work/READS["human-pair"][0],"rb") as a,gzip.open(work/READS["human-pair"][1],"rb") as b,(work/"human/interleaved.fastq.gz").open("wb") as raw,gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as out:
        # Use complete original ENCODE records when the two headers satisfy the historical first-five-lines heuristic.
        for i in range(2000):
            r1=[a.readline() for _ in range(4)];r2=[b.readline() for _ in range(4)]
            assert r1[0].split(b" ")[0]==r2[0].split(b" ")[0],(r1[0],r2[0])
            out.writelines(r1+r2)
    for name,inputs in READS.items():
        out=work/"direct"/("c2t-"+name);out.mkdir(exist_ok=True)
        args=[str(work/f) for f in inputs]+([] if len(inputs)==2 else ["NA"])
        run([PREFIX/"bwameth.py","c2t",*args],out/"converted.fastq",out/"convert.log")
    def one(item):
        name,(ref,read,opts,threads)=item;out=work/"direct"/name;out.mkdir(exist_ok=True)
        reads=[work/f for f in READS[read]];idx=work/"direct"/(ref+"-index")/"reference.fa"
        run([PREFIX/"bwameth.py","--reference",idx,"--threads",threads,*opts,*reads],out/"alignment.sam",out/"align.log")
        assert (out/"alignment.sam").stat().st_size>0
        run([PREFIX/"samtools","sort","-O","BAM","-@",2,"-o",out/"alignment.bam",out/"alignment.sam"],out/"sort.out",out/"sort.log")
        report=flags(out/"alignment.sam")
        run([PREFIX/"samtools","flagstat",out/"alignment.bam"],out/"flagstat.txt",out/"flagstat.log")
        if name=="human-interleaved":assert "detected interleaved" in (out/"align.log").read_text()
        return name,report
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(one,PROFILES.items()))
    (work/"ORIGINAL-DIRECT.json").write_text(json.dumps({"status":"PASS","cases":results},indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
