"""Read a bounded prefix of the published, independent GM12878 GEM alignment."""
import gzip,json,os,subprocess,sys,urllib.request
from pathlib import Path
from original_install import sha
ACCESSION="ENCFF205TUV"
LIMIT=512
REF="https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=0;end=300000"
def main(work):
    dest=work/"human/locus";dest.mkdir(exist_ok=True)
    exp=json.loads((work/"human/experiment.json").read_text());bam=next(r for r in exp["files"] if r["accession"]==ACCESSION)
    assert bam["assembly"]=="GRCh38" and bam["biological_replicates"]==[2] and bam["file_format"]=="bam"
    url=bam["cloud_metadata"]["url"];prefix=work/"human/published.prefix"
    request=urllib.request.Request(url,headers={"Range":"bytes=0-4194303"})
    with urllib.request.urlopen(request,timeout=30) as response:
        assert response.status==206 and response.headers["Content-Range"].startswith("bytes 0-4194303/")
        partial=response.read();assert len(partial)==4194304
        prefix.write_bytes(partial)
    bindir=Path.home()/".local/opt/omicsmatic/bwa-meth/0.2.2/bin"
    tool=str(bindir/"samtools");env={**os.environ,"PATH":str(bindir)+":"+os.environ["PATH"]}
    h=subprocess.run([tool,"view","-H",str(prefix)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,check=True,env=env)
    assert "PN:gem-mapper" in h.stdout
    selected=[];seen=set()
    with (dest/"samtools.log").open("w") as log, subprocess.Popen([tool,"view",str(prefix)],stdout=subprocess.PIPE,stderr=log,text=True,env=env) as proc:
        try:
            for line in proc.stdout:
                row=line.rstrip("\n").split("\t");flags=int(row[1])
                if row[2]!="chr1" or int(row[4])<30 or flags & (4|256|2048) or row[0] in seen:continue
                if row[9]=="*" or len(row[9])!=len(row[10]) or len(row[9])<75 or "H" in row[5]:continue
                assert int(row[3])+len(row[9])<300000
                selected.append(row);seen.add(row[0])
                if len(selected)==LIMIT:break
        finally:
            proc.stdout.close();proc.wait()
    assert len(selected)==LIMIT
    with (dest/"gm12878-GEM.fastq.gz").open("wb") as f,gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as fq,(dest/"deposited.tsv").open("w") as truth:
        truth.write("query\tchr\tpos\treverse\tmapq\tcigar\n")
        for row in selected:
            rev=bool(int(row[1])&16);seq,qual=row[9:11]
            if rev:seq=seq.translate(str.maketrans("ACGTN","TGCAN"))[::-1];qual=qual[::-1]
            fq.write(f"@{row[0]}\n{seq}\n+\n{qual}\n".encode())
            truth.write("\t".join([row[0],row[2],row[3],str(int(rev)),row[4],row[5]])+"\n")
    with urllib.request.urlopen(REF,timeout=30) as res:genome=json.load(res)
    s=genome["dna"].upper();assert len(s)==300000
    with (dest/"chr1.fa").open("w") as out:
        out.write(">chr1\n");out.writelines(s[i:i+60]+"\n" for i in range(0,len(s),60))
    report={"accession":ACCESSION,"url":url,"source_md5":bam["md5sum"],"prefix_bytes":len(partial),"prefix_sha256":sha(prefix),
            "publisher_aligner":"GEM","selection":"First 512 distinct primary chr1 query names with MAPQ >=30, intact sequences and qualities of at least 75 bases and no hard clip in the first 4,194,304 published BAM bytes. Reads are put back in original sequencing orientation. These selected loci support a conditional cross-aligner comparison.",
            "reads":LIMIT,"read_sha256":sha(dest/"gm12878-GEM.fastq.gz"),"reference":{"url":REF,"bases":len(s),"sha256":sha(dest/"chr1.fa")},"source_interval":[min(int(r[3]) for r in selected),max(int(r[3]) for r in selected)],"original_reverse":sum(bool(int(r[1])&16) for r in selected)}
    (work/"ORIGINAL-LOCUS-REFERENCE.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
