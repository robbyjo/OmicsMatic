"""Replay original leeHom releases on measured archive-derived residuals and compare BAM/FASTQ output."""
import argparse,collections,concurrent.futures,gzip,hashlib,json,re,subprocess
from pathlib import Path
import pysam

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def fq(path):
    op=gzip.open if path.suffix==".gz" else open
    with op(path,"rb") as f:
        while h:=f.readline().rstrip():
            s=f.readline().rstrip();plus=f.readline().rstrip();q=f.readline().rstrip()
            assert h.startswith(b"@") and plus.startswith(b"+") and len(s)==len(q)>0
            yield re.sub(rb"/[12]$",b"",h[1:].split()[0]).decode(),s,q
def author_options(paper,profile,a):
    if paper=="P025":return ["--ancientdna"] if profile=="ancient" else []
    assert a["ancientdna"] and a["allowMissing"] and a["revision"]=="fa36f20cd8720ebb596c155a8ea1bdd716a7e69e"
    return [x for k in ["-f","-s","-c"] for x in (k,a[k])]+["--ancientdna","--allowMissing","-t","10"]
def bam_input(case,dest,reads,study):
    names={r[0] for r in reads[0]};assert len(names)==len(reads[0])
    located=collections.defaultdict(dict)
    if study=="P071":
        with pysam.AlignmentFile(case/"source-prefix.bam","rb",check_sq=False) as src:
            hdr=src.header
            for m in src:
                if m.query_name in names and m.is_paired and not (m.is_qcfail or m.is_duplicate or m.is_secondary or m.is_supplementary):
                    mate=0 if m.is_read1 else 1
                    assert mate not in located[m.query_name] and m.is_unmapped
                    located[m.query_name][mate]=m
    else:hdr=pysam.AlignmentHeader.from_dict({"HD":{"VN":"1.6","SO":"queryname"}})
    with pysam.AlignmentFile(dest,"wb",header=hdr) as out:
        for pair in zip(*reads):
            for i,(name,s,q) in enumerate(pair):
                if study=="P071":
                    rec=located[name][i];assert rec.query_sequence.encode()==s and bytes(v+33 for v in rec.query_qualities)==q
                else:
                    rec=pysam.AlignedSegment(hdr);rec.query_name=name;rec.flag=[77,141][i]
                    rec.query_sequence=s.decode();rec.query_qualities=[v-33 for v in q]
                out.write(rec)
def result_fastq(out):
    result={};counts={};streams=[("merged","reads.fq.gz"),("failed_merged","reads.fail.fq.gz"),("r1","reads_r1.fq.gz"),("r2","reads_r2.fq.gz"),("failed_r1","reads_r1.fail.fq.gz"),("failed_r2","reads_r2.fail.fq.gz")]
    for kind,n in streams:
        count=0
        for name,s,q in fq(out/n):
            assert (name,kind) not in result;result[(name,kind)]=(s,q);count+=1
        counts[kind]=count
    return result,counts
def result_bam(out):
    vals={}
    with pysam.AlignmentFile(out/"reads.bam","rb",check_sq=False) as bf:
        for r in bf:
            name=r.query_name
            k=("failed_" if r.is_qcfail else "")+("r1" if r.is_read1 else "r2" if r.is_read2 else "merged")
            assert (name,k) not in vals;vals[(name,k)]=(r.query_sequence.encode(),bytes(x+33 for x in r.query_qualities))
    return vals
def invoke(cmd,root):
    with (root/"run.log").open("xb") as fd:subprocess.run(cmd,check=True,stdout=fd,stderr=subprocess.STDOUT)
def run(root,case,src,profile,area="runs"):
    c=json.loads((case/"control.json").read_bytes());study=c["paper"];args=json.loads((case/"args.json").read_bytes())
    n=c["pairs"]
    if not n:return dict(status="SKIP",run=c["run"],paper=study,pairs=0,reason="No complete eligible mate pair in the source range.")
    dest=root/area/study/c["run"]/profile;dest.mkdir(parents=True,exist_ok=True)
    if (dest/"result.json").is_file():return json.loads((dest/"result.json").read_bytes())
    exe=src/("source/src/leeHom" if study=="P025" else "shimao/src/leeHomMulti")
    opts=author_options(study,profile,args)
    fo=dest/"fastq";bo=dest/"bam";fo.mkdir(exist_ok=False);bo.mkdir(exist_ok=False)
    reads=[list(fq(case/f"R{i}.fastq")) for i in [1,2]]
    assert [v[0] for v in reads[0]]==[v[0] for v in reads[1]] and len(reads[0])==n
    invoke([exe,*opts,"-fq1",case/"R1.fastq","-fq2",case/"R2.fastq","-fqo",fo/"reads","--log",fo/"stats.log"],fo)
    bam_input(case,bo/"input.bam",reads,study);invoke([exe,*opts,"--log",bo/"stats.log","-o",bo/"reads.bam",bo/"input.bam"],bo)
    fast,channels=result_fastq(fo);bam=result_bam(bo)
    keys_equal=fast.keys()==bam.keys();common=fast.keys()&bam.keys()
    diff_base=sum(a!=b for k in common for a,b in zip(fast[k][0],bam[k][0]))
    diff_qual=sum(a!=b for k in common for a,b in zip(fast[k][1],bam[k][1]))
    def tally(path):
        stats={}
        for ln in path.read_text().splitlines():
            m=re.fullmatch(r"([^\t]+?)(?:\s*:\s*|\s+)([0-9]+)\s*\t.*",ln)
            if m:stats[m[1].strip()]=int(m[2])
        assert len(stats)==7
        return stats
    counts=[tally(f/"stats.log") for f in [fo,bo]];ge30=sum(len(seq)>=30 for (i,k),(seq,q) in fast.items() if k=="merged")
    assert channels["r1"]==channels["r2"] and channels["failed_r1"]==channels["failed_r2"]
    assert n==sum(channels[k] for k in ["merged","failed_merged","r1","failed_r1"])
    out=dict(status="PASS",paper=study,run=c["run"],profile=profile,source_binary_sha256=sha(exe),pairs=n,channels=channels,
           merged_retained_ge30=ge30,reported_fastq=counts[0],reported_bam=counts[1],matching_output_channel_names=keys_equal,
           common_records=len(common),sequence_differences=diff_base,quality_differences=diff_qual,
           differing_lengths=sum(len(fast[k][0])!=len(bam[k][0]) for k in common))
    (dest/"result.json").write_text(json.dumps(out,indent=2)+"\n");return out
def main(root,src):
    jobs=[]
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        for case in sorted((root/"controls").glob("*/*")):
            for profile in (["paper-default","ancient"] if case.parent.name=="P025" else ["reported-command"]):
                jobs.append(pool.submit(run,root,case,src,profile))
        results=[f.result() for f in jobs]
    return dict(status="PASS",scope="Historical reprocessing of deposited paired residuals. P025 BAM mode reconstructs unaligned mate orientation. P071 BAM mode preserves the submitted unmapped mate records with their tags. Counters reflect each version's BAM/FASTQ behavior.",records=results)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("runtime",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();result=main(a.root,a.runtime)
    with a.out.open("x") as out:json.dump(result,out,indent=2);out.write("\n")
