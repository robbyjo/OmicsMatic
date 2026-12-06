"""Run complete fgbio stage chains using original JARs or the packaged study profiles.

The independently executed BWA and SAMtools operations are bridges for alignment and sorting.
P137 uses the 2.2.1 ZipperBams only as an explicit tag-preserving fixture bridge.
"""
import argparse
import gzip
from pathlib import Path
import subprocess


def invoke(argv, log, stdout=None):
    with log.open("ab") as stream:
        stream.write((" ".join(map(str,argv))+"\n").encode())
        subprocess.run(list(map(str,argv)),stdout=stdout or stream,stderr=stream,check=True)


def fixture(ref, path):
    """Construct neutral duplex templates from reference chr17 with the exact P036 read layout."""
    path.mkdir()
    rev=lambda s:s.translate(str.maketrans("ACGT","TGCA"))[::-1]
    ab=[("ACTGACGA","TGCATGCA",9,9,218),("CTAGTGAG","GATTACAT",8,7,334),
        ("TAGACTCA","CACGTGTA",4,3,200),("CGATAGTC","TTAGCGAC",1,1,215)]
    with gzip.open(path/"read1.fastq.gz","wt") as f1,gzip.open(path/"read2.fastq.gz","wt") as f2, gzip.open(path/"index.fastq.gz","wt") as idx:
        for i,(a,b,top,bottom,length) in enumerate(ab):
            start=8000000+i*5300
            seq="".join(subprocess.check_output(["samtools","faidx",str(ref),f"chr17:{start}-{start+length-1}"],text=True).splitlines()[1:]).upper()
            assert len(seq)==length and set(seq)<={"A","C","G","T"}
            ends=[seq[:142],rev(seq[-142:])]
            for strand,count in enumerate((top,bottom)):
                for k in range(count):
                    name=f"duplex-{i}-{strand}-{k:02d}"
                    for pos,f in enumerate((f1,f2)):
                        which=pos^strand
                        umi=(a,b)[which]
                        if i==0 and k==0 and pos==0 and strand==0: umi="T"+umi[1:]
                        read=umi+"A"+ends[which]
                        f.write(f"@{name}\n{read}\n+\n{'I'*len(read)}\n")
                    index=(a,b)[strand]
                    idx.write(f"@{name}\n{index}\n+\n{'I'*len(index)}\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profile",choices=("P036","P137"),required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--bwa",type=Path,required=True)
    p.add_argument("--jar-dir",type=Path,required=True)
    p.add_argument("--packaged",type=Path)
    p.add_argument("--read1",type=Path,required=True)
    p.add_argument("--read2",type=Path,required=True)
    p.add_argument("--read3",type=Path)
    p.add_argument("--rs1",required=True)
    p.add_argument("--rs2",required=True)
    p.add_argument("--rs3")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if (args.read3 is None)!=(args.rs3 is None):p.error("Supply both --read3 and --rs3 when using the index FASTQ.")
    out=args.out;out.mkdir();log=out/"commands.log"
    ref=args.reference.resolve()
    profile=args.profile
    fq=[args.read1.resolve(),args.read2.resolve()]+([args.read3.resolve()] if args.read3 else [])
    rs=[args.rs1,args.rs2]+([args.rs3] if args.rs3 else [])
    versions={"P036":"2.2.1","P137":"1.3.0"}
    stages={}
    def stage(label,operation,upstream,common,canonical,setting=None,toolprofile=None):
        selected=toolprofile or profile
        v=versions[selected]
        external=args.jar_dir.resolve()/v/f"fgbio-{v}.jar"
        outputdir=out/label
        product=outputdir/("metrics" if operation=="duplex-metrics" else "output.bam")
        if args.packaged and (selected==profile):
            invoke(["java","-jar",args.packaged,"fgbio",operation,"--profile",selected,"--jar",external,*canonical,"--out",outputdir],log)
        else:
            outputdir.mkdir()
            flags=setting or []
            argv=["java","-Xmx2g","-jar",external,*flags,upstream,*common,"--output",product]
            if operation=="group": argv+=["--family-size-histogram",outputdir/"family-size-histogram.txt"]
            invoke(argv,log)
        stages[label]=str(product)
        return product

    def align(label,bam):
        raw=out/(label+".ifq")
        with raw.open("wb") as fp:invoke(["samtools","fastq",bam],log,fp)
        target=out/(label+".sam")
        with target.open("wb") as fp:invoke([args.bwa,"mem","-p","-t","2","-K","150000000","-Y",ref,raw],log,fp)
        return target

    def sort(label,bam,kind):
        target=out/(label+".bam")
        invoke(["samtools","sort",*kind,"-@",2,"-o",target,bam],log)
        return target

    def zip_reads(label,ubam,kind):
        al=align(label,ubam)
        return stage(label,"zipper","ZipperBams",["--input",al,"--unmapped",ubam,"--ref",ref,"--tags-to-reverse","Consensus","--tags-to-revcomp","Consensus"],
                     ["--input",al,"--unmapped",ubam,"--reference",ref,"--zip-stage",kind],
                     ["--compression","0" if kind=="raw" else "1","--async-io=true"],toolprofile="P036")

    nm="qcontrol"
    fastcanon=[t for i,(path,structure) in enumerate(zip(fq,rs),1) for t in (f"--read{i}",path,f"--read-structure{i}",structure)]
    raw=stage("reads","fastq-to-bam","FastqToBam",["--input",*fq,"--read-structures",*rs,"--sample",nm,"--library","libA"],
              [*fastcanon,"--sample",nm,"--library","libA"],["--compression=1","--async-io=true"] if profile=="P036" else [])
    mapped=sort("template",zip_reads("raw-zip",raw,"raw"),["--template-coordinate"])
    grouped=stage("group","group","GroupReadsByUmi",["--input",mapped,"--strategy","paired" if profile=="P036" else "adjacency",
                  "--edits","1","--min-map-q","10" if profile=="P036" else "30"],["--input",mapped],
                  ["--compression=1","--async-io=true"] if profile=="P036" else [])
    if profile=="P036":
        stage("metrics","duplex-metrics","CollectDuplexSeqMetrics",["--input",grouped,"--duplex-umi-counts"],["--input",grouped])
        called=stage("called","call-duplex","CallDuplexConsensusReads",["--input",grouped,"--error-rate-pre-umi","45",
                     "--min-input-base-quality","20","--error-rate-post-umi","40","--threads","1","--min-reads","4","2","2",
                     "--max-reads-per-strand","1000000"],["--input",grouped,"--threads",1],["--async-io"])
        limits=["--min-reads","4","2","2","--max-read-error-rate","0.025","--max-base-error-rate","0.05","--min-mean-base-quality","50",
                "--min-base-quality","60","--max-no-call-fraction","0.2","--require-single-strand-agreement","true"]
    else:
        called=stage("called","call-molecular","CallMolecularConsensusReads",["--input",grouped,"--min-reads","1"],
                     ["--input",grouped,"--min-reads","1"])
        limits=["--min-reads","2","--min-base-quality","30","--max-read-error-rate","0.05","--max-base-error-rate","0.1","--max-no-call-fraction","0.2"]
    remapped=zip_reads("consensus-zip",called,"consensus")
    filtered=stage("filtered","filter-consensus","FilterConsensusReads",["--input",remapped,"--ref",ref,*limits],
                   ["--input",remapped,"--reference",ref])
    if profile=="P036":
        query=sort("queryname",filtered,["-n"])
        stage("clipped","clip","ClipBam",["--input",query,"--ref",ref,"--clipping-mode","Hard","--clip-overlapping-reads=true",
              "--read-one-five-prime","7","--read-two-five-prime","7","--sort-order","Coordinate"],["--input",query,"--reference",ref],["--async-io"])


if __name__=="__main__":
    main()
