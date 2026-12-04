"""Compare packaged historical alignments with direct Bowtie 2 on a public human read set."""
import argparse
import gzip
import hashlib
import itertools
import json
import subprocess
from pathlib import Path


def fastq_records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        while header := stream.readline():
            sequence, plus, quality = [stream.readline() for _ in range(3)]
            assert plus.startswith("+") and len(sequence) == len(quality)
            yield (header.rstrip(), sequence.rstrip(), quality.rstrip())


def sam_records(path):
    with path.open() as stream:
        return [line.rstrip("\n") for line in stream if not line.startswith("@")]


def run(command, log, expected=0):
    with log.open("wb") as stream:
        code = subprocess.run([str(v) for v in command], stdout=stream, stderr=subprocess.STDOUT).returncode
    if code != expected:
        raise RuntimeError(f"{log}: exit {code}, expected {expected}. {log.read_text()[-1200:]}")


def qualify(jar, runtimes, reference, new):
    new.mkdir(parents=True, exist_ok=False)
    raw = new / "X.fa"
    raw.write_bytes(gzip.decompress((reference / "X.fa.gz").read_bytes()))
    pairs = []
    for mate in [1, 2]:
        source = reference / f"ERR188383_chrX_{mate}.fastq.gz"
        reads = list(itertools.islice(fastq_records(source), 1024))
        assert len(reads) == 1024
        pairs.append(reads)
        data = "".join(f"{h}\n{s}\n+\n{q}\n" for h,s,q in reads).encode()
        (new / f"r{mate}.fq").write_bytes(data)
        (new / f"r{mate}.fq.gz").write_bytes(gzip.compress(data, mtime=0))
    assert all(a[0].split()[0] == b[0].split()[0] for a,b in zip(*pairs))
    base = ["java","-jar",jar,"read-align","--no-config"]
    result = {"jar_sha256": hashlib.sha256(jar.read_bytes()).hexdigest(), "read_pairs": len(pairs[0]), "runs": {}}
    versions = ("2.2.3","2.2.5","2.2.6","2.2.9","2.3.4.1","2.3.4.3","2.3.5","2.3.5.1",
                "2.4.1","2.4.2","2.4.4","2.4.5","2.5.1")
    tests = [
        ("2.2.3","cut-tag",["--preset","very-sensitive","--mixed","false","--discordant","false","--min-insert","10","--max-insert","700"],
         ["--end-to-end","--very-sensitive","--no-mixed","--no-discordant","-I","10","-X","700"]),
        ("2.2.5","literal-local",["--mode","local","--preset","very-sensitive","--preset-style","literal","--overlap","false","--mixed","false","--discordant","false","--min-insert","10","--max-insert","700"],
         ["--local","--very-sensitive","--no-overlap","--no-mixed","--no-discordant","-I","10","-X","700"]),
        ("2.2.9","fast-local",["--mode","local","--preset","fast"],["--local","--fast-local"]),
        ("2.3.5","mapped-only",["--omit-unaligned","true","--preset","very-sensitive","--mixed","false","--discordant","false","--min-insert","10","--max-insert","500"],
         ["--end-to-end","--very-sensitive","--no-unal","--no-mixed","--no-discordant","-I","10","-X","500"]),
        ("2.4.2","multiple",["--max-alignments","2","--threads","4"],["--end-to-end","--sensitive","-k","2"]),
        ("2.4.4","score",["--seed-length","30","--score-min","L,-0.6,-0.2","--preset","very-sensitive"],
         ["--end-to-end","--very-sensitive","-L","30","--score-min","L,-0.6,-0.2"]),
        ("2.5.1","soft-clips",["--mode","local","--preset","very-sensitive","--soft-clipped-unmapped-tlen","true","--dovetail","true","--min-insert","10","--max-insert","1000","--mixed","false","--discordant","false"],
         ["--local","--very-sensitive-local","--soft-clipped-unmapped-tlen","--dovetail","-I","10","-X","1000","--no-mixed","--no-discordant"]),
        ("2.5.1","ten-placements",["--preset","very-sensitive","--max-alignments","10","--mixed","false","--discordant","false","--max-insert","1000"],
         ["--end-to-end","--very-sensitive","-k","10","--no-mixed","--no-discordant","-X","1000"]),
        ("2.5.1","single-unmapped",["--unmapped-fastq","true"],["--end-to-end","--sensitive"]),
    ]
    for v in versions:
        home = runtimes / v
        index = new / ("index-"+v)
        common = ["--bowtie-home",home,"--bowtie-version",v]
        run(base+["--method","bowtie2-index",*common,"--reference",raw,"--out",index],new/(v+"-index.log"))
        direct_prefix = new / ("direct-index-"+v)
        run([home/"bowtie2-build-s","--wrapper","basic-0","-f",raw,direct_prefix],new/(v+"-direct-index.log"))
        for _,label,app,native in [(v,"baseline",["--unmapped-fastq","true"],["--end-to-end","--sensitive"])]+[t for t in tests if t[0]==v]:
            case=v+"-"+label
            out=new/case
            single=label=="single-unmapped"
            cli_reads=["--reads",new/"r1.fq.gz"]+([] if single else ["--reads2",new/"r2.fq.gz"])
            direct_reads=["-U",new/"r1.fq"] if single else ["-1",new/"r1.fq","-2",new/"r2.fq"]
            run(base+["--method","bowtie2",*common,"--index",index,*cli_reads,"--sample","ERR188383",*app,"--out",out],new/(case+".log"))
            direct_sam=new/(case+"-direct.sam")
            run([home/"bowtie2-align-s","--wrapper","basic-0","-x",direct_prefix,"-q","--reorder","--phred33","-p","4" if label=="multiple" else "1","--seed","1",*native,"--rg-id","JL1","--rg","SM:ERR188383","--rg","PL:ILLUMINA",*direct_reads,"-S",direct_sam],new/(case+"-direct.log"))
            expected=sam_records(direct_sam)
            observed=sam_records(out/"alignment.sam")
            assert observed==expected,(case,"SAM differs")
            fields=[line.split("\t") for line in expected]
            flags=[int(row[1]) for row in fields]
            rec=dict(records=len(flags),mapped=sum(not (f&4) for f in flags),secondary=sum(bool(f&256) for f in flags),direct_records_exact=True)
            if "--unmapped-fastq" in app:
                for i,reads in enumerate(pairs[:1] if single else pairs):
                    primary=[row for row,f in zip(fields,flags) if not (f&0x900) and (single or f & (64 if i==0 else 128))]
                    assert len(primary)==len(reads)
                    assert all(row[0]==read[0].split()[0][1:] for row,read in zip(primary,reads))
                    expected_reads=[read for row,read in zip(primary,reads) if int(row[1])&4]
                    assert expected_reads and list(fastq_records(out/f"unmapped-{i+1}.fastq.gz"))==expected_reads
                    rec[f"unmapped_fastq_{i+1}"]=len(expected_reads)
            if label in ("multiple","ten-placements"):assert rec["secondary"]>0
            if label=="mapped-only":assert rec["mapped"]==len(flags) and len(flags)<2048
            result["runs"][case]=rec
            print(case,rec,flush=True)
    for name,requested,home,idx,code in [
        ("wrong-runtime","2.4.1",runtimes/"2.5.1",None,3),
        ("absent-runtime","2.5.1",new/"absent",None,3),
        ("cross-version-index","2.5.1",runtimes/"2.5.1",new/"index-2.4.2",2)]:
        out=new/name
        op=["--method","bowtie2-index","--reference",raw] if idx is None else ["--method","bowtie2","--index",idx,"--reads",new/"r1.fq.gz","--sample","ERR188383"]
        run(base+op+["--bowtie-home",home,"--bowtie-version",requested,"--out",out],new/(name+".log"),code)
        assert (out/"WARNINGS.md").is_file() and not (out/"results.tsv").exists()
        result.setdefault("controls",{})[name]=code
    (new/"QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","runtimes","reference","new"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    qualify(*(getattr(args,key).resolve() for key in ("jar","runtimes","reference","new")))
