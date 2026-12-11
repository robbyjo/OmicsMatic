"""Compare original DRAGMAP and the OmicsMatic CLI on the NA12878 chr20 benchmark.

Input archive is the generation-pinned GATK study reference (ORIGINAL-REFERENCES.json).
A fresh output directory is required. The pre-existing reference archive stays intact.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, log, expected=0):
    with log.open("xb") as f:
        result = subprocess.run(command, stdout=f, stderr=subprocess.STDOUT, timeout=1800)
    if result.returncode != expected:
        raise RuntimeError(f"{command[0]} exited {result.returncode}, expected {expected}. Inspect {log}")


def inputs(archive, work):
    if sha(archive) != "e76f7755adc6e0bcc292784ea03aac9cf8397dbcb946b0b0e35b285ed8cf5371":
        raise ValueError("Restore the pinned study reference archive")
    wanted = {"NA12878.bam": "f378dd1f41f642d5214a294a4a1c67aa8ffb3657f02be13d9f20f5d665e78be2",
              "b37-20-21.fa.gz": "fd30f8fab9d4081e0fe150b310cb5f74d0d05b5aa0230e328dc51ddf0b0caf2f"}
    with tarfile.open(archive) as tf:
        for member in tf.getmembers():
            name = Path(member.name).name
            if member.isfile() and name in wanted:
                dest = work / name
                if dest.exists(): raise ValueError("Duplicate " + name)
                dest.write_bytes(tf.extractfile(member).read())
                if sha(dest) != wanted[name]: raise ValueError("Changed " + name)
    reference = work / "region.fa"
    with gzip.open(work / "b37-20-21.fa.gz", "rt") as src, reference.open("w") as out:
        if next(src).split()[0] != ">20": raise ValueError("Unexpected chromosome order")
        out.write(">20\n")
        remaining = 2000000
        for line in src:
            if line.startswith(">"): break
            sequence = line.strip()[:remaining]
            out.write(sequence + "\n")
            remaining -= len(sequence)
            if not remaining: break
        if remaining: raise ValueError("Incomplete chr20 reference")
    names = work / "qnames.bam"
    bam = work / "NA12878.bam"
    run(["samtools", "sort", "-n", "-o", names, bam], work/"sort.log")
    r1, r2, singleton = (work/x for x in ("r1.fq","r2.fq","single.fq"))
    run(["samtools","fastq","-n","-1",r1,"-2",r2,"-s",singleton,"-0","/dev/null",names],work/"fastq.log")
    return reference, bam, r1, r2, singleton


def alignment_rows(text):
    return [line.split("\t") for line in text.splitlines() if not line.startswith("@")]


def compare_report(source, original, packaged, mode):
    lines1, lines2 = (p.read_text().splitlines() for p in (original,packaged))
    # The original program records its invocation (including differing output directory) in @PG:CL.
    def normalized(line):
        if not line.startswith("@PG\t"): return line
        return "\t".join(x for x in line.split("\t") if not x.startswith("CL:"))
    assert [normalized(l) for l in lines1] == [normalized(l) for l in lines2]
    rows=alignment_rows("\n".join(lines1))
    def key(r): return r[0], (int(r[1])&0xc0 if mode=="paired" else 0)
    lookup={}
    for r in source:
        if int(r[1]) & 0x900: continue
        if mode=="single":
            lookup.setdefault(key(r),[]).append(r)
        else: lookup[key(r)]=[r]
    counts=Counter()
    for r in rows:
        flags=int(r[1])
        if flags & 0x900: continue
        old, = lookup[key(r)]
        counts["primary"]+=1
        if flags & 4: continue
        counts["primary_mapped"]+=1
        if int(old[1])&4: continue
        counts["both_mapped"]+=1
        if (r[2],r[3],flags&16)==(old[2],old[3],int(old[1])&16):
            counts["same_chromosome_position_strand"]+=1
            if r[5]==old[5]: counts["also_same_cigar"]+=1
    stats=json.loads(subprocess.check_output(["samtools","flagstat","-O","json",packaged]))["QC-passed reads"]
    assert stats["primary"]==counts["primary"] and stats["primary mapped"]==counts["primary_mapped"]
    summary=(packaged.parent / "alignment-summary.tsv").read_text().splitlines()
    cols,row=summary[0].split("\t"),summary[1].split("\t")
    summary=dict(zip(cols,map(int,row),strict=True))
    assert summary["primary_reads"]==stats["primary"] and summary["primary_mapped"]==stats["primary mapped"]
    assert summary["secondary_supplementary"]==len(rows)-stats["primary"]
    companion={}
    for f in original.parent.glob("alignment.*"):
        if f.suffix==".sam": continue
        other=packaged.parent/f.name
        item=dict(original_sha256=sha(f),packaged_sha256=sha(other))
        if f.name.endswith(".mapping_metrics.csv"):
            # Throughput measures wall-clock speed. Compare its label, units, and presence;
            # all the remaining per-read, alignment and insert-size statistics must be identical.
            name="MAPPING/ALIGNING SUMMARY,,DRAGEN mapping rate [thousand reads/second],"
            x,y=(t.read_text().splitlines() for t in (f,other))
            def metric(lines):
                rate,=(s for s in lines if s.startswith(name))
                return float(rate[len(name):]), [s for s in lines if not s.startswith(name)]
            a,ma=metric(x); b,mb=metric(y)
            assert a>=0 and b>=0 and ma==mb
            item.update(matched_scientific_rows=len(ma),original_thousand_reads_per_second=a,packaged_thousand_reads_per_second=b)
        else:
            assert f.read_bytes()==other.read_bytes()
        companion[f.name]=item
    return dict(rows=len(rows),companion=companion,normalized_sam_sha256=hashlib.sha256(("\n".join(normalized(x) for x in lines2)+"\n").encode()).hexdigest(),
                original_program_header=next(normalized(x) for x in lines2 if x.startswith("@PG\t")),
                summary=summary,comparison_with_input_bam=dict(counts),samtools=stats)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ["mapper","archive","jar","out"]:parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--java",default="java")
    a=parser.parse_args()
    mapper,archive,jar,work=(x.resolve() for x in (a.mapper,a.archive,a.jar,a.out))
    work.mkdir(parents=True,exist_ok=False)
    fasta,bam,r1,r2,single=inputs(archive,work)
    idx=work/"direct-index";idx.mkdir()
    package=[a.java,"-jar",jar,"dragen"]
    def operation(name,flags,out):
        run([*package,name,*flags,"--executable",mapper,"--threads","2","--out",out,"--no-config","--no-log"],work/(out.name+".log"))
    run([mapper,"--build-hash-table","true","--ht-reference",fasta,"--output-directory",idx,"--ht-num-threads","2"],work/"direct-index.log")
    wrapped=work/"packaged-index"
    operation("dragmap-index",["--fasta",fasta],wrapped)
    index_hash={}
    for name in ["reference.bin","ref_index.bin","hash_table.cmp","repeat_mask.bin","str_table.bin"]:
        h=sha(idx/name);assert h==sha(wrapped/"index"/name)
        index_hash[name]=h
    source=alignment_rows(subprocess.check_output(["samtools","view",bam]).decode())
    cases={}
    for mode,left,right in [("paired",r1,r2),("single",single,None)]:
        direct=work/("direct-"+mode);direct.mkdir()
        dest=work/("wrapped-"+mode)
        run([mapper,"-r",idx,"-1",left,*(["-2",right] if right else []),"--RGSM","NA12878","--RGID","CEU",
             "--output-directory",direct,"--output-file-prefix","alignment","--num-threads","2","--preserve-map-align-order","true"],work/(direct.name+".log"))
        operation("dragmap-align",["--reference",wrapped/"index","--read1",left,*(["--read2",right] if right else []),
                                 "--sample","NA12878","--read-group","CEU"],dest)
        cases[mode]=compare_report(source,direct/"alignment.sam",dest/"alignment.sam",mode)
    result=dict(mapper_source="https://github.com/Illumina/DRAGMAP/tree/2e0ec6856bf88f869e89283b650ada53bac75d80",
                mapper_version=subprocess.check_output([mapper,"--version"]).decode().strip(),mapper_sha256=sha(mapper),jar_sha256=sha(jar),
                samtools_version=subprocess.check_output(["samtools","--version"]).decode(errors="replace").splitlines()[0],
                input_archive_sha256=sha(archive),source_bam_rows=len(source),reference="GRCh37 chromosome 20, positions 1 to 2,000,000",
                input_sha256={p.name:sha(p) for p in [fasta,bam,r1,r2,single]},matching_index_payloads=index_hash,cases=cases)
    (work/"qualified.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__": main()
