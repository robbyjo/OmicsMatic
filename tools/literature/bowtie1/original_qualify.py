#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the installed Bowtie 1.3.1 public operations on measured worm reads and discriminating controls."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess


def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def run(cmd,cwd,log,out=None):
    with log.open("wb") as err,(out or log.with_suffix(".stdout")).open("wb") as dest:
        return subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=dest,stderr=err).returncode


def prepare(root,ncrna,reads):
    assert sha(ncrna)=="851173a48dd5226a7264ddd6946cd0e21b3c4bb9d6d9ddf876f69e7e9f2bcf39"
    assert sha(reads)=="064fe887d21e95a420a0f61dd080c3c44800a9e826810c5082b2aa62d9a05806"
    data=root/"inputs";data.mkdir()
    with gzip.open(ncrna,"rt") as inp,(data/"rRNA.fa").open("w") as f:
        keep=False;references=0
        for line in inp:
            if line.startswith(">"):keep="gene_biotype:rRNA " in line;references+=int(keep)
            if keep:f.write(line)
    assert references==22
    with gzip.open(reads,"rt") as inp,(data/"measured.fastq").open("w") as f:
        for i in range(20000):
            name,seq,plus,quality=[inp.readline().strip() for _ in range(4)]
            assert name.startswith("@") and plus.startswith("+") and len(seq)==len(quality)>=26
            f.write(f"{name}\n{seq[:26]}\n{plus}\n{quality[:26]}\n")
    one="ACTGCGACCTGTTGCAACCGGTAGTCATGAACCGTTGCACGTTGATTAGCCATAGTGGCCCGCGATTAGACTGATGTACG"
    two="ACTGCGACCTGTTGCAACCGGTAGTACACACACATTTTTATATGATACCCAGTCG"
    (data/"one.fa").write_text(">one\n"+one+"\n")
    (data/"two.fa").write_text(">two\n"+two+"\n")
    single=[("unique",one[51:73]),("tie",one[:20]),("none","TTTTCCCCGGGGAAAACCCC")]
    def fq(name,rows):
        with (data/name).open("w") as out:
            for key,s,q in rows:out.write(f"@{key}\n{s}\n+\n{q}\n")
    fq("fixed.fastq",[(k,s,"I"*len(s)) for k,s in single])
    (data/"fixed.fasta").write_text("".join(f">{k}\n{s}\n" for k,s in single))
    varied=one[22:46];ix=20
    var=varied[:ix]+("C" if varied[ix]=="A" else "A")+varied[ix+1:]
    fq("quality.fastq",[("low",var,"I"*ix+"!"+"I"*(len(var)-ix-1)),("high",var,"I"*len(var))])
    rc=lambda s:s.translate(str.maketrans("ACGT","TGCA"))[::-1]
    fq("mate1.fastq",[("pair1/1",one[22:42],"I"*20),("pair2/1","TTTTCCCCGGGGAAAACCCC","I"*20)])
    fq("mate2.fastq",[("pair1/2",rc(one[51:71]),"I"*20),("pair2/2","TTTTCCCCGGGGAAAACCCC","I"*20)])
    (data/"empty.fastq").write_bytes(b"")
    for name in ("two.fa","fixed.fastq","empty.fastq"):
        (data/(name+".gz")).write_bytes(gzip.compress((data/name).read_bytes(),mtime=0))
    return data


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("ncrna","reads","bin-dir","jar","out"):p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    root=a.out.resolve();root.mkdir(parents=True,exist_ok=False)
    data=prepare(root,a.ncrna,a.reads);bin_dir=a.bin_dir.resolve();jar=a.jar.resolve()
    partials=("1","2","3","4","rev.1","rev.2")
    def app(op,flags,out):
        return run(["java","-jar",jar,"bowtie1",op,"--bin-dir",bin_dir,*flags,"--out",out],root,root/(out.name+".cli-log"))
    builds=[]
    for label,refs,large in [("worm",["rRNA.fa"],False),("small",["one.fa","two.fa"],False),("large",["one.fa","two.fa"],True)]:
        direct=root/("index-direct-"+label);direct.mkdir();pack=root/("index-package-"+label)
        size=["--large-index"] if large else []
        rawprefix=direct/"index";prefix=pack/"index"
        cmd=[bin_dir/"bowtie-build","--threads","1","--seed","0",*size,",".join(str(data/f) for f in refs),rawprefix]
        assert run(cmd,root,root/(label+".build.log"))==0
        options=[]
        for f in refs:options+=["--reference",data/(f+".gz" if f=="two.fa" else f)]
        assert app("build-original",options+size,pack)==0
        comp={}
        for part in partials:
            ext="ebwtl" if large else "ebwt"
            x=Path(f"{rawprefix}.{part}.{ext}");y=Path(f"{prefix}.{part}.{ext}")
            assert sha(x)==sha(y);comp[x.name]=sha(x)
        inspect=root/("inspect-"+label)
        assert app("inspect-original",["--index",prefix,*size],inspect)==0
        inspected={}
        for flags,name in [([],"reference.fasta"),(["-n"],"names.txt"),(["-s"],"index-summary.tsv")]:
            original=direct/name
            assert run([bin_dir/"bowtie-inspect",*size,*flags,rawprefix],root,root/(label+"-"+name+".log"),original)==0
            assert sha(original)==sha(inspect/name)
            inspected[name]=sha(original)
        builds.append(dict(case=label,index_components=comp,original_inspection=inspected,index_bytes_equal=True,inspect_bytes_equal=True))
    cases=[
        ("measured-v2","worm","measured.fastq","fastq",["--mismatches","2","--report","all","--suppress-over","1","--best","--strata"],["-v","2","-a","-m","1","--best","--strata"],True,False),
        ("low-vs-high-quality","small","quality.fastq","fastq",["--seed-mismatches","0","--seed-length","12","--max-quality-sum","10","--quality","phred33","--strand","forward"],["-n","0","-l","12","-e","10","--phred33-quals","--norc","-k","1"],True,False),
        ("all-fasta","small","fixed.fasta","fasta",["--mismatches","0","--report","all","--no-unaligned-sam"],["-v","0","-a","--no-unal"],True,False),
        ("suppress-in-un","small","fixed.fastq.gz","fastq",["--mismatches","0","--report","all","--suppress-over","1","--try-hard","--best","--strata"],["-v","0","-a","-m","1","-y","--best","--strata"],False,False),
        ("sample-over","large","fixed.fastq","fastq",["--mismatches","0","--report","all","--sample-over","1","--best","--strata"],["-v","0","-a","-M","1","--best","--strata"],True,False),
        ("paired","small","mate1.fastq","fastq",["--mismatches","0","--report","all","--orientation","fr","--min-insert","0","--max-insert","120"],["-v","0","-a","--fr","-I","0","-X","120"],True,True),
        ("empty-fastq","small","empty.fastq.gz","fastq",["--mismatches","0","--suppress-over","1","--report","all","--best","--strata","--no-unaligned-sam"],["-v","0","-m","1","-a","--best","--strata","--no-unal"],True,False)]
    results=[]
    for label,index,filename,fmt,options,flags,with_max,paired in cases:
        raw=root/("direct-"+label);raw.mkdir();pack=root/("package-"+label)
        rp=root/("index-direct-"+index)/"index";pp=root/("index-package-"+index)/"index"
        inp=data/filename
        # Avoid the vendor gzip wrapper writing adjacent to an input; compare its exact decompressed data.
        plain=data/(filename[:-3] if filename.endswith(".gz") else filename)
        mode="-f" if fmt=="fasta" or label=="empty-fastq" else "-q"
        mates=[data/"mate2.fastq"] if paired else []
        decl=["--reads",inp,"--format",fmt,"--index",pp,"--unaligned","--aligned",*options]
        if mates:decl+=["--mates",mates[0]]
        side=[("unaligned","--un"),("aligned","--al")]
        if with_max:side.append(("suppressed","--max"));decl.append("--suppressed")
        rawflags=[]
        for n,f in side:rawflags.extend([f,n+"."+fmt])
        cmd=[bin_dir/"bowtie","-S","-p","1","--seed","0",*flags,*rawflags,mode,"-x",rp]
        cmd+=["-1",plain,"-2",mates[0]] if paired else [plain]
        assert run(cmd,raw,raw/"original.log",raw/"alignments.sam")==0
        assert app("align-original",decl,pack)==0,label
        # Dataset paths, staging filenames and CLI spelling differ in the original @PG command-line field.
        def sam_records(path):
            with path.open("rb") as stream:
                return [line if not line.startswith(b"@PG\t") else b"\t".join(f for f in line.rstrip().split(b"\t") if not f.startswith(b"CL:"))+b"\n" for line in stream]
        first=sam_records(raw/"alignments.sam");second=sam_records(pack/"alignments.sam")
        assert first==second,label
        sidefiles={}
        for n,_ in side:
            names=[f"{n}_{i}.{fmt}" for i in (1,2)] if mates else [f"{n}.{fmt}"]
            for name in names:
                original=raw/name;wrapped=pack/name
                assert wrapped.read_bytes()==(original.read_bytes() if original.exists() else b""),(label,name)
                sidefiles[name]={"sha256":sha(wrapped),"original_created_file":original.exists(),"bytes":wrapped.stat().st_size}
        with (pack/"summary.tsv").open() as f:counts={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
        prov=json.loads((pack/"source.json").read_text())
        assert counts==prov["template_counts"]
        if label=="measured-v2":assert tuple(counts.values())==(20000,15075,4925,9971,5104,5104)
        if label=="low-vs-high-quality":assert (counts["aligned"],counts["unaligned"])==(1,1)
        if label=="paired":assert counts["processed"]==2 and counts["aligned"]==1 and prov["mapped_sam_records"]==2
        if label=="suppress-in-un":assert counts["suppressed"]==1 and "over-limit" in (pack/"WARNINGS.md").read_text()
        if label=="empty-fastq":assert not any(counts.values()) and prov["original_input_mode"]=="fasta"
        if label=="sample-over":assert prov["sampled_over_limit"]==1
        results.append(dict(case=label,**counts,sampled_over_limit=prov["sampled_over_limit"],
                            compared_sam_records_including_headers=len(first),sam_normalized_sha256=hashlib.sha256(b"".join(first)).hexdigest(),
                            mapped_sam_records=prov["mapped_sam_records"],unmapped_sam_records=prov["unmapped_sam_records"],
                            original_side_files=sidefiles))
    negatives=[]
    prefix=root/"index-package-small/index"
    fragment=root/"incomplete.1.ebwt";shutil.copyfile(Path(str(prefix)+".1.ebwt"),fragment)
    malformed=data/"truncated.fastq";malformed.write_text("@x\nACGT\n+\n!!\n")
    low_bam=data/"fixed.fastq"
    for label,op,flags,code,phrase in [
        ("missing-index","inspect-original",["--index",root/"absent-prefix"],3,"no bowtie 1 index"),
        ("partial-index","inspect-original",["--index",root/"incomplete"],2,"incomplete"),
        ("incompatible-modes","align-original",["--index",prefix,"--reads",low_bam,"--mismatches","0","--seed-length","15"],2,"seed-mode"),
        ("truncated-fastq","align-original",["--index",prefix,"--reads",malformed],2,"truncated"),
        ("unequal-mates","align-original",["--index",prefix,"--reads",low_bam,"--mates",data/"mate2.fastq"],2,"different numbers"),
        ("version-mismatch","inspect-original",["--index",prefix,"--version","1.0.0"],3,"expected bowtie-inspect version 1.0.0")]:
        dest=root/label
        assert app(op,flags,dest)==code,label
        warning=(dest/"WARNINGS.md").read_text().lower()
        assert phrase in warning and not (dest/"alignments.sam").exists() and not (dest/"reference.fasta").exists(),(label,warning)
        negatives.append(dict(case=label,exit=code,warning_marker=phrase,partial_scientific_outputs=False))
    receipt={"version":"1.3.1","jar_sha256":sha(jar),"study_scope":"20,000 measured SRR28617924 26-nt prefixes against all 22 annotated WBcel235 rRNA transcripts. Separate from the paper's full read-processing replay.",
             "build_inspect":builds,"alignments":results,"negative_controls":negatives,
             "source_data":{"complete_ncrna_sha256":sha(a.ncrna),"complete_500000_reads_sha256":sha(a.reads),
                            "rRNA_fasta_sha256":sha(data/"rRNA.fa"),"measured_20000_prefixes_sha256":sha(data/"measured.fastq")},
             "comparison_scope":"Original/packaged index components, full FASTA/names/index summary files and requested side reads checked byte-for-byte. All SAM fields and tags compared in order; only the command-line field on the header @PG line is ignored."}
    (root/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS",len(builds),"build/inspect pairs;",len(results),"alignment pairs;",len(negatives),"negative controls")


if __name__=="__main__":main()
