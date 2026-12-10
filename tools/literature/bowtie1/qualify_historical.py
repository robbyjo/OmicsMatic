"""Verify the P124 Bowtie 1.0.0 flags on 50-bp reference-derived read pairs from public hg38 chr22."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def cmd(args,log):
    with log.open("wb") as f:
        r=subprocess.run([str(s) for s in args],stdout=f,stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"{args[0]} returned {r.returncode}; inspect {log}")


def reverse(s):
    return s.translate(str.maketrans("ACGT","TGCA"))[::-1]


def alter(s,n):
    chars=list(s)
    for i in (8,21,38)[:n]:
        chars[i]="CGTA"["ACGT".index(chars[i])]
    return "".join(chars)


def make_pairs(reference,out):
    assert sha(reference)=="ce3ee1ca39356238f7aee438a40a88b4f1b9d80b316b263e16fb12402212d10f"
    s="".join(l.strip().upper() for l in reference.read_text().splitlines() if not l.startswith(">"))
    assert len(s)==50818468
    pairs=[]
    for i in range(16000000,len(s)-180,151003):
        seq=s[i:i+180]
        if set(seq)-set("ACGT"):
            continue
        for n in range(4):
            pairs.append((f"chr22_{i}_m{n}",alter(seq[:50],n),reverse(seq[-50:])))
        pairs.append((f"chr22_{i}_rf",reverse(seq[-50:]),seq[:50]))
    for pos in (10857688,11120374,11777089):
        seq=s[pos:pos+180]
        assert s.find(seq,pos+1)>pos
        pairs.append((f"repeat_{pos}",seq[:50],reverse(seq[-50:])))
    pairs.append(("no_placement","N"*50,"N"*50))
    for mate in (1,2):
        with (out/f"r{mate}.fq").open("w") as f:
            for pair in pairs:
                print(f"@{pair[0]}/{mate}",pair[mate],"+","I"*50,sep="\n",file=f)
    return len(pairs)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","bin-dir","reference","direct-index","out"):
        p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir()
    assert "version 1.0.0" in subprocess.check_output([a.bin_dir/"bowtie","--version"]).decode()
    total=make_pairs(a.reference,a.out)
    wrapper=["java","-jar",a.jar,"bowtie1"]
    common=["--version","1.0.0","--bin-dir",a.bin_dir]
    build=a.out/"build"
    cmd(wrapper+["build-original",*common,"--reference",a.reference,"--out",build],a.out/"build.log")
    checks={}
    for suffix in (".1.ebwt",".2.ebwt",".3.ebwt",".4.ebwt",".rev.1.ebwt",".rev.2.ebwt"):
        orig=Path(str(a.direct_index)+suffix)
        target=build/("index"+suffix)
        assert sha(orig)==sha(target),suffix
        checks[suffix]=sha(target)
    inspect=a.out/"inspect"
    cmd(wrapper+["inspect-original",*common,"--index",build/"index","--out",inspect],a.out/"inspect.log")
    for name,arg in (("names.txt","-n"),("index-summary.tsv","-s"),("reference.fasta",None)):
        source=a.out/("direct-"+name)
        with source.open("wb") as f:
            subprocess.run([a.bin_dir/"bowtie-inspect",*([arg] if arg else []),a.direct_index],stdout=f,check=True)
        assert sha(source)==sha(inspect/name),name
    r1=a.out/"r1.fq";r2=a.out/"r2.fq"
    cmd([a.bin_dir/"bowtie","-S","-p","1","--seed","0","-v","2","--best","--strata","-m","1",
         "--un",a.out/"un.fastq","--max",a.out/"max.fastq",a.direct_index,"-1",r1,"-2",r2,a.out/"direct.sam"],
        a.out/"align.log")
    align=a.out/"align"
    cmd(wrapper+["align-original",*common,"--index",build/"index","--reads",r1,"--mates",r2,
        "--mismatches","2","--best","--strata","--suppress-over","1","--unaligned","--suppressed","--out",align],
        a.out/"package.log")

    def records(sam):
        return [l for l in sam.read_text().splitlines() if not l.startswith("@")]
    sam=records(a.out/"direct.sam")
    assert sam==records(align/"alignments.sam")
    hist=Counter()
    for line in sam:
        fields=line.split("\t")
        if not int(fields[1])&4:
            nm,=[t for t in fields[11:] if t.startswith("NM:i:")]
            hist[int(nm[5:])]+=1
            assert int(fields[1])&2 and fields[2]=="chr22" and fields[5]=="50M"
    assert {0,1,2}==set(hist)
    for side,orig in (("unaligned","un"),("suppressed","max")):
        for mate in (1,2):
            assert sha(align/f"{side}_{mate}.fastq")==sha(a.out/f"{orig}_{mate}.fastq")
    with (align/"summary.tsv").open() as f:
        row,=csv.DictReader(f,delimiter="\t")
    counts={k:int(v) for k,v in row.items()}
    assert counts["processed"]==total and counts["suppressed"]>=3 and counts["unaligned"]>0
    assert 2*counts["reported_alignments"]==sum(hist.values())
    result=dict(status="PASS",jar_sha256=sha(a.jar),source_commit="85fad1d77775e773611c3d16f3d1fb527c32f4b7",
                bowtie_version="1.0.0",reference_sha256=sha(a.reference),chromosome_bases=50818468,
                source_scope="Synthetic 2x50-bp pairs generated from a single public hg38 chromosome. No participant input.",
                study_flags=["-v","2","--best","--strata","-m","1"],counts=counts,mapped_mate_records_by_mismatches=hist,
                index_component_sha256=checks,identical_inspect_files=3,identical_paired_side_fastqs=4,
                all_ordered_sam_records_exact=True,ordered_sam_rows=len(sam),generated_fastq_sha256=[sha(r1),sha(r2)])
    (a.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print("All six indexes, all inspection files, ordered paired SAM and four side FASTQ streams match",counts)


if __name__=="__main__":
    main()
