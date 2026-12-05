"""Run the native command on source-coordinate cases and compare against genuine BSgenome 1.80.0."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def execute(work,jar,key):
    out=work/"native"/(key+".tsv")
    cmd=["java","-XX:ActiveProcessorCount=1","-Xmx512m","-jar",str(jar),"bsgenome","get-seq",
         "--fasta",str(work/"hg19.fa"),"--index",str(work/"hg19.fa.fai"),
         "--ranges",str(work/"cases"/(key+".tsv")),"--out",str(out)]
    p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    return {"exit":p.returncode,"log":p.stdout.strip()}


def audit_study(work):
    counts={"rows":0,"bases":0,"unknown_bases":0,"intervals_with_N":0,"published_gc_equal":0,
            "published_gc_different":0,"different_with_N":0}
    tol=0.000051
    with (work/"native/study.tsv").open() as seqs, gzip.open(work/"references/peaks.bed.gz","rt") as peaks:
        seqs=csv.DictReader(seqs,delimiter="\t")
        peaks=csv.DictReader(peaks,delimiter="\t")
        for seq,peak in itertools.zip_longest(seqs,peaks):
            if seq is None or peak is None:
                raise ValueError("Study peak count changed")
            fields=[seq[name] for name in ("name","chrom","start","end","strand")]
            if fields != [peak["Peak"],"chr"+peak["#Chr"],peak["Pos_Left"],peak["Pos_Right"],"*"]:
                raise ValueError("Native study row order or original coordinates changed")
            s=seq["sequence"]
            if len(s)!=int(seq["end"])-int(seq["start"])+1:
                raise ValueError("Incorrect sequence width")
            n=s.count("N")
            if sum(s.count(b) for b in "ACGT") + n != len(s):
                raise ValueError("Unexpected symbol in the genuine two-bit reference")
            mismatch=abs(100*(s.count("G")+s.count("C"))/len(s)-float(peak["GC"]))>tol
            counts["published_gc_different" if mismatch else "published_gc_equal"]+=1
            counts["different_with_N"]+=int(mismatch and n>0)
            counts["intervals_with_N"]+=n>0
            counts["unknown_bases"]+=n
            counts["bases"]+=len(s)
            counts["rows"]+=1
    if counts["rows"] != 277128:
        raise ValueError("Unmatched public peak-table row count")
    return counts


def qualify(work,jar,already_run_study):
    original=json.loads((work/"P139-ORIGINAL.json").read_text())
    cases=original["controls"]
    (work/"native").mkdir(exist_ok=True)
    # The study alone may have finished before the original edge cases were evaluated.
    # Accept an existing earlier run only on explicit request and after full byte comparison.
    if already_run_study:
        text=(work/"study-java.log").read_text()
        if "Wrote reference sequence for 277128 named ranges" not in text:
            raise ValueError("Missing earlier study-run completion")
        finished={"study":{"exit":0,"log":text.strip()}}
    else:
        finished={}
    pending=[k for k in cases if k not in finished]
    with ThreadPoolExecutor(max_workers=3) as pool:
        finished.update(zip(pending,pool.map(lambda k:execute(work,jar,k),pending)))
    records={}
    for key,ref in cases.items():
        output=work/"native"/(key+".tsv")
        control=work/"original"/(key+".tsv")
        run=finished[key]
        if ref["status"]=="complete":
            if run["exit"] or not output.is_file() or sha(output)!=sha(control):
                raise ValueError(f"Packaged output differs at {key}: {run}")
            records[key]={"status":"identical","exit":0,"rows":ref["rows"],"bases":ref["bases"],
                          "output_bytes":output.stat().st_size,"output_sha256":sha(output)}
        else:
            if run["exit"]!=2 or output.exists() or control.exists():
                raise ValueError(f"Unreportable case unexpectedly yielded results: {key}: {run}")
            records[key]={"status":"both rejected","exit":2,"source_error":ref["message"],"native_diagnostic":run["log"]}
    study=audit_study(work)
    source=original["study"]
    if study["bases"]!=source["genomic_bases"] or study["unknown_bases"]!=source["ambiguous_bases"] or study["published_gc_different"]!=source["closed_total"]["differences"] or study["published_gc_equal"]!=source["closed_total"]["matches"]:
        raise ValueError("Private study audit disagreed with the independent R calculation")
    return {"paper":"P139","primary_source":"https://doi.org/10.1038/s41588-024-01892-7",
            "provider":"BSgenome.Hsapiens.UCSC.hg19 1.4.3","jar_sha256":sha(jar),
            "full_fasta_sha256":sha(work/"hg19.fa"),"fai_sha256":sha(work/"hg19.fa.fai"),
            "ucsc_twoBitToFa_sha256":sha(work/"twoBitToFa"),
            "samtools":subprocess.check_output(["samtools","--version"],text=True,errors="replace").splitlines()[0],
            "original_receipt_sha256":sha(work/"P139-ORIGINAL.json"),"results":records,"study":study}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True);p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--earlier-study-run",action="store_true")
    a=p.parse_args();work=a.work.resolve()
    receipt=qualify(work,a.jar.resolve(),a.earlier_study_run)
    (work/"P139-ORIGINAL-VS-NATIVE.json").write_text(json.dumps(receipt,indent=2)+"\n")
