"""Map actual bounded P001 reads to the study's own released 21-nt-flanked ORFs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess


def run(stage, py2):
    root=stage.resolve()/"analysis";refs=stage.resolve()/"refs"
    source=json.loads((stage/"STUDY-RUN-SOURCES.json").read_bytes())
    rr=root/"rrna.fa"
    with gzip.open(refs/Path(source["rRNA_source"]).name,"rb") as handle, rr.open("wb") as target:
        keep=False;howmany=0
        for line in handle:
            if line.startswith(b">"):
                keep=b"gene_biotype:rRNA " in line or b"transcript_biotype:rRNA " in line
                howmany+=int(keep)
            if keep:target.write(line)
    assert howmany>0
    with (root/"rr-index.log").open("w") as log:
        subprocess.run(["bowtie-build",str(rr),str(root/"rr-index")],stdout=log,stderr=subprocess.STDOUT,check=True)
    annot={r["transcript"]:(int(r["l_utr5"])+1,int(r["l_utr5"])+int(r["l_cds"])) for r in csv.DictReader((root/"annotation.tsv").open(),delimiter="\t")}
    cut=root/"cutadapt-src";lib=next((cut/"build").glob("lib.*"));env=dict(os.environ,PYTHONPATH=str(lib))
    def process(entry):
        accession=entry["sample"];d=root/accession;d.mkdir(exist_ok=True)
        with (d/"cutadapt.log").open("w") as log:
            subprocess.run([str(py2),str(cut/"bin"/"cutadapt"),"-a","CTGTAGGCACCATCAAT","-o",str(d/"trimmed.fq"),str(refs/entry["local"])],
                           env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        too_short=Counter()
        with (d/"trimmed.fq").open("rb") as stream,(d/"end-trimmed.fq").open("wb") as out:
            for name in stream:
                seq,plus,qual=(stream.readline() for _ in range(3))
                assert len(seq)==len(qual) and seq.endswith(b"\n")
                if len(seq)-2<15:
                    too_short[max(0,len(seq)-2)]+=1;continue
                out.writelines((name,seq[1:],plus,qual[1:]))
        with (d/"rrna.log").open("w") as log:
            subprocess.run(["bowtie","--quiet","-p","2","-v","2","-k","1","--un",str(d/"non-rrna.fq"),
                            str(root/"rr-index"),str(d/"end-trimmed.fq"),os.devnull],stdout=log,stderr=subprocess.STDOUT,check=True)
        with (d/"bowtie.log").open("w") as log,(d/"align.sam").open("w") as sam:
            subprocess.run(["bowtie","-p","2","-y","-a","-m","1","-v","2","--norc","--best","--strata","--sam","--no-unal",
                            str(root/"reported-reference"),str(d/"non-rrna.fq")],stdout=sam,stderr=log,check=True)
        subprocess.run(["samtools","view","-b","-o",str(d/"align.bam"),str(d/"align.sam")],check=True)
        histogram=Counter(); flag_counts=Counter()
        with gzip.open(d/"reads.tsv.gz","wt") as f,(d/"align.sam").open() as sam:
            f.write("sample\ttranscript\tend5\tend3\tlength\tcds_start\tcds_stop\n")
            for line in sam:
                if line.startswith("@"):continue
                row=line.rstrip().split("\t")
                fl=int(row[1]); flag_counts[fl]+=1
                assert fl==0
                tx=row[2];p=int(row[3]);l=len(row[9])
                assert row[5]==str(l)+"M" and tx in annot
                s,t=annot[tx];f.write(f"{accession}\t{tx}\t{p}\t{p+l-1}\t{l}\t{s}\t{t}\n");histogram[l]+=1
        return dict(sample=accession,run=entry["run"],input=entry["first_complete_reads"],discarded_posttrim_below_declared_15nt_floor=dict(too_short),
                    non_rrna=sum(1 for _ in (d/"non-rrna.fq").open("rb"))//4,unique_matched=sum(histogram.values()),
                    measured_length_counts=dict(sorted(histogram.items())))
    with ThreadPoolExecutor(4) as pool: checks=list(pool.map(process,source["runs"]))
    with gzip.open(root/"reads.tsv.gz","wt") as out:
        out.write("sample\ttranscript\tend5\tend3\tlength\tcds_start\tcds_stop\n")
        for record in checks:
            with gzip.open(root/record["sample"]/"reads.tsv.gz","rt") as stream:
                next(stream);out.writelines(stream)
    report=dict(status="PASS",transcript_annotation_count=len(annot),reference="WBcel235 authors' 21-nt flanked ORF sequences from deposited codons.",
        adapter_removal="Published Cutadapt 1.4.2, exact disclosed 3' linker, followed by deterministic one-base 5' trimming of read and quality.",
        rrna="Ensembl release 114 WBcel235 annotated rRNA transcripts, Bowtie 1.3.1 unstranded <=2 mismatches. Study-specific rRNA list and its alignment parameters were not released.",
        prealignment_floor="15 nucleotides, a declared sensitivity below all 27–31 nucleotide plotted classes; the original aligner rejected unfiltered and then three-nucleotide reads under the selected alignment conditions.",
        rRNA_transcripts=howmany,transcript_alignment="bowtie 1.3.1 -y -a -m 1 -v 2 --norc --best --strata",sample_checks=checks)
    (stage/"STUDY-ALIGNMENTS.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--python2",type=Path,required=True);a=p.parse_args();run(a.stage,a.python2)
