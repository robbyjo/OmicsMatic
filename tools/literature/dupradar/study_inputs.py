"""Restore four public control HeLa chr14 BAMs, matching GENCODE exons and independent Picard duplicate flags."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tarfile

BASE="https://bioconductor.org/packages/3.20/data/experiment/src/contrib/"
PKG="RNAseqData.HNRNPC.bam.chr14_0.44.0.tar.gz"
SOURCES={
    PKG:(BASE+PKG,"7d71105d04231c22f75d15aca90cf6d35c1b9ee2e45365396275ecb5503a19fa"),
    "gencode.v19.annotation.gtf.gz":("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz","9909e8123a40eca090c3f8e501633f7cc65cd6c4adb83b95009745eca3564d70"),
    "picard-3.2.0.jar":("https://github.com/broadinstitute/picard/releases/download/3.2.0/picard.jar","e258fa2e3f5fa61cd6799ec8e073f49a95fbdceaf163d8a60971b2619b86fa41"),
    "E-MTAB-1147.sdrf.txt":("https://www.ebi.ac.uk/biostudies/files/E-MTAB-1147/E-MTAB-1147.sdrf.txt","f81fc15823291651a916f9281c7567e537006cd860ce1e86f7d5854b41f2f260")
}
RUNS=[f"ERR{i}" for i in range(127306,127310)]
def sha(f):
    with f.open("rb") as handle:return hashlib.file_digest(handle,"sha256").hexdigest()

def prepare(stage):
    refs=stage/"refs"
    refs.mkdir(exist_ok=True,parents=True)
    raw=stage/"original-inputs"
    raw.mkdir(exist_ok=True)
    marked=stage/"marked";marked.mkdir(exist_ok=True)
    for name,(url,expected) in SOURCES.items():
        f=refs/name
        if not f.exists():subprocess.run(["curl","-fsSL","--retry","3","-o",str(f),url],check=True)
        assert sha(f)==expected,name
    with tarfile.open(refs/PKG) as archive:
        for run in RUNS:
            k="RNAseqData.HNRNPC.bam.chr14/inst/extdata/"+run+"_chr14.bam"
            with archive.extractfile(k) as src,(raw/(run+".bam")).open("wb") as out:
                import shutil
                shutil.copyfileobj(src,out)
    with gzip.open(refs/"gencode.v19.annotation.gtf.gz","rb") as src,(raw/"chr14.gtf").open("wb") as out:
        for row in src:
            if row.startswith(b"#") or row.startswith(b"chr14\t"):out.write(row)
    counts=0;genes=set()
    with (raw/"chr14.gtf").open("rb") as src:
        for row in src:
            if row.startswith(b"#"):continue
            v=row.split(b"\t")
            if v[2]==b"exon":counts+=1;genes.add(re.search(rb'gene_id "([^"]+)"',v[8])[1])
    with (refs/"E-MTAB-1147.sdrf.txt").open() as src:
        design={r["Comment[ENA_RUN]"]:r["Source Name"] for r in csv.DictReader(src,delimiter="\t") if r["Factor Value[RNAI]"]=="control"}
    assert sorted(design)==RUNS
    def mark(run):
        bam=raw/(run+".bam")
        head=subprocess.check_output(["samtools","view","-H",str(bam)]).decode()
        assert any("SN:chr14" in line and "LN:107349540" in line for line in head.splitlines())
        assert "TopHat" in head or "tophat" in head.lower()
        def num(path,flags=()):
            return int(subprocess.check_output(["samtools","view","-c",*flags,str(path)]))
        original_records=num(bam)
        original_flags=num(bam,["-f","1024"])
        # The public TopHat subset has no read-group header and uses accession.ordinal names.
        # MarkDuplicates needs a library group. Optical coordinates cannot be recovered from these names.
        grouped=raw/(run+".rg.bam")
        sample="control_rep1" if design[run].endswith("1") else "control_rep2"
        if not grouped.exists():
            subprocess.run(["samtools","addreplacerg","-r","ID:"+run,"-r","SM:"+sample,"-r","LB:"+run,
                "-r","PL:ILLUMINA","-o",str(grouped),str(bam)],check=True)
        assert num(grouped)==original_records and num(grouped,["-f","1024"])==original_flags
        target=marked/(run+".bam")
        metric=marked/(run+".metrics.txt")
        with (marked/(run+".log")).open("wb") as log:
            subprocess.run(["java","-Xmx1800m","-jar",str(refs/"picard-3.2.0.jar"),"MarkDuplicates",
                "I="+str(grouped),"O="+str(target),"M="+str(metric),"VALIDATION_STRINGENCY=SILENT","CREATE_INDEX=false","READ_NAME_REGEX=null"],
                stderr=log,stdout=log,check=True)
        assert num(target)==original_records
        dup=num(target,["-f","1024"])
        assert dup>original_flags
        lines=metric.read_text().splitlines()
        ix=next(i for i,s in enumerate(lines) if s.startswith("LIBRARY\t"))
        stats=dict(zip(lines[ix].split("\t"),lines[ix+1].split("\t")))
        return dict(run=run,condition=design[run],original_BAM_sha256=sha(bam),original_BAM_bytes=bam.stat().st_size,
                    marked_BAM_sha256=sha(target),total_records=original_records,source_duplicate_flag_records=original_flags,
                    optical_coordinate_status="Unavailable in original ENA accession.ordinal QNAMEs; Picard optical clustering disabled.",
                    newly_marked_duplicate_flag_records=dup-original_flags,marked_duplicate_flag_records=dup,
                    picard_report={k:stats[k] for k in ["UNPAIRED_READS_EXAMINED","READ_PAIRS_EXAMINED",
                        "UNPAIRED_READ_DUPLICATES","READ_PAIR_DUPLICATES","READ_PAIR_OPTICAL_DUPLICATES","PERCENT_DUPLICATION"]})
    with ThreadPoolExecutor(4) as pool:runs=list(pool.map(mark,RUNS))
    return dict(status="PASS",scope="Public hg19 TopHat2 chromosome-14 subsets of four control lanes from two HeLa biological replicates (E-MTAB-1147). Picard 3.2.0 provided duplicate flags independently of dupRadar.",
                sources={n:dict(url=u,sha256=h,bytes=(refs/n).stat().st_size) for n,(u,h) in SOURCES.items()},
                gtf=dict(build="GRCh37",release="GENCODE v19, Ensembl 74",sha256=sha(raw/"chr14.gtf"),exon_records=counts,unique_exonic_gene_IDs=len(genes)),
                runs=runs)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("stage",type=Path);args=a.parse_args()
    (args.stage/"STUDY-INPUTS.json").write_text(json.dumps(prepare(args.stage.resolve()),indent=2)+"\n")
