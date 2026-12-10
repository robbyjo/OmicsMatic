"""Join real technical ATAC barcodes to the released pseudobulk labels and mark duplicate pairs within nuclei."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import pysam


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","labels","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(exist_ok=False)
    def rows(path):return csv.DictReader(path,delimiter="\t")
    with a.labels.open() as f:nuclei={r["CB"]:(r["demuxlet_sample_id"],r["celltype_dXRNA_res.0.25_harmony"]) for r in rows(f)}
    with gzip.open(a.root/"public/well1_per_barcode_metrics.csv.gz","rt") as f:
        translate={r["atac_barcode"].split("-")[0]:r["barcode"] for r in csv.DictReader(f)}
    t=str.maketrans("ACGTN","TGCAN");groups=sorted(set(nuclei.values()));donors=sorted({d for d,c in groups})
    library={(d,c):f"D{donors.index(d)+1:02d}_"+c.replace(" ","-") for d,c in groups}
    counts=Counter();spots=[None];reads=[gzip.open(a.root/f"fastq/mate{i}.fastq.gz","rt") for i in (1,2)]
    with gzip.open(a.root/"sratools/spots.private.tsv.gz","rt") as stream:
        for index,line in enumerate(stream,1):
            seq,starts,lens=line.rstrip().split("\t")
            assert starts=="0, 8, 58, 82" and lens=="8, 50, 24, 49"
            for file,observed in zip(reads,(seq[8:58],seq[82:131])):
                ident=file.readline().split(maxsplit=1)[0]
                assert ident==f"@SRR33538858.{index}" and file.readline().strip()==observed
                file.readline();file.readline()
            raw=seq[66:82].translate(t)[::-1]
            barcode=translate.get(raw);group=nuclei.get(barcode)
            counts["spot_count"]+=1;counts["exact_cellranger_atac_barcode"]+=barcode is not None
            counts["labelled_spots"]+=group is not None
            spots.append((barcode,library[group]) if group is not None else None)
    for f in reads:assert f.readline()=="";f.close()
    assert len(spots)==1000001
    tagged=a.out/"barcoded.bam"
    with pysam.AlignmentFile(a.root/"bam/sorted.bam","rb") as bam,pysam.AlignmentFile(tagged,"wb",template=bam) as output:
        for record in bam:
            spot=spots[int(record.query_name.split(".")[-1])]
            if spot is None:continue
            cb,case=spot
            record.set_tag("CB",cb);record.set_tag("ZL",case)
            output.write(record);counts["labelled_alignment_records"]+=1
    marked=a.out/"marked.bam"
    with (a.out/"markdup.log").open("w") as log:
        subprocess.run(["samtools","markdup","--barcode-tag","CB","-s","-@", "3",tagged,marked],stderr=log,check=True)
    totals=Counter()
    channels={}
    with pysam.AlignmentFile(marked,"rb") as bam:
        try:
            for record in bam:
                if record.flag&1024:counts["within_nucleus_duplicate_alignments"]+=1
                if record.flag&3!=3 or record.flag&3340 or record.mapping_quality<30:continue
                if record.reference_name not in {f"chr{i}" for i in range(1,23)}|{"chrX","chrY"}:continue
                case=record.get_tag("ZL")
                if case not in channels:channels[case]=pysam.AlignmentFile(a.out/(case+".bam"),"wb",template=bam)
                channels[case].write(record);totals[case]+=1
        finally:
            for channel in channels.values():channel.close()
    for case in sorted(totals):pysam.index(str(a.out/(case+".bam")))
    cases=[{"case":case,"cell_type":case.split("_",1)[1],"selected_alignments":n} for case,n in sorted(totals.items())]
    (a.out/"cases.private.json").write_text(json.dumps(cases,indent=2)+"\n")
    rpt={"counts":dict(counts),"well":1,"retained_nuclei_in_GEO":len(nuclei),"donors":len(donors),
         "observed_bam_groups":len(totals),"total_selected_alignments":sum(totals.values()),
         "genomic_mates_verified_against_SRA_technical_dump":2000000,"case_files_are_private":True,
         "method":"Exact reverse complement of positions 9–24 of the SRA 24-base technical ATAC index, translated through well 1's Cell Ranger atac_barcode to barcode, then matched to GEO metadata CB. No rescue of mismatching cell barcodes. samtools markdup --barcode-tag CB applied to BWA alignments before the paper's flag mask and nuclear MAPQ filter."}
    (a.out/"PSEUDOBULK-JOIN.json").write_text(json.dumps(rpt,indent=2)+"\n")


if __name__=="__main__":main()
