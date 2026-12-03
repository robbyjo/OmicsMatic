"""Prepare the public rtracklayer comparisons in a fresh working directory containing the six restored inputs."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import shutil
import zipfile

import argparse


def run_r(rscript, name, source):
    script = Path(name + ".R")
    script.write_text(source, encoding="utf8")
    with open(name + ".log", "w") as log:
        subprocess.run([rscript, "--vanilla", script], stdout=log, stderr=subprocess.STDOUT, check=True)


def prepare(system_r):
    with zipfile.ZipFile("public-data.zip") as z:
        for name in ["Gencode_V43_all_gene_exons", "apprisws.bioinfo.cnio.es_pub_current_release_datafiles_homo_sapiens_GRCh38_appris_data.principal.txt"]:
            with z.open("Required_public_data/" + name) as src:
                target=Path(name)
                if target.exists():
                    import hashlib
                    with target.open("rb") as existing:
                        if hashlib.file_digest(existing,"sha256").digest()!=hashlib.file_digest(src,"sha256").digest():
                            raise ValueError("Existing reference differs: "+name)
                else:
                    with target.open("xb") as dst:
                        shutil.copyfileobj(src,dst)
    with zipfile.ZipFile("figures.zip") as z:
        code = z.read("Main_figure_scripts/Extended_data_fig_9b-c_polymerase_pausing_index_analysis_pipeline.R").decode().splitlines()
    head = code.index("#these are the exon coordinates for Hg38 acquired from UCSC https://genome.ucsc.edu/cgi-bin/hgTrackUi?g=knownGene")
    end = code.index("calculate_pol_pause_index <- function(polymerase_bigwig) {")
    prefix = "\n".join(code[head:end])
    run_r(system_r, "prepare-genes", """
suppressPackageStartupMessages({library(dplyr); library(readr); library(GenomicRanges)})
public_data_path <- "./"
""" + prefix + """
options(scipen=999)
a <- as.data.frame(all_genes_primary_filtered)
saveRDS(a,"gene-models.rds",version=2)
d <- data.frame(id=a$gene,chrom=a$molecule,strand=a$strand,tss_start=a$TSS_start_oriented,tss_end=a$TSS_stop_oriented,
                body_start=a$body_start_oriented,body_end=a$body_stop_oriented)
write.table(d,"genes.tsv",quote=FALSE,row.names=FALSE,sep="\\t")
""")
    Path("author-function.R").write_text("\n".join(code[end:code.index("}", end)+1])+"\n")
    with open("SuggestiveSNPs_Segment1.csv", newline="") as src, open("snps.tsv","x",newline="") as out:
        records=csv.DictReader(src)
        writer=csv.DictWriter(out,records.fieldnames,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        for row in records:
            row["CHR"]="chr"+row["CHR"]
            writer.writerow(row)
    with gzip.open("hg19ToHg38.over.chain.gz","rb") as src:
        Path("human.chain").write_bytes(src.read())
    Path("regions.tsv").write_text("id\tchrom\tstart\tend\tstrand\nIL2RA\tchr10\t6000000\t6100000\t*\nKLF2\tchr19\t18285000\t18305000\t*\n")
    # The atlas notebook contains its original raw-SNP branch, including the many-to-many left join.
    nb=json.loads(Path("white-notebook.ipynb").read_bytes())
    cells=["".join(c["source"]) for c in nb["cells"]]
    ranges=next(c for c in cells if "seqnames = snp_df$CHR," in c)
    lifting=next(c for c in cells if "chain <- import.chain(" in c and "write.csv" not in c and "keep all SNPs" in c)
    lines=lifting.splitlines()
    start=next(i for i,line in enumerate(lines) if line.startswith("snp_gr_hg38 <- liftOver"))
    rename=next((c for c in cells if c.startswith('colnames(snp_df_hg38)[colnames(snp_df_hg38) == "POS"]')),"")
    Path("author-atlas.R").write_text(ranges.split("setwd(",1)[0]+"\n"+"\n".join(lines[start:])+"\n"+rename+"\n")


def reference(rscript):
    track=next(Path(".").glob("GSM*PolCTD.bigWig")).name
    run_r(rscript,"author-reference", """
.libPaths(c("compare-lib",.libPaths()))
suppressPackageStartupMessages({library(rtracklayer);library(GenomicAlignments);library(magrittr)})
stopifnot(as.character(packageVersion("rtracklayer"))=="1.62.0",as.character(packageVersion("GenomicAlignments"))=="1.38.2")
all_genes_primary_filtered <- readRDS("gene-models.rds")
a <- all_genes_primary_filtered
TSS_ranges_apris <- GRanges(a$molecule,IRanges(a$TSS_start_oriented,a$TSS_stop_oriented),strand=a$strand)
gene_body_ranges_apris <- GRanges(a$molecule,IRanges(a$body_start_oriented,a$body_stop_oriented),strand=a$strand)
source("author-function.R")
tab <- calculate_pol_pause_index("TRACK")
options(digits=17)
write.table(data.frame(id=a$gene,tss=tab$tss_counts,body=tab$gene_body_counts,pausing=tab[[1]]),
            "author-pausing.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
r <- read.delim("regions.tsv")
g <- import.bw("TRACK",which=GRanges(r$chrom,IRanges(r$start,r$end)))
write.table(data.frame(chrom=as.character(seqnames(g)),start=start(g),end=end(g),score=g$score),
            "direct-signal.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
snp_df <- read.delim("snps.tsv",check.names=FALSE,colClasses="character")
snp_df$POS <- as.integer(snp_df$POS)
chain <- import.chain("human.chain")
source("author-atlas.R")
write.table(snp_df_hg38,"author-atlas.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
""".replace("TRACK",track))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("prepare","reference"))
    parser.add_argument("--rscript",required=True)
    args=parser.parse_args()
    if args.mode=="prepare": prepare(args.rscript)
    else: reference(args.rscript)
