#!/usr/bin/env bash
# Recover the public P187 measured inputs and construct the study reference alignments.
# Requires gcloud, BWA 0.7.17, samtools, vdb-dump, Rscript and a Python with the study dependencies.
set -euo pipefail
: "${ROOT:?Set ROOT to an empty private working directory}"
: "${REPO:?Set REPO to the absolute project checkout}"
umask 077
mkdir -p "$ROOT"
cd "$ROOT"
D="$REPO/tools/literature/ataqv"
DOC="$REPO/docs/literature/ataqv"
python3 - "$DOC/STUDY-REFERENCES.json" <<'PY'
import hashlib,json,pathlib,subprocess,sys,zipfile
r=json.load(open(sys.argv[1]))
def checked(path,sha):
    with path.open('rb') as stream:assert hashlib.file_digest(stream,'sha256').hexdigest()==sha
zip_path=pathlib.Path("annotations.zip")
subprocess.run(["gcloud","storage","cp",r["exact_object"],zip_path],check=True)
checked(zip_path,r["sha256"])
with zipfile.ZipFile(zip_path) as z:
    assert set(z.namelist())==set(r["members"])
    for name,record in r["members"].items():
        z.extract(name);checked(pathlib.Path(name),record["sha256"])
ref=pathlib.Path("ref");ref.mkdir()
for part,record in r["whole_genome_bwa_reference"].items():
    f=ref/("GRCh38."+part)
    subprocess.run(["gcloud","storage","cp",record["uri"],f],check=True)
    checked(f,record["sha256"])
PY
python3 "$D/study_prepare.py" --root "$ROOT"
python3 "$D/study_reads.py" --out fastq --spots 1000000
mkdir bam sratools
bwa mem -t 10 -R '@RG\tID:well1-lane1\tSM:P187-W1\tLB:ATAC' ref/GRCh38 fastq/mate1.fastq.gz fastq/mate2.fastq.gz 2>bam/bwa.log \
  | samtools fixmate -m -@ 3 -u - - | samtools sort -@ 4 -m 450M -O bam -o bam/sorted.bam -
samtools markdup -s -@ 3 bam/sorted.bam bam/all.bam 2>bam/markdup.log
samtools index -@ 3 bam/all.bam
samtools flagstat -@ 3 bam/all.bam >bam/flagstat.txt
chroms=(); for n in {1..22} X Y; do chroms+=("chr$n"); done
samtools view -@ 3 -b -f 3 -F 3340 -q 30 bam/all.bam "${chroms[@]}" >bam/selected.bam
samtools index -@ 3 bam/selected.bam
samtools flagstat -@ 3 bam/selected.bam >bam/selected-flagstat.txt
vdb-dump -R 1-1000000 -C READ,READ_START,READ_LEN -f tab \
  'https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR33538858/SRR33538858' | gzip -1n >sratools/spots.private.tsv.gz
python3 "$D/study_seurat.py" --out rds
curl -fsSL 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx' -o mmc2.xlsx
python3 "$D/study_metadata.py" --root "$ROOT"
Rscript --vanilla -e 'a=readRDS("rds/nuclei-metadata.private.rds");write.table(a[a$well=="well1",c("barcode","CB","demuxlet_sample_id","soc_sample_id","celltype_dXRNA_res.0.25_harmony")],file="rds/well1-labels.private.tsv",sep="\t",row.names=FALSE,quote=FALSE)'
python3 "$D/study_pseudobulks.py" --root "$ROOT" --labels rds/well1-labels.private.tsv --out pseudobulk
