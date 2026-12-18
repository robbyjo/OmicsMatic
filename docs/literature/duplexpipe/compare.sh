#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent comparator. See duplexpipe.md for the original software, source pins and inputs.
set -euo pipefail
: "${VARDICT:?Set VARDICT to the VarDictJava 1.8.3 directory}"
: "${UPSTREAM:?Set UPSTREAM to the directory of the four unmodified study scripts}"
: "${REFERENCE:?Set REFERENCE to the uncompressed reference}"
: "${TARGETS:?Set TARGETS to the four-column BED}"
: "${SAMPLE:?Set SAMPLE to the sample ID}"
[[ "$SAMPLE" =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ ]] || { echo 'FAIL2. Use a simple alphanumeric sample ID.' >&2; exit 2; }
input=$(realpath -- "$1")
root=$(realpath "$UPSTREAM")
ref=$(realpath "$REFERENCE")
bed=$(realpath "$TARGETS")
caller=$(realpath "$VARDICT/bin/VarDict")
mkdir -- "$2"
cd -- "$2"
cp "$input" clipped.bam
samtools index clipped.bam
python3 -B "$root/filter_second_align.py" clipped.bam
sambamba sort -t 2 -o filtered.bam clipped.bam_filt.bam
samtools index filtered.bam
mosdepth --threads 1 --by "$bed" coverage filtered.bam
samtools mpileup --fasta-ref "$ref" --no-BAQ --max-depth 0 --min-BQ 2 --no-output-ends --positions "$bed" filtered.bam | gzip > pileup.gz
python3 -B "$root/parse_pileup.py" "$SAMPLE" pileup.gz
mv "$SAMPLE.counts.tsv.gz" counts.tsv.gz
"$caller" -N "$SAMPLE" -b filtered.bam -G "$ref" -f 0.000000000000001 -z -c 1 -S 2 -E 3 -g 4 -p -P 0 -Q 10 -r 1 -m 9999 -th 2 "$bed" |
  Rscript "$root/teststrandbias.R" "$SAMPLE.vardict.vcf.raw.gz" |
  perl "$root/var2vcf_valid.pl" -N "$SAMPLE" -E -f 0.0000000000000001 -r 1 -m 10 -p 1 -Q 10 -d 1 -v 1 -P 0 > variants.vcf
