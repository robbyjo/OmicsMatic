#!/usr/bin/env bash
set -euo pipefail
stage=$(realpath "$1")
jar=$(realpath "$2")
sha=$3
threads=${4:-8}
printf '%s  %s\n' "$sha" "$jar" | sha256sum -c -
cd "$stage"
test -s STUDY-TRIMMING.json
java -Xmx4g -jar "$jar" bowtie1 ribo-align --reads prep/posttrim.fastq \
  --rrna-index direct-index/rrna --transcript-index direct-index/transcripts \
  --rrna-mismatches 2 --threads "$threads" --timeout-seconds 7200 --bam --out packaged
