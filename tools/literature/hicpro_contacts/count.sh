#!/usr/bin/env bash
# Independent count for the headerless seven-field public P228 pairs table.
set -euo pipefail
umask 077
bgzip -dc "$1" | LC_ALL=C mawk -F '\t' '
    BEGIN { OFS="\t" }
    NF!=7 { bad=1; exit 2 }
    {
        seen[$2]=seen[$4]=1
        if ($2==$4) cis[$2]++
        else { first[$2]++; second[$4]++ }
    }
    END {
        if (bad) exit 2
        for (chrom in seen) print chrom,cis[chrom]+0,first[chrom]+0,second[chrom]+0
    }'
