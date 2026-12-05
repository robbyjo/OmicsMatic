#!/usr/bin/env bash
# Count diagonal cis pairs under the four bin sizes reported for P228.
set -euo pipefail
umask 077
bgzip -dc "$1" | LC_ALL=C mawk -F '\t' '
    BEGIN { OFS="\t"; n=split("10000 25000 40000 1000000", bins, " ") }
    NF != 7 { bad=1; exit 2 }
    $2 == $4 && $2 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {
        chrom=$2; seen[chrom]=1; p=$3; q=$5
        for (i=1; i<=n; i++) {
            width=bins[i]
            if (int(p/width)==int(q/width)) diagonal[chrom,i,0]++
            if (int((p-1)/width)==int((q-1)/width)) diagonal[chrom,i,1]++
        }
    }
    END {
        if (bad) exit 2
        print "chrom","bin_bp","coordinate_origin","diagonal_cis"
        for (chrom in seen) for (i=1; i<=n; i++) for (origin=0; origin<=1; origin++)
            print chrom,bins[i],origin,diagonal[chrom,i,origin]+0
    }'
