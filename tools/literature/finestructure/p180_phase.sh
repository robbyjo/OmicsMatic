#!/usr/bin/env bash
# Run in an empty study directory containing the verified source archives under refs/.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then echo "Usage: bash p180_phase.sh SOURCE_GENOTYPES.vcf.gz NEW_DIRECTORY [CHROMOSOME]" >&2; exit 2; fi
r=$(realpath "$1")
cd "$2"
chr=${3:-22}
[[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || exit 2
stage=work/phase${chr}
test ! -d "$stage"
mkdir -p "$stage"
unzip -p refs/plink.GRCh37.map.zip plink.chr${chr}.GRCh37.map > "$stage"/source.map
{ printf 'pos chr cM\n'; awk '{print $4,$1,$3}' "$stage"/source.map ; } > "$stage"/chr${chr}.map
bcftools view -t "$chr" -m2 -M2 -v snps "$r" -Ou | bcftools annotate -x '^FORMAT/GT' -Ou | bcftools sort -Ou | bcftools norm -d exact -Ou | bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Ob -o "$stage"/arm-source.bcf
bcftools index -f "$stage"/arm-source.bcf
bcftools +fill-tags "$stage"/arm-source.bcf -Ou -- -t 'F_MISSING,HWE,MAF' | bcftools view -i 'F_MISSING<=0.01 && HWE>=0.000001 && MAF>=0.001' -Ob -o "$stage"/arm-filtered.bcf
bcftools index -f "$stage"/arm-filtered.bcf
bcftools isec -n=2 -w1 --collapse none -Ob -o "$stage"/arm-shared.bcf "$stage"/arm-filtered.bcf refs/phase3-chr${chr}.vcf.gz
bcftools isec -n=2 -w2 --collapse none -Ob -o "$stage"/reference.bcf "$stage"/arm-filtered.bcf refs/phase3-chr${chr}.vcf.gz
bcftools index -f "$stage"/arm-shared.bcf
bcftools index -f "$stage"/reference.bcf
for f in "$stage"/*.bcf; do echo "$(basename "$f") $(bcftools index -n "$f")"; done
LD_LIBRARY_PATH="$PWD/work/shapeit/lib" work/shapeit/bin/SHAPEIT5_phase_common --input "$stage"/arm-shared.bcf --reference "$stage"/reference.bcf --map "$stage"/chr${chr}.map --region "$chr" --thread 1 --seed 15052011 --output "$stage"/arm-phased.bcf --log "$stage"/phase.log >"$stage"/stdout.log 2>&1
bcftools index -f "$stage"/arm-phased.bcf
tail -3 "$stage"/stdout.log
