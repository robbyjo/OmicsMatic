# Native structural variant filters

`delly somatic-filter` implements the somatic branch of DELLY 0.7.6. Supply a genotyped VCF, gzip VCF or BCF2.2 and a tab-separated file containing each sample ID and its role, `tumor` or `control`. The output VCF preserves qualifying genotypes and adds the release’s `SOMATIC` and `RDRATIO` annotations. The evidence table accounts for every site, including empty and untestable results. [Historical filter](https://github.com/dellytools/delly/blob/v0.7.6/src/filter.h)

```sh
omicsmatic delly somatic-filter --vcf discovery.bcf --samples roles.tsv --out somatic
omicsmatic delly p042-filter --vcf joint.bcf --tumor T --normal N \
  --support-mode delly --panel-samples panel-samples.txt --out four-gates
```

Replace T and N with the two IDs from the VCF. The four P042 gates require at least two tumor-supporting reads, at most one matched-normal supporting read, site mapping quality at least 15 and population-panel allele frequency at most 0.05. The paper leaves the read-support formula and construction of the panel unspecified. Choose `delly` to use RV for precise sites and DV for imprecise sites, `rv` or `dv` to use only that field, or `sum` for the explicit sum. DV and RV can represent overlapping fragments. The historical native somatic filter has separate genotype, depth and allele-fraction thresholds. [P042 Methods](https://doi.org/10.1038/s41586-025-09812-3)

Supply exactly one panel. `--panel-samples` uses one joint-genotyped control ID per line and divides observed ALT alleles by observed alleles at each biallelic site. Record the genotype callability and ancestry of your panel when interpreting AF. `--panel-af-info` reads a measured scalar INFO field. `--panel-file` expects a tab-separated header `id`, `panel_af` and exact, unambiguous event IDs. Use a dot for a missing frequency. Missing evidence produces `UNTESTABLE` with a reason in `evidence.tsv`. Variant absence from an external catalog leaves frequency unknown.

**Source mapping quality matters.** Historical DELLY can write MAPQ=0 when it genotypes external sites that lack source MAPQ. Those zeros are parser defaults. Use the original discovery annotation and retain provenance for externally supplied sites. The independent 10x site projection records excluded reference-allele conflicts and supplies no invented mapping qualities. [Historical parser](https://github.com/dellytools/delly/blob/v0.7.6/src/modvcf.h)

The independent HCC1954 test genotyped original DELLY sites on five GRCh37 chromosome 21 windows. The panel comprised four public low-coverage donors from each of the five 1000 Genomes superpopulations, selected by sample ID, distinct family and both parents unlisted. The 20-person panel and region-limited discovery serve as a software benchmark. The numerical oracle checks every tumor/read/panel operand and decision on BCF and text VCF. [Results](NATIVE-RESULTS.json) · [Restorable public panel metadata](NATIVE-REFERENCES.json) · [Reference panel selection](../../../tools/literature/delly/native_panel.py) · [Independent numerical oracle](../../../tools/literature/delly/native_qualification.py)

Across the 35 source-discovered deletions, five met all four gates using RV, the release-specific evidence choice, or the sum. None passed using DV alone. The number of observed panel alleles varied from 20 to 40 per site. Thirteen sites exceeded 5% panel AF. These operations produced identical per-site audit tables from BCF and VCF for each support mode.

For the separate historical somatic filter, original DELLY and Java both retained zero of the 35 sites at release defaults. Both retained one at minimum size 0, minimum tumor depth 5, minimum tumor ALT fraction 0.10 and maximum control ALT fraction 0.05. The separate 10x genotyping benchmark kept five producer deletions with concordant anchor alleles. Six other source records had a reference-base conflict at their reported position and were recorded as exclusions. [Numerical results](NATIVE-RESULTS.json)

## Reproduce the 35-site comparison

Prepare the five HCC1954 windows and the chr21 FASTA from the original benchmark. Use the 35-site `paired-del-indels.bcf` from discovery with small-indel calling enabled. The private archive contains the exact discovery BCF, joint genotypes, normalized regional panel BAMs and per-site evidence. [Benchmark inputs](ORIGINAL-INPUTS.json) · [Archive and checksums](NATIVE-RETENTION.json)

In Bash, set `ORIGINAL` to the public HCC1954 benchmark working directory, `PANEL` to a new private directory, `TOOLS` to the project’s `tools/literature/delly` directory, and `JAR` and `DELLY` to the absolute paths of the project JAR and DELLY 0.7.6. Panel extraction uses Python 3.11 or newer with requests and samtools. The comparison also uses bcftools and Java 21.

```bash
mkdir -p "$PANEL/joint"
python3 "$TOOLS/native_panel.py" "$PANEL" "$ORIGINAL/references/chr21.fa"
bams=("$ORIGINAL/human/HCC1954T_WGS_210.chr21.bam" "$ORIGINAL/human/HCC1954N_WGS_210.chr21.bam")
while IFS= read -r id; do bams+=("$PANEL/panel/$id.bam"); done < "$PANEL/normal-panel-samples.txt"
"$DELLY" call -t DEL -q 15 -g "$ORIGINAL/references/chr21.fa" \
  -v "$ORIGINAL/direct/paired-del-indels.bcf" -o "$PANEL/joint/panel.bcf" "${bams[@]}"
bcftools index -f "$PANEL/joint/panel.bcf"
bcftools view -Ov -o "$PANEL/joint/panel.vcf" "$PANEL/joint/panel.bcf"
python3 "$TOOLS/native_qualification.py" "$JAR" "$DELLY" \
  "$ORIGINAL/direct/paired-del-indels.bcf" "$PANEL" "$PANEL/qualification"
```
