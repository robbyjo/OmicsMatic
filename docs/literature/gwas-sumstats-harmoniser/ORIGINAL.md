# Original GWAS Catalog summary-statistics harmoniser

The `original` operation runs the EBI/GWAS Catalog v1.1.12 release. For a cohort with coordinates already aligned to a reference, use `--stage aligned`. For a GWAS-SSF file needing coordinate mapping, adaptive strand consensus, harmonisation and output QC, use `--stage workflow`. The P123 methods describe their use of the strand consensus procedure. The paper does not establish the authors' exact software revision. [Release source](https://github.com/gwas-catalog/sumstats-harmoniser/tree/9151eef7e99cba7b30393ba98a2b0781979e3876) · [Official documentation](https://ebispot.github.io/gwas-sumstats-harmoniser-documentation/)

## Install and run

Install the release in a fresh private directory. The installer verifies the official source archive and installs the Python dependencies into an isolated virtual environment. The release tree has no declared software license. OmicsMatic ships its own adapter and retrieves upstream source at installation. The build and verification procedures use local executables.

```sh
sh tools/literature/gwas-sumstats-harmoniser/install_original.sh "$HOME/harmoniser-v1.1.12" python3.10
runtime="$HOME/harmoniser-v1.1.12"
java -jar omicsmatic-0.4.1.jar gwas-sumstats-harmoniser original \
  --stage aligned --sumstats cohort.tsv --reference chromosome-sites.vcf.gz \
  --source "$runtime/source" --python "$runtime/python/bin/python" \
  --threshold 0.99 --palin-mode consensus --out aligned-result
```

Use one cohort per invocation. Supply a tab-delimited GWAS-SSF file, optionally gzip compressed, with distinct column names including `chromosome`, `base_pair_location`, `effect_allele` and `other_allele`. The reference must be a BGZF VCF plus its adjacent `.tbi` with matching one-based coordinates and contig names. If the input omits `hm_coordinate_conversion`, the adapter adds the value `provided` to its working copy. The original strand-count and harmonisation scripts consume the same copy and reference. A study carrying several cohorts needs a separate policy decision per cohort.

The original aligned operation writes `full-counts.tsv`, `harmonised.tsv` and `hm-statistics.tsv.gz`. The harmonised table retains upstream `hm_code` values for unresolved rows. Choose `--palin-mode forward|reverse|drop` to apply a known policy. To resolve palindromes using reference frequencies, supply `--palin-mode infer --af-vcf-field AF_NFE --infer-maf-threshold 0.42` with a population-appropriate VCF INFO field. The source can report code 17 for missing frequency or code 18 when either minor-allele frequency exceeds the cutoff.

```sh
java -jar omicsmatic-0.4.1.jar gwas-sumstats-harmoniser original \
  --stage workflow --sumstats cohort.tsv --metadata cohort.tsv-meta.yaml \
  --reference /reference/GRCh38 --chromosomes 1,22 \
  --source "$runtime/source" --python "$runtime/python/bin/python" \
  --nextflow /opt/nextflow/nextflow --out workflow-result
```

Select every chromosome represented in the study and supply all requested chromosome references. For each chromosome `N` the directory must contain `homo_sapiens-chrN.vcf.gz`, its `.tbi` and `homo_sapiens-chrN.parquet`. The lookup parquet has `CHR`, `POS` and `ID` columns. The workflow emits a sorted BGZF GWAS-SSF, tabix index, updated YAML, upstream report and task trace. Its release writes GRCh38 and one-based coordinates into the output metadata. Use a GRCh38 target reference. The Linux execution needs Nextflow, compatible Java, Bash, bgzip and tabix. Coordinate conversion from another assembly can also require the UCSC chain in the user's pyliftover cache. [Original reference instructions](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/README.md) · [Metadata writer](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/modules/local/update_meta_yaml.nf)

## Strand and effect decisions

Full-count consensus divides forward and reverse counts by their sum. Palindromes, invalid alleles and unmatched variants contribute no votes. The source includes invalid records in both its invalid-variant and no-reference counters, so summing every count can exceed the number of rows. The first direction to meet the inclusive threshold wins, testing forward first. A zero denominator or failure of both fractions to reach the threshold yields `drop`. At 0.99, 99 forward votes and one reverse vote select forward. Two reverse votes among 100 informative records select drop when the remaining 98 are forward. [Original strand counts](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/bin/sum_strand_counts_nf.py)

The complete workflow first samples rows within each chromosome using unseeded GNU `shuf`. Let `L` be the line count including the header. A chromosome contributes all data rows when `floor(L/10) <= 100` and otherwise contributes `floor(L/10)` data rows. It looks for a direction reaching `1 − 10 × (1 − threshold)`, testing forward before reverse. A qualifying fraction at least 0.995 selects that direction immediately. A qualifying smaller fraction triggers the full count. Otherwise it drops palindromes. The aligned operation directly runs the original full-count script on every supplied row. [Chromosome sampling](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/modules/local/ten_percent_counts.nf) · [Sample decision](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/bin/sum_strand_counts_10percent_nf.py)

The original orients the effect allele to the reference ALT and the other allele to REF. A strand complement can change allele labels without changing effect direction. If aligning the effects requires an allele swap, the source negates beta and z score, uses reciprocal odds ratios, reverses and reciprocates confidence bounds, and changes EAF to 1 − EAF. Standard errors and p values retain their orientation-independent meaning. Row-level codes distinguish each swap/strand combination and identify unresolved outcomes. [Original implementation](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/bin/main_pysam.py)

## Verification and recovery

The adapter checks the executable source against a digest covering 55 original files. The installer also checks the SHA-256 of the complete downloaded release archive. Both components record the release as v1.1.12. The upstream configuration's internal version-label default is v1.1.10, so the full workflow explicitly supplies v1.1.12 to upstream reporting. Each execution fingerprints its study inputs and reference, records dependency versions and checks the inputs again before publishing.

The distributed `GCST1` four-row control exercises two input chromosomes, rsID mapping, inter-build coordinate conversion, opposite-strand and allele-swap effects. It is a software control with human reference alleles. The verification script compares every decompressed data byte, task outcomes, metadata, QC report and indexed row retrieval between direct Nextflow and the packaged operation. Seven reference files have separate GCS generations, checksums and full-readback receipts. The test reference covers the upstream control loci. [Workflow comparison](ORIGINAL-COMPARISON.json) · [Reference receipt](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/gwas-sumstats-harmoniser/original_references.py restore \
  docs/literature/gwas-sumstats-harmoniser/ORIGINAL-REFERENCES.json restored-reference
python3 tools/literature/gwas-sumstats-harmoniser/qualify_original.py \
  --runtime "$runtime" --nextflow /opt/nextflow/nextflow --jar omicsmatic-0.4.1.jar --out fresh-qualification
```

For offline GRCh37-to-GRCh38 control runs, place the restored `hg19ToHg38.over.chain.gz` in `~/.pyliftover/` before execution. Use the matching full production reference for other studies.

**Warnings and required actions.** Exit 3 (`SKIP3`) records a missing input, interpreter or required dependency. Restore the indicated file, install the listed package, or provide a working executable. Exit 2 (`FAIL2`) records invalid inputs, a changed source digest, upstream process errors or unsuccessful final workflow QC. Read `WARNINGS.md` and retry in a new output directory after addressing the indicated cause. A successful aligned run with unresolved variants retains those rows and gives their count in `WARNINGS.md`. Use `hm_code` and the code-count output to decide how to handle them before downstream analysis. Check additional direction-sensitive columns such as `hazard_ratio` before use. The original copies this column as supplied, even when the effect alleles swap.
