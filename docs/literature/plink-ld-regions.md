# Regional LD matrices for population-specific fine-mapping

Use `plink-tools --task ld --format regions` with PLINK variant-major BED/BIM/FAM hard calls. Each output matrix belongs to one founder panel and one supplied interval. Java calculates the frequency filter anew within that panel. No PLINK installation or network access is needed for this calculation.

**Check your allele order and marker set before fitting a model.** Read `regions.tsv`, then open the corresponding `markers.tsv` in each matrix directory. Never assume row numbers match between populations. Match SNP, chromosome, position, both alleles and the counted allele to your effect estimates.

## Prepare the input

Choose 1-based inclusive intervals in the panel's assembly. Save a tab-separated `intervals.tsv` with unique region labels. Overlap is allowed.

```text
region	chr	start	end
left	1	1	10000000
right	1	9000000	20000000
```

Make `panels.tsv` with the exact tab-separated header below. Resolve file names relative to this list. Use a prefix without the BED extension. A keep list contains FID and IID pairs and an extract list contains marker IDs, one per line without headers. Use `NA` for either optional selection.

```text
panel	bfile	keep	extract
AFR	all	afr.keep	NA
EUR	all	eur.keep	NA
```

```sh
java -jar omicsmatic.jar plink-tools --task ld --format regions --regions intervals.tsv --maf-gt 0.05 --ld-panels panels.tsv --allele-order first --out population
java -jar omicsmatic.jar plink-tools --task ld --format regions --regions intervals.tsv --maf-gt 0.05 --bfile all --keep afr.keep --encoding bin --out single
```

Use a new output directory. Group the BIM by chromosome with nondecreasing positions. Supply at least two selected founders per panel. A founder has two zero parent IDs. Match the participants, QC, build and variant encoding to the intended analysis before creating the BED files.

## Read the results

* **filters.tsv** has one record per selected autosomal marker in the interval union, in BIM order within each panel. For a site with N observed founders and minor allele count MAC, keep it only when MAC > 2 × N × the supplied fraction. The comparison uses the original decimal cutoff. At 5%, one minor copy among 20 observed chromosomes fails and one among 18 passes. Choose a fraction from 0 to below 0.5.
* **STATUS** gives the first applicable reason. SHARED_POSITION excludes every site represented by multiple BIM rows even if the extract list hides a second row. This conservative rule can also exclude separate biallelic variants. NOT_SNP excludes multibase alleles, placeholders and labels outside A/C/G/T. NO_CALLS indicates no observed founder genotypes. MAF includes equality. PASS sites enter the matrices. A previously split multiallelic site reduced to one row cannot be detected reliably from BIM alone. Review the original variant records.
* **regions.tsv** maps each panel and interval to a relative MATRIX_DIR. Empty intervals have zero retained variants, a warning and no matrix. Each overlapping interval receives its own matrix. A marker passing in only one panel is retained there.
* **plink.ld** contains signed Pearson correlations of unphased allele counts by default, computed on pairwise complete observations. Use `--stat r2` for squared values or `--encoding bin` for a row-major little-endian float64 `plink.ld.bin` file. **paired-n.tsv** gives the sample count for each cell. Zero variance or fewer than two paired observations gives NaN. UNDEFINED counts cells in both triangles and on the diagonal. Pairwise missingness can yield a matrix that is not positive semidefinite. Resolve these issues before fine-mapping.
* **markers.tsv** gives the exact order, alleles and counted frequency. The default `--allele-order bim` counts BIM A1. `minor` counts the panel minor allele with A1 on ties. `first` counts A1 from the first panel retaining that ID. It corrects signs and frequencies for swapped alleles and rejects mismatched retained coordinates or allele pairs. It does not infer strands, resolve palindromic sites or align differently named SNPs. Check the original strands first.

**Missing file or unavailable input (exit 3)** — Restore the specified panel or list, check the relative paths and rerun in a fresh directory. **Invalid input or calculation error (exit 2)** — Read WARNINGS.md, correct the inputs or options and rerun. A failure in any panel withholds all matrices.

## Study scope and verification

[P203, AJHG](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/) applies a strict within-group MAF above 5% and removes multiallelic sites and indels before fine-mapping in three populations. The [published QC script](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/Genotype%20QC%20and%20eQTL%20mapping.sh#L62) checks imputation R2 and MAF at an earlier step. Do not apply 0.3 as a pairwise LD threshold. The region boundaries, exact PLINK options, genotype representations and original samples remain unverified. The command estimates LD in supplied intervals. It does not discover blocks or run SuSiEx.

The [reference check](plink-ld-regions/RESULTS.json) uses two matching public [BridgePRS 0.1](https://zenodo.org/records/8385984) groups with 1,000 founders each. The archive's separate East Asian list does not match these FAM IDs. The [verifier](../../tools/literature/plink_ld/check_regions.py) independently decodes the BED, selects variants by integer counts, checks every cell against [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/ld#r) and compares the text and binary results. Use the locked PLINK executable and a new working directory.

```sh
python -B tools/literature/plink_ld/check_regions.py --java JAVA_EXE --jar JAR --plink PLINK_EXE --archive BridgePRS-0.1.zip --work NEW --out NEW.json
```

## Check allele alignment independently

The [three-panel test](../../tools/literature/plink_ld/check_region_alignment.py) builds synthetic panels with 41, 59 and 73 founders and missing calls. It changes the allele order and marker eligibility across panels. It takes the counted allele from the first panel retaining each SNP. It checks each panel's own frequency and pairwise sample sizes from the synthetic genotypes and compares signed LD values with independent PLINK runs. Of 2,822 cells, 896 required a sign reversal. These panels are synthetic controls.

```sh
python -B tools/literature/plink_ld/check_region_alignment.py --java JAVA_EXE --jar JAR --plink PLINK_EXE --work NEW --out NEW.json
```
