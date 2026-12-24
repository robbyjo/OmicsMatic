# Native Java regression on imputed genotypes

Use `plink-tools --task dosage --operation glm --engine native` to test one autosomal ALT dosage at a time. Java needs the panel and cohort only. The [original PLINK 2 path](plink-dosage.md) remains the default and also accepts `--engine plink2`.

**Check effect direction before combining results.** The native path always counts ALT, including common ALT alleles. The default single-trait upstream path can count REF. Match by marker, alleles and build. Flip the beta when the counted allele is reversed and the alleles otherwise agree. Resolve ambiguous strands and mismatched alleles separately. The PLINK comparator uses [omit-ref](https://www.cog-genomics.org/plink/2.0/assoc).

**Review Firth fits before reporting.** Convergence criteria differ. The independent Java solver converged for a perfectly separated synthetic marker where the pinned PLINK 2 build reached its iteration limit. Check `ZERO_CLASS_ALLELE` and `METHOD` in `variant-ledger.tsv`. For PLINK-specific results run the original engine and inspect `ERRCODE`. Exclude `UNFINISHED` even when an odds ratio is printed.

## Try a linear fit

Save these tab-separated files as `panel.vcf` and `cohort.tsv`. VCF IDs become IIDs with FID 0. A dot in a dosage column without a genotype leaves that sample out of this marker's fit.

```text
##fileformat=VCFv4.2
##contig=<ID=1,length=1000000>
##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	a	b	c	d	e	f	g	h	i
1	12	v	A	G	.	PASS	.	DS	0.5	1	1.5	2	0.5	1	1.5	2	.
```

```text
FID	IID	TRAIT
0	a	3
0	b	4
0	c	5
0	d	6
0	e	1
0	f	2
0	g	3
0	h	4
0	i	1000
```

```sh
java -jar omicsmatic.jar plink-tools --task dosage --operation glm --engine native --vcf panel.vcf --dosage DS --cohort cohort.tsv --model linear --binary-coding none --covariates none --out fit --no-config --no-log
```

Replace `omicsmatic.jar` with the executable JAR path. The example gives eight observations, A1 G, frequency 0.625, beta 2, SE 0.730297 and two-sided P 0.0337978. The warning identifies the missing call. Check coverage before using a result.

## Choose the panel and model

- For a tab-delimited VCFv4, select `--vcf FILE --dosage DS` or `--dosage GP`. Declare the selected FORMAT key and include it on every autosomal record. Supply DS in [0, 2] or three GP probabilities in [0, 1] ordered by zero, one and two ALT copies. Compute the posterior mean after normalizing their sum. GP takes priority over DS in GP mode. An explicit all-zero triple is missing even with a GT. An omitted sample field, dot or fully missing GP triple falls back to a complete diploid GT when available. GT must come first if present. Half calls fail. Check the [VCF import rules](https://www.cog-genomics.org/plink/2.0/input#vcf).
- For layout-2 BGEN use `--bgen FILE --ref-mode ref-first` when the first allele is REF, or `ref-last` when the last allele is REF. Supply `--sample FILE` for Oxford ID_1 and ID_2 identifiers. Otherwise embedded IDs are entire IIDs with FID 0. Check the source order when using an external sample table. Markers use the second BGEN identifier (rsID). The comparison covers unphased 16-bit PLINK exports, both reference orientations and both ID sources.
- Supply named, unique biallelic records with positive positions and distinct uppercase ACGTN sequences. The native analysis covers diploid chromosomes 1–22. Check warnings about skipped chromosome labels. Values are rounded to multiples of 1/16384 before fitting. At exact rounding boundaries decimal readers can differ. For PGEN, other genotype formats and runtime tuning options use the [original adapter](plink-dosage.md).
- Join by FID and IID, with a numeric TRAIT and named numeric covariates. Use `--model linear --binary-coding none` or `--model logistic|firth|firth-fallback` with explicit `--binary-coding 0/1` or `1/2`. The higher code is the case. Use `--covariates age,sex,PC1,PC2` with names matching your table, or `none`. Missing cohort rows, traits and selected covariates are recorded in `sample-ledger.tsv`. Missing genotypes are removed separately at each marker. There is no mean imputation.
- For overlapping binary comparisons use the [contrast table](plink-contrasts.md), `--contrasts first,second --missing exclude` or `--missing error` in the standard profile. A dot in the outcome means outside that comparison. Use the stratum and ID together to identify each result. The output is in marker order. Review the overlap audit and individual sample ledgers before combining estimates.

## Interpret the study settings

[P107](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) used dosage association with Firth fallback. The [authors' regression script](https://github.com/JesperQT/APOEstratGWAS/blob/1f733e5efbe8a31fa6b86e085c24989fe839775f/1_GWAS_ANALYSIS#L6-L8) motivates `--profile p107`. Supply a single binary cohort, `--model firth-fallback`, the cohort's numeric covariates and VCF INFO/R2. The profile requires numeric R2 in [0, 1] on every autosomal row. It retains R2 ≥ 0.3 and minor allele dosage sum ≥ 1 among eligible observed samples. The separate summary screen and subsequent clumping have different criteria.

[P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) reported dosage logistic regression with age, sex and ten PCs, and linear regression as a fallback for quantitative traits when BOLT-LMM failed. Prepare the relatedness exclusions and covariates first. [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) supports the binary Firth fallback choice. The catalog evidence does not establish its genotype encoding. See [paper-specific uses](plink-dosage-papers.tsv). No study participants were analyzed here.

## Read the reports

`results.tsv` contains per-copy beta (log odds for binary traits), SE and a two-sided Student t or Wald normal P value. The engine uses the existing Java design projection, logistic iteration and bias-reduced Firth fit with leverage-adjusted SE. Zero dosage for either allele in cases or controls triggers separation handling. Fallback can also occur after ordinary fit failure. The solver and rank checks are independent of PLINK's iteration, correlation and variance inflation checks.

**Use only PASS rows.** Unavailable estimates are NA. Review `variant-ledger.tsv` for filter reasons, per-group counts, allele sums, method and negative log10 P, including when P underflows. Filtered markers appear only in this ledger. An analysis with no estimable markers for any requested comparison stops without publishing partial tables. Treat cohort ledgers as private.

**SKIP3** means an input or required external runtime is missing. Restore the named file or install the [pinned PLINK runtime](../../tools/literature/install_plink.py) for the original engine where permitted. Otherwise leave that analysis skipped. **FAIL2** means the input, options or analysis failed. Check stderr, `analysis-status.json` and `WARNINGS.md` when present. Correct the reported issue and use a new destination. A successful run may also have warnings.

## Reproduce the software comparison

Run from the repository with Python 3.11+ and the pinned Windows PLINK 2 executable. The [checker](../../tools/literature/plink_dosage/check_native.py) constructs independent keep, phenotype and covariate inputs for PLINK and uses synthetic markers. It checks selection, sample counts, effect alleles, unavailable estimates, Firth use and numerical agreement. The [validation summary](plink-dosage-native/RESULTS.json) separates PLINK's provisional estimates. Tolerances allow for printed precision and conversion of odds ratios to log odds.

```sh
python -B tools/literature/plink_dosage/check_native.py --java JAVA_EXE --jar JAR --plink PLINK2_EXE --out comparison.json
```
