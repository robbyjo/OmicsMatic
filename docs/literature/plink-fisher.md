# Dominant and recessive Fisher tests in Java

Use `plink-tools --task model-fisher` to test hard calls against a binary phenotype or protein detection flags. For published 2 × 2 counts, recompute the selected model directly. Both modes run in Java without installing PLINK. Substitute the path to the executable JAR and use a new output directory for each run.

**Interpretation warning.** A minimum across two models is unadjusted. A protein missingness association can reflect assay behavior. Inspect both tests, allele order, sample counts and ancestry. The window leads precede LD grouping.

## Check a published table

Save this tab-separated extract from [Supplementary Table 16](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695657.1/41588_2025_2413_MOESM10_ESM.xlsx), row 4, as `selected.tsv`.

```tsv
id	model	case_a1	case_a2	control_a1	control_a2
P097.4	DOM	25	384	838	13
```

```sh
java -jar omicsmatic.jar plink-tools --task model-fisher --tables selected.tsv --out recomputed
```

Read `recomputed/tables.tsv`. Expect P near 4.778 × 10⁻²⁷². Supply unique IDs and the selected DOM or REC group counts for cases and controls in that order. Each input cell counts people. Use nonnegative integers totaling at most 2,147,483,647 per table. A single grouped table cannot recover the other model or verify that the author chose the lower P.

## Scan a hard-call panel

The first command generates simulated data with Python 3 from the source checkout. With your own data, start at the Java command and change the paths.

```sh
python -c "import sys,pathlib;sys.path.insert(0,'tools/literature/plink_fisher');from original import panel;panel(pathlib.Path('example'),True)"
java -jar omicsmatic.jar plink-tools --task model-fisher --bfile example/test --missingness example/flags.tsv --max-p 5e-12 --out scan
```

The example tests four runs and omits two. Expect nine pairs in `results.tsv` and four leads in `leads.tsv`.

* Supply variant-major BED with six-field BIM and FAM companions. Use positive integer positions and distinct identified alleles. Without `--missingness`, FAM column six uses 2 for cases, 1 for controls and 0, -9 or NA for absent phenotypes.
* `--missingness` overrides FAM phenotypes. Use tab-separated FID, IID, then unique `PROTEIN|RUN` headers. Include each FAM pair exactly once, in any order. Code missing protein as 1 and detected as 0. A missing genotype excludes that sample at that marker.
* Review `traits.tsv` for eligible sample counts and omissions. Unknown sex excludes a person from association. Protein runs require at least one missing value and strictly less than 95% missingness among eligible samples. This follows the [P097 Methods](https://www.nature.com/articles/s41588-025-02413-w). The detection criterion in [Supplementary Note 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695657.1/41588_2025_2413_MOESM1_ESM.pdf#page=22) leaves room for a different decision at exactly 5% detection.
* Human autosomes and XY are diploid. Split pseudoautosomal sites to XY before running. X uses females only for testing. Y and MT are omitted. Default [allele ordering](https://www.cog-genomics.org/plink/1.9/data#keep_allele_order) swaps BIM A1 and A2 when founder A1 frequency exceeds one half. Founder calls include those without eligible phenotypes. Check `a1_swapped` or use `--keep-allele-order true` to preserve BIM order.
* `results.tsv` retains six genotype counts, both two-sided P values, their natural logarithms, the minimum and the winning model. DOM groups A1/A1 and A1/A2 against A2/A2. REC compares A1/A1 with the other two genotypes. Equal computed log probabilities give TIE. This implements the [PLINK 1.9 model](https://www.cog-genomics.org/plink/1.9/assoc#model) DOM and REC Fisher rows only. It sums conditional table masses at most as likely as observed with the [historical source](https://github.com/chrchang/plink-ng/blob/54279f68b0cb40cfa9c9f0441dd2416f5eb62d0c/1.9/plink_stats.c) relative tie tolerance of 2⁻⁴⁰.
* Plan disk space for one row per variant and eligible trait. `--max-p` writes only pairs with minimum P at or below the chosen threshold, default 1. Testing and lead selection stay unchanged. Split large inputs by complete proteins with all their runs.
* In protein mode `leads.tsv` uses P strictly below 5 × 10⁻¹². Across runs of each protein, take the smallest log P first and suppress sites within 10 Mb inclusive on the same chromosome. Ties use trait name, variant ID and BIM order. This deterministic rule is an implementation choice. Use unique SNP IDs for joins since leads omit the BIM row number. The subsequent LD step requires appropriate reference genotypes and clumping settings. The reported r² threshold alone is insufficient to reconstruct it.

## Warnings and recovery

**Check the exit code and `analysis-status.json` before using results.** Review `WARNINGS.md` when present and retain the input hashes from `manifest.yaml`.

* **SKIP3** — restore missing inputs or supply eligible protein runs and diploid markers.
* **FAIL2** — check exact identifiers, binary coding, counts, allele labels and dimensions. Correct the issue and retry in a fresh directory.
* **EMPTY_GROUP** or **FIXED_MARGINS** — a zero margin gives P = 1 by convention. Inspect the counts before interpretation.
* **UNDERFLOW** — use natural log probabilities for ranking. A displayed zero can represent a positive probability below double precision.

## Reproduce the comparisons

The [paper crosswalk](plink-source-review/CROSSWALK.md) distinguishes the PLINK versions. For the original comparison only, extract [PLINK 1.90b7.1 for Windows](https://s3.amazonaws.com/plink1-assets/plink_win64_20231018.zip) into a temporary folder and check both digests against [original.py](../../tools/literature/plink_fisher/original.py). Run from the repository root with Python 3.11 or newer.

```sh
python -B tools/literature/plink_fisher/verify.py --jar omicsmatic.jar --plink temporary/plink.exe --out comparison
```

The [verifier](../../tools/literature/plink_fisher/verify.py) reads the workbook in memory or takes `--workbook PATH` for the same [verified reference](biostrings/P097-REFERENCES.json). It checks the source hash before reading ST16. If access or installation is unavailable, skip the original comparison and restore the required files before claiming validation.

* All 786 selected P values (461 DOM, 325 REC, including six tables with a zero cell) matched the publication at four significant figures. Relative error against independent integer hypergeometric sums stayed below 3 × 10⁻¹⁵. Each of the 520 reported sentinels had the minimum reported P in its locus.
* Treat the ST16 legend's genotype grouping with caution. For eight variant, allele and sample-size combinations with both models across traits, the DOM first-group total always exceeded the REC total, consistent with PLINK's coding. This comparison cannot establish sample identity across traits. The recomputation uses columns U through X as printed.
* Four simulated comparisons covered 14,880 DOM and REC tests against the October 2023 executable. Both allele-order settings matched counts, alleles and printed P values. These checks leave participant-level replication, original lead selection and LD grouping open.
