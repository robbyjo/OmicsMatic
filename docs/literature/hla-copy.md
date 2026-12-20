# HLA allele copy number from paired tumour and normal measurements

**Research use only. Keep individual data private.** The Java command estimates allele-specific copy numbers and evidence of imbalance from depth tables. It can also review an existing LOHHLA result. Typing, alignment, read assignment, generation of unique-read counts and clinical interpretation are outside this command. It makes no final patient classification. For separate typing statistics and profile review on prepared inputs see [POLYSOLVER](polysolver.md).

| Message | What to do |
| --- | --- |
| **SKIP3** | Supply readable, permitted input files. If unavailable, skip the analysis. |
| **FAIL2** | Check labels, positions, counts, sample order and model settings. Use a new output directory. |
| **NO_RESULT** | Inspect missing measurements and normal depth. Do not convert an empty or unknown assessment into a negative call. |
| **WARNING** | Read `WARNINGS.md`, `analysis-status.json` and `review.tsv`. Check missing values, ties, negative raw estimates and discordances. Keep the review evidence separate from any final decision. |

## Estimate from depths

Use one specimen, locus and ordered pair per call. The numerical profile follows the [LOHHLA release](https://bitbucket.org/mcgranahanlab/lohhla/src/00744c559ba40f4fc728744978f7274b795eeb24/) and the [original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/). The model requires matched normal depths.

```sh
java -jar "$JAR" hla-copy estimate --coverage depths.tsv --pairs sites.tsv \
  --region sample1 --allele1 first --allele2 second --normal-total 4005 --tumor-total 2401 \
  --min-depth 10 --purity 0.8 --ploidy 2 --out sample1-estimate
```

Use the actual specimen's purity in (0, 1], positive ploidy and the first counts on the total lines of the two matching flagstat files. The numbers above illustrate the distributed example. Supply optional `--sequenza-minor 0` only if the matched independent call at this locus really is zero. Omit the option when unknown.

Both inputs are tab-separated with headers. Use positive one-based coordinates in each allele's coordinate system and nonnegative integer counts.

| Table | Required columns and meanings |
| --- | --- |
| `depths.tsv` | `allele` (1 or 2), `position`, `tumor`, `normal`. Include **all measured positions** with normal depths, including those outside mismatch sites. Represent absent tumour coverage at a measured normal position by zero. |
| `sites.tsv` input | `site1`, `site2`, `unique_tumor1`, `unique_normal1`, `unique_tumor2`, `unique_normal2`. Supply paired mismatch positions and already deduplicated read counts before pseudocounts. Use separate counts for the two alleles. Keep both coordinates nondecreasing in alignment order. A coordinate can repeat with a different partner and identical counts for that coordinate. |

Normal coverage must **exceed** the threshold (default 10) at both positions. At each included mismatch the tumour fraction for allele 1 is its depth divided by total tumour depth. The depth ratio divides total tumour depth by total normal depth and multiplies by the normal-to-tumour library size ratio. With purity `p`, ploidy `q`, depth ratio `r` and allele fraction `f`, the estimated copies are

```text
(f × r × (2 × (1 − p) + p × q) − (1 − p)) / p
```

The second allele uses the complementary fraction. The separate-depth calculation uses one allele's own depth ratio with weight one half. Raw negative estimates remain visible. The two-sided paired test uses log2 ratios of deduplicated counts with one added to each count. Each ratio receives 0.0001 before library scaling and log transformation. The legacy test uses ordinary depths with the ratio offset. Welch tests are also reported. The coverage-based `LossAllele` designation follows the lower site-median log ratio before offset, with the first allele designated on equality. Inspect ties. This field alone does not establish loss.

### Release details that affect the result

- Bins start at the first covered coordinate and use spacing 150. The final interval absorbs the tail. Coverage medians include both endpoints. Site membership uses a half-open interval. A covered span shorter than 150 cannot support this profile.
- The combined bin ratio uses sums of the two allele-specific median depths. Bin estimates use the site's own tumour fraction. The software selects the first mismatch per occupied bin and takes the median across selected values. The [paper's description](https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/) describes a within-bin median. Check the software behavior when comparing releases.
- Repeated coordinates use mean partner depths and log ratios for copy estimation, and median partner log ratios for testing. Retain the first pairing per coordinate, filtering the first side before the second. `numMisMatchSitesCov` counts covered pairs before collapsing.
- The reported 95% t interval is for the **mean** of the contributing estimates. Its bounds need not bracket the reported median. For insufficient or effectively constant observations Java withholds unsupported intervals and tests as `NA`. Some upstream constant inputs can instead halt in R. Zero depths can give `-Inf` log ratios and undefined fractions.
- Output `sites.tsv` contains the per-site calculations. `prediction.tsv` contains one row with 39 upstream fields plus `sequenza_minor`. `review.tsv` contains the candidate checks below. No upstream executable is invoked.

## Review an existing prediction

```sh
java -jar "$JAR" hla-copy review --input sample.10.DNA.HLAlossPrediction_CI.xls --out reviewed
```

Supply the tab-separated upstream file, even if its suffix is `.xls`. For multiple rows use distinct region and allele pairs. Reversing a duplicate pair is not allowed. Required fields are `region`, `HLA_A_type1`, `HLA_A_type2`, `LossAllele`, `KeptAllele`, `PVal_unique`, `numMisMatchSitesCov`, and both `HLA_type1copyNum_withBAFBin` and `HLA_type2copyNum_withBAFBin` with their respective `_upper` fields. Optional `sequenza_minor` holds the nonnegative integer minor copy number from [Sequenza](sequenza.md) for the same sample and locus. Use `NA` for missing measurements or role assignments.

The [P137 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/#Sec18) describe strict thresholds. The article does not identify an exact LOHHLA revision or name the output columns. This implementation uses the paired unique P value, covered mismatches and binned estimates with allele fractions according to the [upstream field descriptions](https://bitbucket.org/mcgranahanlab/lohhla/src/00744c559ba40f4fc728744978f7274b795eeb24/README.md).

| Check | Criterion |
| --- | --- |
| Allelic imbalance | P < 0.01 |
| LOHHLA candidate | Imbalance, lost copy < 0.5, its upper confidence limit < 0.7, kept copy > 0.75 and more than 10 covered mismatches |
| Sequenza candidate | Minor copy number equals zero |

Read each check in `review.tsv`. A missing required measurement leaves the corresponding candidate unknown. `INCOMPLETE` means at least one candidate is unknown. `BOTH` and `NEITHER` describe agreement. **Review LOHHLA_ONLY and SEQUENZA_ONLY manually** with the original evidence, purity and regional data.

## Verification and discrepancies

Use Python 3.11+, Java, base R and your own permitted local copy of the upstream `example-file/correct-example-out` directory. The [upstream terms](https://bitbucket.org/mcgranahanlab/lohhla/src/00744c559ba40f4fc728744978f7274b795eeb24/README.md) restrict the tool to personal internal academic noncommercial use and prohibit forwarding. The repository contains no LOHHLA distribution or example data. Skip this comparison if the files are unavailable. The independent [study outcome audit](hla-copy/p137_outcomes.py) can run separately with public network access.

```sh
python -B docs/literature/hla-copy/verify.py --jar "$JAR" --example "$PRIVATE_EXAMPLE" --out comparison.json
python -B docs/literature/hla-copy/p137_outcomes.py
```

The comparison checks 14 file hashes. Only depths, positions, unique counts, library totals and model settings enter the calculation. The [archived results](https://github.com/mskcc/lohhla/tree/2930355d8745dc2077b997f5ac6bc1f71d7bef9f/example-file) use ploidy 1.8. The [later example edit](https://github.com/mskcc/lohhla/commit/61f4675cdee9ee7440fae50072552b9e7066fdd1) changed it to 2.0. **Do not change the sample's ploidy to force agreement.**

- At 1.8 all 92 site records (2,116 fields) and 39 prediction fields agree with the archived output. Numerical tolerances are 2 × 10⁻¹¹ absolute for ordinary values and relative for P values.
- At 2.0 all 736 site copy estimates and 24 summary copy statistics differ from the archive. The independent [R comparison](hla-copy/profile.R) checks those quantities using published depth statistics at both settings. All four P values agree at both settings.
- The [EPICC release](https://data.mendeley.com/datasets/cjfmmc95dm/2) and [authors' example tables](https://github.com/elakatos/EPICC_immune_analysis/tree/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/EPICC_example) provide 495 sample labels across 29 patients. Of 228 deeply sequenced samples, 25 have a loss label, 29 have imbalance and 174 have neither label. The 25 losses agree with 18 concordant cases plus seven manually accepted cases. Three low-pass samples retain a separate weak-evidence label.
- **Unresolved denominator.** Six patients have a deep sample labeled with loss. The paper discusses five cancers in its clonality analysis. The public outcome table alone cannot explain the difference or recover sample-specific manual decisions. No original matched-pair study run has been reproduced.
