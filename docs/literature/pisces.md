# Pisces quality review and P056 sample summaries

[P056](https://doi.org/10.1038/s41586-025-09762-w) used Pisces 5.2.10.49 on a mouse hybridization capture panel. The study ran the normal samples in two modes. The [authors’ scripts](https://github.com/fcLourenco/ENU_mutagenesis_decay_driver_mutations/tree/2dddfc4f3da6a553f26e5d65b44784e394f89aef/Hyb_capture_variant_calling/scripts/pisces) specify somatic and diploid modes and minimum base quality 30. The versioned [option parser](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/CommandLine.Options/ParserUtilities/VariantCallingOptionsParserUtils.cs) maps diploid to the threshold model. The [parameter code](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/Pisces.Domain/Options/VariantCallingParameters.cs) uses minimum base quality as the initial noise score unless overridden.

The Java command reviews the numerical evidence for an **existing label** on anonymous counts. Its second operation summarizes already published fractions. These operations need only the project JAR. Neither accepts genomic formats. They omit stitching, classification, positional adjustments, annotation, study filtering and clinical interpretation.

**Check warnings before using results.** SKIP3 means a required file is absent. Restore the named file before retrying. FAIL2 means a count, category, label, fraction or computation failed validation. Inspect `WARNINGS.md` and `analysis-status.json`, correct the issue and choose a fresh output directory. Review zero-depth rows, missing calls, inactive calibration and low recalibrated scores even after a successful run.

## Score counts

```sh
java -jar omicsmatic.jar pisces score --input counts.tsv --out review
java -jar omicsmatic.jar pisces score --input counts.tsv --profile profile.tsv --out recalibrated
```

Use the installed JAR and UTF-8 tab-delimited tables with headers. Gzip input is supported. Use anonymous identifiers beginning with a letter, digit or underscore, followed by letters, digits, underscores, periods or hyphens. Limit these identifiers to 128 characters. Reserve `NA` for missing data and supply complete rows.

| Column | Input |
| --- | --- |
| `id` | Unique observation identifier |
| `category` | Opaque category identifier matching the optional profile |
| `support`, `depth` | Integer support for the reported class member and total count, with 0 ≤ support ≤ depth ≤ 1,000,000. For a reference row use reference support. |
| `noise_q` | Initial integer Phred noise score in [0, 100] |
| `label` | Supplied `hom-ref`, `hom-alt`, `het` or `no-call` |
| `lod` | Target fraction in (0, 1] supplied to the somatic calculator |

`score.tsv` reports the original quality and two conditional class scores. A shared input label lets you compare the numerical models. Different original labels require separate rows. `summary.tsv` records the number of updates, low recalibrated scores, no-calls and zero-depth observations.

- [Quality](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/Pisces.Calculators/VariantQualityCalculator.cs) uses the inclusive Poisson upper tail with mean depth × 10^(−noise_q/10). The original switches to a corrected log mass when subtraction loses the tail. The Java review retains that switch, bounds the score to [0, 100] and rounds ties to even.
- [Somatic quality](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/Pisces.Genotyping/Somatic/SomaticGenotypeQualityCalculator.cs) uses the quality directly for the mixed label. For a homogeneous label it tests the complementary count against the supplied target. It preserves single-precision intermediate counts and the [historical change in the gamma normalizer](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/Pisces.Calculators/stats/Poisson.cs) at shape 700. This can cause a discontinuity. If the lower series does not converge in 300 terms, the command reports FAIL2.
- [Diploid quality](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/lib/Pisces.Genotyping/Thresholding/DiploidGenotypeQualityCalculator.cs) uses a floored log-likelihood ratio with class-specific Poisson and binomial models. The mixed-label comparator changes at a supplied support fraction of 0.5. Both model scores are bounded to [0, 100] and start at zero for no-call or zero-depth records.

### Optional basic recalibration

Supply a single profile per run with columns `category`, `count`, `possible`. Include exactly 12 distinct category labels, including zero counts. Counts are disjoint nonnegative integers and must sum to at most the common positive denominator. Use the complete historical profile, even when reviewing only a subset of observations.

The [basic recalibration](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/exe/VariantQualityRecalibration/QualityRecalibration.cs) uses [version defaults](https://github.com/Illumina/Pisces/blob/be8830fbffc15425335e42bcdb016328bf1fe484/src/exe/VariantQualityRecalibration/VQROptions.cs). It drops the highest and lowest two category counts to compute the middle eight’s mean and population standard deviation. It updates any of the twelve counts strictly above the mean plus twice that deviation. The new noise score truncates the Phred transformation of 0.01 plus the category rate. The initial row score and the profile baseline are separate quantities.

Review `calibration.tsv` for the threshold and each affected category. For updated rows Pisces replaces any existing class quality field with the revised quality. The final columns show this overwrite for each mode. `new_low_q` marks an updated score below 30. It says nothing about independent filters. Unchanged rows retain their original scores.

## Check the P056 figure

```sh
java -jar omicsmatic.jar pisces summarize --input fractions.tsv --out sample-review
```

Supply columns `cohort`, `sample`, `fraction` with a fraction in [0, 1]. Equal observations retain their multiplicity. `summarize.tsv` reports the count and arithmetic mean for each cohort and sample pair in first occurrence order.

The [Extended Data Figure 3 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12804087.1/41586_2025_9762_MOESM11_ESM.xlsx) contains 14,406 entries in panel a across 313 groups. Panel c identifies 239 of those groups, represented by 11,122 entries. For this subset all 239 counts and means matched, with maximum absolute mean difference below 5 × 10⁻¹⁶. The three panel d totals also sum to 11,122. The other 74 groups remain separate. Published fractions alone cannot reconstruct the original count and calibration inputs.

## Independent checks

Run [verify.py](pisces/verify.py) with Python 3, SciPy, openpyxl and an installed .NET 6 SDK and runtime. The script reads hash-checked public inputs from the source directory or obtains missing files in temporary storage. It calls the [original numerical libraries](https://github.com/Illumina/Pisces/releases/tag/v5.2.10.49) on synthetic counts, with no original study pipeline execution. If installation or execution is disallowed, skip this verification and retain that limitation.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The original 5.2.10.49 DLLs and Java agreed on 9,888 integer comparisons across 824 synthetic records and three profiles. There were 204 recalibrated rows across these profiles. SciPy independently matched all 824 capped Poisson scores. Compiling against .NET 6 produced CS1701 compatibility warnings for the older System.Runtime references. The numerical comparisons passed in this environment. These tests cover the specified labels and finite controls. Java and .NET math libraries may differ near rounding boundaries.
