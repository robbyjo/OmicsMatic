# GATK heterozygous sites for matched exomes

**Check `WARNINGS.md` and `site-summary.tsv` before using the selected sites.** A normal heterozygote with no tumor reads has no measured tumor allele fraction. Review pairing, base calls and coverage. A skewed fraction alone cannot establish loss of heterozygosity (LOH). No LOH or clinical call is made.

[Stiff et al. (R006)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) describe Churchill for paired exomes. Their [supplementary methods, PDF page 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) report GATK copy-number analysis with in-house visualization. The exact release, genotyping parameters and LOH decision rule for that step are unspecified. This Java 17 command implements the single-case site selection step in [GATK 4.1.9.0](https://github.com/broadinstitute/gatk/blob/4.1.9.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/ModelSegments.java) and [4.7.0.0](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/utils/genotyping/NaiveHeterozygousPileupGenotypingUtils.java). The study-specific Churchill deployment and patient-level LOH decisions remain unverified.

## Select sites without installing GATK

The examples use the public GATK exome controls named in [inputs.json](../../tools/literature/gatk_cn/inputs.json), saved in `reference/`. Replace the JAR path and choose a new output directory for each run. Keep individual sample data and outputs private.

```sh
java -jar omicsmatic.jar gatk-tools --method genotype-hets --tumor-counts reference/tumor.tsv --normal-counts reference/normal.tsv --ratios reference/ratios.tsv --out paired --no-config --no-log
java -jar omicsmatic.jar gatk-tools --method genotype-hets --tumor-counts reference/tumor.tsv --ratios reference/ratios.tsv --out tumor --no-config --no-log
java -jar omicsmatic.jar gatk-tools --method genotype-hets --tumor-counts reference/tumor.tsv --normal-counts reference/normal.tsv --gatk-version 4.1.9.0 --out counts --no-config --no-log
```

Prefer a matched normal when available. The command infers heterozygosity from that sample and carries the selected coordinates into the case even if the case allele balance changed. With no normal, genotyping uses tumor counts directly and may miss inherited heterozygotes. The [GATK ModelSegments guide](https://gatk.broadinstitute.org/hc/en-us/articles/360057439631-ModelSegments) discusses the effects of a missing normal and target coverage.

Use original uncompressed GATK TSVs with SAM sequence dictionaries and one sample per input. See the [input columns](gatk-copy-number.md#run-a-model-or-call-existing-segments). Use one-based positions, dictionary order, matched reference bases and distinct normal and tumor sample IDs. Each pileup may report a different alternate base. Inspect the two bases before comparing fractions. Supply the denoised ratios to restrict sites to the inclusive spans used for segmentation. Without ratios the test includes off-target sites too.

| Option | Default | Interpretation |
| --- | --- | --- |
| `--gatk-version` | 4.7.0.0 | Select behavior for 4.7.0.0 or 4.1.9.0. This standalone operation runs in Java. |
| `--minimum-total-allele-count-normal` | 30 | Minimum reference plus alternate count in the matched normal. Omit for a tumor-only run. |
| `--minimum-total-allele-count-case` | 0 | Minimum case depth. With a normal, 4.7.0.0 requires zero. In 4.1.9.0 a positive value may remove cases from the export while keeping their normal rows. |
| `--genotyping-base-error-rate` | 0.05 | Bound on the homozygous tails. Use an error rate strictly between 0 and 0.5 for a meaningful split. The upstream argument accepts [0,1]. |
| `--genotyping-homozygous-log-ratio-threshold` | −10 | Select only log ratios strictly below this value. |

For reference count r and alternate count a, the binomial likelihood over allele probability integrates in proportion to a Beta(r+1, a+1) density. For error rate e and cumulative distribution F, GATK compares the natural log of (F(e) + 1 − F(1−e)) with the natural log of (F(1−e) − F(e)) by subtraction. The implementation preserves that order. Subtracting values close to 1 can produce a zero tail. Negative infinity passes a finite cutoff, positive infinity and NaN fail. Check reported nonfinite values and do not treat their magnitude as measured evidence.

## Interpret outputs

* `sample.hets.tsv` and the paired `sample.hets.normal.tsv` preserve the original sample metadata and the selected counts. Join by chromosome and position. Empty results retain headers.
* `site-review.tsv` includes every count site. Read the target indicator, genotyping sample, per-sample alternate fractions, log ratio, selection flags and reason. NA denotes an unavailable fraction or unperformed test. Outside-target status takes precedence in the reason column. An interval check uses only coordinates.
* `site-summary.tsv` lists both selection counts, zero-depth sites, alternate-base disagreements and nonfinite scores. NO_RESULT means no retained case site has read support. Check inputs before proceeding. Exit 3 means restore an unavailable file. Exit 2 means check options, ordering, dictionary, sample IDs, overlap, alignment of paired sites or runtime errors. Always retry in a fresh directory.

For the [upstream segmentation adapter](gatk-copy-number.md), provide the original counts to `gatk-tools --method model-segments`. When counts are present, the adapter now independently checks the upstream exported sample IDs, sequence dictionaries and every selected count row against Java. A discrepancy stops the run. Read the two review tables with `regions.tsv`. Confirm purity, ploidy, coverage and normalization separately. Skip model fitting if the pinned runtime is unavailable.

## Reproduce the checks

The [genotyping comparison](../../tools/literature/gatk_cn/hets.py) uses Python 3.11 or newer, Java 21 and official local GATK JARs verified by digest. See [installation and file names](gatk-copy-number.md). The second command also checks the published workbook and the fitted model tables.

```sh
python -B tools/literature/gatk_cn/hets.py --java JAVA --jar JAR --gatk419 GATK419 --gatk470 GATK470 --inputs reference --report hets.json
python -B tools/literature/gatk_cn/compare.py --java JAVA --jar JAR --gatk419 GATK419 --gatk470 GATK470 --inputs reference --report comparison.json
```

The matched public control retained one of 196 sites. Tumor-only selection retained two. Of the 196 positions, 193 were outside the supplied ratios. With a case minimum of 90 in paired mode, 4.1.9.0 retained one normal and zero case sites. Version 4.7.0.0 rejected that option. The native command treats the rejection as an invalid option (exit 2). The original process returned 3.

Across both releases, 11 accepted runs covered 2,004 site decisions, including repeated controls and two 120-site synthetic challenges. Independent decimal binomial sums checked 156 threshold decisions. Twenty synthetic scores were nonfinite. The observed selections still agreed with the independent calculation at the tested settings. These checks concern software behavior. The [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) reports event counts and does not supply the matched pileups needed to repeat this step for the study.
