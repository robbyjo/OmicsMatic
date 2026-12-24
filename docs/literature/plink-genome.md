# Estimate genome-wide pairwise sharing with PI_HAT

Use `plink-tools --task genome` for a native Java analysis of prepared human autosomal hard calls. This computes PLINK 1.9 genome-wide identity-by-descent estimates. [KING-robust](plink-king.md) is a separate estimator with different thresholds. For the original executable, pedigree columns and captured reports see [PLINK relatedness](PLINK_RELATEDNESS_CHECKPOINT_2026-11-19.md).

**Before using any flags**, verify the ancestry and frequency cohort, marker QC, LD pruning and pairwise overlap. Inspect `analysis-status.json`, `WARNINGS.md`, `expectations.tsv` and `pairs.tsv`. Protect FID and IID as individual-level data. No participants are selected for removal automatically.

## Screen a cohort

```sh
java -jar omicsmatic.jar plink-tools --task genome --bfile data --out screen --cutoff 0.125 --boundary gt --report flagged --no-config --no-log
```

The example uses a strict threshold. For example, 0.12501 passes even if a four-decimal report displays 0.1250. Choose the cutoff from the analysis plan and apply it to the unrounded PI_HAT. Reconstructing a cutoff decision from an existing printed `.genome` row may be impossible.

- `--bfile data` reads a variant-major binary `data.bed` and six-column `data.bim` and `data.fam`. Supply diploid biallelic calls on human autosomes 1 through 22 in chromosome and nondecreasing base-pair order. Do not include unplaced, sex chromosome or mitochondrial markers. Check repeated SNPs before use. Each BIM row contributes separately.
- `--keep FILE` selects unique FID IID pairs without a header. Retained samples stay in FAM order. Verify unmatched IDs in the warnings. This option changes the frequency cohort as well as the tested pairs.
- Frequencies use retained founders (both parent IDs equal to 0). `--nonfounders yes` includes all retained samples in the frequency calculation. All retained samples participate in pair comparisons in either mode. External frequencies, phenotype and pedigree classification, segments, dosage conversion and ancestry matching are outside this task.
- `--mode bounded` applies PLINK's ordered bounds and rescaling. `--mode unbounded` retains raw estimates, including negative values. `--mode nudge` first applies the bounds and then, when Z2 exceeds PI_HAT squared, sets the three probabilities to the binomial proportions for the same PI_HAT.
- `--ppc-gap BP` defaults to 500000 **base pairs**. The upstream PLINK flag takes kilobases. This affects PPC and RATIO only. Zero still skips other events at the identical position.
- `--min` and `--max` filter estimates inclusively. When one is given, the missing bound defaults to −1 or 1. Both must be in [−1,1]. Omit both to retain the full unbounded range.
- Supply `--cutoff` in [0,1] with `--boundary gt` (strictly greater) or `ge` (greater or equal). `--report all` is the default. `--report flagged` keeps flagged pairs within the requested bounds. Both retain unresolved pairs for review. To screen every pair above the cutoff, omit the optional bounds.

## Read the output

The model uses mean finite-sample genotype sharing probabilities under IBD0 and IBD1. Only polymorphic loci with at least four called frequency-cohort alleles contribute to those expectations. `expectations.tsv` reports all five probabilities and counts of informative, fixed and low-count loci. The pairwise calculation includes every jointly called marker, even when omitted from expectations.

| Field | Interpretation |
| --- | --- |
| N, IBS0, IBS1, IBS2 | Jointly called sites and the counts sharing zero, one or two alleles by state. The three counts sum to N. |
| Z0, Z1, Z2 | Estimated fractions sharing zero, one or two copies by descent. |
| PI_HAT | Z2 + Z1 / 2 before report rounding. |
| DST | Allele sharing by state, 1 − (2 × IBS0 + IBS1) / (2 × N). |
| HOMHOM, HETHET | Thinned counts of opposite homozygotes and shared heterozygotes. After a counted event, the next must be on a new chromosome or more than the gap away. |
| PPC, RATIO | Pairwise population concordance statistic and HETHET / HOMHOM. Without events PPC is NA. Without opposite homozygotes RATIO is NA. |
| STATUS, FLAG | OK or UNRESOLVED. FLAG is yes or no when a screen was requested and an estimate exists. Otherwise it is NA. |

**SKIP3, exit 3.** Restore missing files or correct the retained cohort and marker coverage. A model with only singleton minor alleles cannot identify Z0. An unpartitioned scan without estimable pairs is skipped. No estimate table is admitted.

**FAIL2, exit 2.** Correct the named settings, malformed files, chromosome order or allocation issue. Retry with a new output directory. A nonempty destination is never overwritten.

**Exit 0 with warnings.** A pair without jointly observed markers is unresolved. Check each such pair before selection. The absence of reported flags does not prove absence of relatedness. Check for very small N even when the program can calculate a value.

## Larger cohorts

For K parts, run the same command K times with `--part I --parts K` for I from 1 to K. Give each run its own destination. All parts must use the same full cohort, input digests, eligibility, options and version. Check the pair intervals in the manifests, then concatenate tables in part order with a single header. Splitting the samples with `--keep` would lose cross-sample pairs and change the model.

The panel uses two packed bits per person per marker plus four bytes per marker for PPC offsets, rounded up to whole words per person. Allow additional heap for metadata, the JVM and reports. Partitioning divides the upper triangle of pairs, with the full panel loaded in each process. Pair processing is quadratic in sample count. A filtered report saves output space and avoids PPC calculations on filtered rows.

## Study evidence

The catalog has 104 PLINK and PLINK2 uses across 82 papers. The following five were checked against the full text for this operation. Only R015 explicitly names `--genome` here. These methods do not establish the original retained samples or a unique tie-breaking rule.

| Study | Strict cutoff | Context |
| --- | ---: | --- |
| [R015](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) | 0.125 | Post-imputation PLINK `--genome`. The relatedness paragraph prints version 1.09. |
| [P019](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/) | 0.1875 | ROSMAP PLINK IBD. Keep the KING checks on other cohorts separate. |
| [P175](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) | 0.185 | All-pairs IBD within PLINK 1.9 QC. The authors removed one person per related pair. |
| [P243](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/) | 0.125 | LD-pruned markers and cross-cohort overlap checks. The estimator is unspecified. |
| [P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) | 0.25 | PI-HAT exclusion before regression. The estimator is unspecified. |

## Reproduce the software comparison

The Java moments and PPC calculations adapt PLINK 1.9 code, copyright (C) 2005-2026 Shaun Purcell, Christopher Chang, under the [GNU GPL version 3 or later](../../LICENSE).

See [results and source hashes](plink-genome/RESULTS.json), [PLINK's manual](https://www.cog-genomics.org/plink/1.9/ibd), [the finite-sample model](https://github.com/chrchang/plink-ng/blob/665f8a68ffe9f7870c5b1888b2bed44304325aa7/1.9/plink_calc.c#L4840-L4896) and [the pair calculation](https://github.com/chrchang/plink-ng/blob/665f8a68ffe9f7870c5b1888b2bed44304325aa7/1.9/plink_calc.c#L4381-L4459). The native analysis has no external runtime dependency.

For comparison only, use Python 3.11 or newer and the project-pinned PLINK 1.9.0 Windows binary dated 27 September 2026 at PRIVATE_HOME/plink1/plink.exe. Follow the [installer](../../tools/literature/install_plink.py) where permitted. If unavailable, skip the original run. The [independent arithmetic check](../../tools/literature/plink_genome/precision.py) runs with just Python, Java and the JAR.

```sh
python -B tools/literature/plink_genome/compare.py --java JAVA_EXE --jar omicsmatic.jar --home PRIVATE_HOME --report comparison.json
python -B tools/literature/plink_genome/precision.py --java JAVA_EXE --jar omicsmatic.jar --report precision.json
```

The [comparison driver](../../tools/literature/plink_genome/compare.py) generates all data locally. For the example above, run the following in an empty working directory containing only the JAR and a copy of the driver. This creates data.bed, data.bim, data.fam and keep.txt.

```sh
python -B -c "from pathlib import Path; from compare import generate; generate(Path.cwd())"
```

The synthetic screen retains 57 of 561 pairs. Seven parts reproduced those rows in order. Across 11 profiles, 5,397 pair results matched PLINK at printed precision. PLINK's own range filters supplied 3,081 threshold decisions. The independent check used sampling without replacement and exact fractions for 5,592 unrounded values. The largest absolute difference was below 5.56 × 10⁻¹⁴. No participant-level replication, historical version equivalence or full PLINK replacement is claimed.
