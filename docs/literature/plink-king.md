# Screen human samples for relatedness with KING-robust

For PLINK 1.9 genome-wide IBD and PI_HAT thresholds, use the [native genome command](plink-genome.md). Keep the two estimators and their cutoffs separate.

Use `plink-tools --task king` to compute kinship from a human autosomal PLINK 1 binary fileset. It runs in Java with no installed KING or PLINK runtime. Start with harmonized, diploid, biallelic hard calls. Select a cohort and an appropriate marker panel before screening. The command uses every BIM row and rejects chromosomes outside 1–22. It does no strand alignment, imputation, ancestry inference, filtering or LD pruning. Check missingness and repeated or highly correlated markers before interpreting the estimates.

**Read WARNINGS.md and analysis-status.json before using any output.** A flag indicates a comparison to a cutoff. Review genotype quality, joint coverage and the intended population before treating a flag as evidence of a relationship. The [PLINK 2 documentation](https://www.cog-genomics.org/plink/2.0/distance#king) discusses the effect of differing parental ancestries on these estimates. Protect individual-level reports.

## Pick a study rule

The cutoff is a decimal from 0 to 0.5. Choose `gt` to flag a ratio strictly greater than the cutoff or `ge` to include equality. Use the reported decimal directly. For example, at exactly 0.0442 the R022 rule passes the pair and the R051 rule flags it.

| Source | Comparison and scope | Options |
| --- | --- | --- |
| [R048, UK IBD quality control](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) | ≥0.345 within a study, ≥0.177 between studies | `--cutoff 0.345 --boundary ge --groups cohorts.tsv --cross-cutoff 0.177` |
| [P123, Japanese cohorts](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/) | >0.354 for duplicates in both datasets | `--cutoff 0.354 --boundary gt` |
| [P123, HLA analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/) | >0.0884 in dataset 1 only | `--cutoff 0.0884 --boundary gt` |
| [P104](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) and [P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) | >0.177 for high relatedness | `--cutoff 0.177 --boundary gt` |
| [R022, cohort QC](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/) | >0.0442 within each dataset | `--cutoff 0.0442 --boundary gt` on each dataset separately |
| [R051, UK Biobank eligibility](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) | Requires a value below 0.0442 | `--cutoff 0.0442 --boundary ge` |

R048 cites KING 2.2.4. P123 reports the PLINK 2 estimator. R051 describes eligibility. These examples implement the specified comparisons. Exact historical settings, retained samples, and exclusion order cannot be recovered from those numbers alone. For example, [P130](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/) preferred NACC records for people in both NACC and ROSMAP. The greedy procedure has no such preference.

## Run the screen

Supply `panel.bed`, `panel.bim` and `panel.fam` under one prefix. Each optional `--keep` line is one FID and IID separated by spaces or tabs, without a header. Keep lists preserve FAM order. Check warnings about absent IDs. The optional groups file needs exactly one row per retained sample. Use tabs and this header.

```text
FID	IID	GROUP
F1	A	study1
F1	B	study2
0	C	study1
```

Group labels indicate cohort membership. They change the cutoff only. A sample with the same IID in a different family is a distinct record. Preserve literal FID and IID values across files. Supply both `--groups` and `--cross-cutoff` together.

```sh
java -jar omicsmatic.jar plink-tools --task king --bfile panel --cutoff 0.354 --boundary gt --out duplicates
java -jar omicsmatic.jar plink-tools --task king --bfile panel --cutoff 0.345 --boundary ge --groups cohorts.tsv --cross-cutoff 0.177 --out cohorts
java -jar omicsmatic.jar plink-tools --task king --bfile panel --cutoff 0.0884 --boundary gt --selection prune --out selection
```

**Plan for a quadratic report.** With n selected samples, pairs.tsv contains n(n−1)/2 rows in lower-triangle FAM order. The later sample is first. The command reads the BED once per batch. The default `--batch-pairs 200000` can be changed to 1 through 1,000,000. Larger batches require more memory. Optional pruning also needs space for the graph. Check available disk and memory before using large panels.

## Interpret the values

Counts are restricted to sites called in both participants. NSNP is their number. HETHET counts shared heterozygotes, IBS0 counts opposite homozygotes, and HET1_HOM2 and HOM1_HET2 count the two orientations of a heterozygote paired with a homozygote. Let h1 and h2 be each participant's heterozygote count among these sites, m the smaller count, and d the sum of the two asymmetric counts.

* The default `--formula between` uses (2m − d − 4 IBS0)/(4m) for every pair, as in PLINK 2.
* With `--formula pedigree`, matching nonzero FIDs use (HETHET − 2 IBS0)/(h1 + h2). Other pairs still use the minimum. Choose this only when FIDs reliably mark pedigrees. Two zero FIDs never establish shared family membership.

NUMERATOR and DENOMINATOR retain the exact ratio. The command compares those integers with the selected decimal threshold before rounding. KINSHIP is for display and can be negative. COMPARISON distinguishes equality from values above and below. An unresolved pair has no joint calls or a zero denominator and receives KINSHIP = NA. Check the denominator and counts even for a finite value.

**Resolve missing information before selection.** If any pair is unresolved, the optional pruning step is skipped and no selection files are admitted. With at least one informative pair, the pair report remains available with warnings. Exit 3 (SKIP3) indicates missing input or no usable comparisons. Restore the input or revise the cohort or panel. Exit 2 (FAIL2) requires correcting the named data, parameters or resource issue. Retry in a new directory.

With `--selection prune`, each flagged pair is an edge. Following [PLINK 2's greedy procedure](https://github.com/chrchang/plink-ng/blob/master/2.0/plink2_matrix_calc.cc#L263-L369), the algorithm removes the neighbor of the first degree-one sample. If none exists it removes the first sample of highest degree. Ties follow FAM order. It stops when no flagged edge remains. The procedure can retain fewer than the maximum possible number of participants. Review pruning.tsv for the removal order and degrees. Both keep.tsv and remove.tsv include headers. Omit the first line before passing a reviewed list to the headerless `--keep` option. No fileset is changed.

## Reproduce the software comparison

Use Python 3.11+, Java 17+ and the [pinned Windows PLINK 2 build](../../tools/literature/plink-runtime-lock.json). For the public panel, restore just the three GEUVADIS files in the [reference list](../../tools/literature/plink_het/references.json) to INPUTS. Use a private directory and a new destination for each test. Skip the comparison if prerequisites are unavailable. Only the comparison scripts need PLINK 2.

```sh
python -B tools/literature/king_native/verify.py --java JAVA_PATH --jar omicsmatic.jar --plink2 PLINK2_PATH --work synthetic
python -B tools/literature/king_native/panel.py --java JAVA_PATH --jar omicsmatic.jar --plink2 PLINK2_PATH --refs INPUTS --work control
```

The [synthetic verifier](../../tools/literature/king_native/verify.py) compares PLINK 2 counts and independently computes both formulas and exact decisions in Python, including threshold ties. The [public comparison](../../tools/literature/king_native/panel.py) checks all 98,790 pairs from 445 people and 367,759 chromosome 18 markers. Counts matched exactly and kinship agreed within printed precision. At >0.0884, three pairs were flagged and the same 442 samples were retained. This is an unpruned single-chromosome control. Do not use its exclusions as study QC decisions.
