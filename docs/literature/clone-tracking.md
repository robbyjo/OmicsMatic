# Tracking supplied human clone estimates

[Count recurrent genes by patient](aml-recurrence.md) and audit R006 Tables 1 and 3. Confirm the FLT3 denominator and the two frequency-only participants.

In [R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/), Churchill handled reference alignment, duplicate removal, germline and somatic small-variant calling, copy number, loss of heterozygosity and clonal predictions. The recurrence analysis uses separate post-call criteria. Its inputs require prior review. The original Churchill deployment and study-specific filters remain unverified.

[R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) describes paired diagnosis and relapse observations for 18 people and single-cell profiles for three. Its [supplementary methods, PDF pages 9–12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=9) describe custom SuperFreq processing and downstream review of Tapestri calls. The [linked scripts](https://www.synapse.org/Synapse:syn53222724) cover other analyses. The authors' exact SuperFreq adjustments and patient-level inputs were unavailable for this replay.

For targeted MiSeq data use the [human cancer panel aligner](isis.md). Check the original manifest and inspect unresolved pairs before downstream analysis. Keep R006 hg38 targeted sequencing separate from the hg19 single-cell study.

For HDF5 input, [check Tapestri v2 DNA exports](tapestri.md) first. Choose original or masked calls explicitly and supply reviewed marker annotations.

The three operations below take separate tab-separated tables of already computed numerical observations. Use opaque, nonidentifying labels. They do no sequencing, primary genotype calling, copy-number fitting, disease prediction or clinical interpretation. All examples are synthetic.

## Track events across samples

Supply one subject per run. Use unique events and complete pairs of columns per sample in time order. Supply estimated clonal fractions and standard errors, both on the fraction scale. A variant allele fraction alone is insufficient. Do not substitute zero for an absent measurement.

```text
event	visit1.fraction	visit1.se	visit2.fraction	visit2.se
e01	0.85	0.02	0.76	0.03
e02	0.84	0.03	0.75	0.02
e03	0.08	0.04	0.42	0.03
```

```sh
java -jar omicsmatic.jar clone-tracking track --input estimates.tsv --out tracking
```

- Supply at least two samples and 1–1,000 events. The implementation covers the [unbatched SuperFreq core](https://github.com/ChristofferFlensburg/superFreq/blob/fe1831601d8f5399e86cf20d2e41c4a4f2c0fa52/R/getStories.R#L708-L894) for complete estimates in [0,1] and positive finite standard errors from 10⁻¹² through 10⁶. Invalid estimates stop the analysis.
- Each candidate merger pools the event fractions separately per sample with inverse variance weights. Within each proposed child group, combine two-sided normal tail probabilities of standardized residuals from the pooled mean with Fisher's method. The smallest combined probability over samples and groups determines the absolute two-sided normal quantile used as the distance. Merge the nearest pair strictly below `--cutoff` (default 2.3263478740408408), recomputing distances after each merge. Input order breaks ties.
- `merges.tsv` names a representative event on each side and records the distance. `members.tsv` gives assignments. `clusters.tsv` includes the initial parent, event count and first-to-last change in fraction. Cluster numbers are local to a run. `trajectories.tsv` gives inverse-variance means and standard errors per sample.
- An initial parent has larger summed fraction and its upper estimate exceeds the child's lower estimate in every sample, using 1.5 standard errors. The public routine propagates descendant links in cluster order and assigns shared descendants to the first eligible branch in decreasing order of total fraction. `violation=1` means immediate child lower bounds, floored at zero and summed, exceed the parent upper bound for that sample. **Inspect all violations before interpreting the grouping.** The upstream pruning heuristic requires event-specific genomic information. This implementation leaves flagged estimates visible and does not perform pruning, reassignment, germline identification or reconstruction of the authors' final trees.

## Summarize existing single-cell calls

Use one specimen. Provide a prepared table with one unique cell per row, one column per marker, and categorical calls `0`, `1`, `2` or `NA`. The marker file must cover exactly the matrix columns. Supply the externally determined variant allele fraction (`vaf`) and three 0/1 annotation flags. Set `reviewed` to 1 for markers that passed the supplied review. No visual review, native Tapestri file import or Tapestri execution occurs.

```text
cell	m1	m2
c1	1	2
c2	0	0
c3	1	NA
```

```text
marker	nonsynonymous	intronic	reviewed	vaf
m1	1	0	1	0.18
m2	1	0	1	0.02
```

```sh
java -jar omicsmatic.jar clone-tracking cells --input calls.tsv --markers markers.tsv --filter both --out profiles
```

Keep reviewed, nonintronic, nonsynonymous markers. The paper joins VAF below 1% and calls in fewer than 50% of cells with the word “and.” Explicit `--filter both` uses that conjunction. `--filter either` tests the stricter interpretation in which either failure excludes a marker. Equality passes each threshold.

`markers.tsv` records the decision and one-based bit position for each retained marker in input column order. `profiles.tsv` counts exact binary patterns. Calls 1 and 2 both encode presence. Preserve leading zeros when importing profiles. Cells missing any retained marker are excluded from pattern counts. Reported fractions use either complete cells or all input cells. These descriptive patterns do not establish lineage.

## Audit supplied exome event annotations

```text
sample	event	quality	max_population_af	normal_present	alt_count	vaf	coding	splice_distance
D	e01	100	0.00009	0	4	0.02	1	NA
R	e01	115	0.00010	0	9	0.05	1	3
```

```sh
java -jar omicsmatic.jar clone-tracking screen --input reviewed.tsv --out screened
```

Use the R006 exome SNV criteria only. `screen.tsv` records all failed checks. Passing requires site quality ≥100, maximum population frequency <0.0001, absence in normal data, alternate count ≥4, VAF ≥0.02, and either a coding annotation or supplied splice-site distance ≤3 bases. Missing distance (`NA`) cannot establish splice eligibility. This is separate from the targeted-amplicon criteria and unspecified custom SuperFreq filters. The screen does not generate inputs for `track`.

**Check `WARNINGS.md` and `analysis-status.json`.** Exit 3 (`SKIP3`) means a required file is unavailable. Restore the indicated file. Exit 2 (`FAIL2`) means invalid flags, data or a failed calculation. Check headers, identifiers, units, finite uncertainties and matrix completeness. Retry in a fresh output directory. Failed analyses publish no result tables. A successful run may still contain warnings or empty filtered tables.

## Verify the implementation

Use Python with Pillow and pdfplumber, plus R with its standard parallel package. The [verifier](clone-tracking/verify.py) checks source hashes before evaluating the original selected statistical functions from [getStories.R](https://github.com/ChristofferFlensburg/superFreq/blob/fe1831601d8f5399e86cf20d2e41c4a4f2c0fa52/R/getStories.R), [matchFlagVariants.R](https://github.com/ChristofferFlensburg/superFreq/blob/fe1831601d8f5399e86cf20d2e41c4a4f2c0fa52/R/matchFlagVariants.R) and [runDEexon.R](https://github.com/ChristofferFlensburg/superFreq/blob/fe1831601d8f5399e86cf20d2e41c4a4f2c0fa52/R/runDEexon.R). Choose an existing writable scratch directory. Files absent there are fetched from the pinned public sources.

```sh
python -I -B -X utf8 docs/literature/clone-tracking/verify.py --source SCRATCH \
  --java /path/to/java --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --out new.json
```

The direct R comparison uses 31 synthetic events, three visits, three cutoffs and varying event order. It compares merger distances, assignments, initial parents and numerical trajectories. The verifier separately checks each parent constraint. For [R006 Fig. 1b](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_Fig1_HTML.jpg), the verifier reads the color at each of 30 matrix positions and checks the 11 profiles across the three panels. It supplies one representative per displayed column and synthetic passing annotations. No cell counts were inferred from bar heights. This validates pattern encoding only. The authors' original cell calls and paired clonal estimates were not recovered.
