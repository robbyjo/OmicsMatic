# Paired and multi-condition protein comparisons

`artms quantify-native` processes existing MaxQuant evidence with label-free artMS preparation and MSstats models in Java. Choose a design using the sample records. A repeated replicate number alone cannot establish pairing.

**Before interpreting the output, read `WARNINGS.md` and inspect the run assignments.** Use a new output directory. An unavailable input gives exit 3 (SKIP3). Restore the named file. Exit 2 (FAIL2) means the design, data or analysis failed. Check identifiers, coverage and residual variation and rerun. Failed runs publish no comparison tables.

## Choose the biological units

Supply [evidence and keys](../../artms.md) for a single fraction with light label `L`. Each selected raw file and run must be unique. Include a separate row in the keys for every measured run. These illustrative rows show a complete paired layout for two conditions.

```tsv
RawFile	IsotopeLabelType	Condition	BioReplicate	Run
file01	L	A	S1	R1
file02	L	A	S2	R2
file03	L	B	S2	R3
file04	L	B	S1	R4
```

- **Paired** requires the same `BioReplicate` for each observation of a subject. Use at least two verified subjects, each with one run in every selected condition. Ordering is immaterial. Duplicate cells and incomplete keys fail.
- **Independent** requires distinct `BioReplicate` values across all selected runs. Reusing a subject by accident fails. Technical injections do not add independent subjects.
- Without `--design`, the command accepts its original [one independent pair](artms-native.md). Only a single independent pair in the simple syntax generates the two-group planning and companion QC tables. Use the original workflow for technical replicates, multiple fractions or designs outside this scope.

## Supply comparisons

For a single paired contrast put `B-A` on one line in `pairs.txt`. For a joint fit, provide keys and measurements for each additional condition and add lines, for example `D-C`. Labels are unique and each group name uses letters, digits or underscores. Each line assigns +1 to the first condition and −1 to the second.

```sh
java -Xmx2g -jar omicsmatic-0.4.1.jar artms quantify-native --design paired --evidence evidence.txt --keys keys.tsv --contrasts pairs.txt --out paired-results --no-config --no-log
```

All pairs share the union of selected conditions. The command normalizes, summarizes and fits this dataset once. Other conditions are excluded. Adding another pair can change normalization, variance estimates and degrees of freedom for the original pair.

For a custom **MSstats weight matrix**, use a tab-delimited file with `Label` first. This is an extension of the Java command. The [artMS 1.18.0 source](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/artMS_1.18.0.tar.gz) uses pair names in the first column of its older tabular format and ignores numeric cells. Keep weighted files out of `artms prepare` and `artms quantify`.

```tsv
Label	D	B	A	C
B_A	0	1	-1	0
D_C	1	0	0	-1
interaction	1	-1	1	-1
average	0.5	-0.5	-0.5	0.5
```

Here `interaction` estimates (D − C) − (B − A). The last row compares the mean of C and D with the mean of A and B. Supply independent subject keys for the following example. Use `--design paired` with verified complete paired keys instead if applicable.

```sh
java -Xmx2g -jar omicsmatic-0.4.1.jar artms quantify-native --design independent --evidence evidence.txt --keys independent.tsv --contrasts weights.tsv --out joint-results --no-config --no-log
```

Column names bind the weights to conditions. Columns with all zero coefficients still contribute to normalization and model fitting. Use unique labels, no blank lines, and finite weights with both signs and sum zero. Keep a copy of the weights and subject keys with the results.

## Check support and fit quality

1. Review `msstats-input.tsv`, `contrast-weights.tsv` and the manifest. Every selected run must retain at least one usable protein summary. Losing an entire run fails the analysis. Missing protein-specific summaries are allowed and never filled with zero.
2. In `results/`, check `protein-runs.tsv`, `summaries.tsv` and `models.tsv`. The [summarization](native-summary.md) includes median normalization, censoring, imputation and median polish. [MSstats model selection](repeated.md) uses available summaries per protein. A complete paired design ordinarily fits a random subject intercept. Check boundary components, competing variance fits and missing degrees of freedom.
3. For paired fits, `paired-support.tsv` counts subjects with a summary in **every condition carrying nonzero weight** for that protein and label. This is a review filter. The fit still uses all available summaries. A usable summary can include imputation. Inspect measured counts separately.
4. `comparisons.tsv` retains all model rows. `finite-tests.tsv` excludes missing sides, invalid statistics, nonpositive standard errors, unconverged censored regression and paired comparisons with fewer than two complete subjects. The two-subject rule is an OmicsMatic review safeguard. Adjusted P values retain the Benjamini–Hochberg family for each contrast across proteins before review filtering. They do not control across labels. A signed infinite effect with adjusted P equal to zero indicates missing support. Never treat it as a discovery.

## Evidence and limits

The [P032 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) used artMS 1.18.0 and MSstats 4.8.7. [Deposited annotations](https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/12/PXD056255/2024-09-21-sdrf-2.sdrf.txt) contain replicate numbers but do not identify donors across conditions. The original evidence, keys, contrasts and configuration are still needed for [study replay](P032.md). The examples here assume no P032 contrast or pairing. The licensed MaxQuant search remains pending.

The [numerical checks](ARTMS-DESIGN.json) include 24 simulated runs with four conditions, six units per condition and 16 proteins. Both pair lists and reordered matrices were compared with independent R linear models. The paired control has positive subject variance and complete observations, so additive subject effects give the same contrast variances. There were 224 comparison rows across the four checks, including repeated contrasts in different input formats.

The separate [PXD002370 Ratio2 control](https://www.ebi.ac.uk/pride/archive/projects/PXD002370) uses the original six technical runs. Blocking by injection index is an artificial check. The joint workflow reproduced 12,764 protein-run summaries across the two designs. Of 2,212 comparisons, 2,206 passed independent review and 2,077 passed blocked review. Closed-form estimates for 1,924 complete, converged blocked fits agreed within 3.4 × 10⁻⁹ for standard errors. Review 965 boundary fits and seven competing variance fits before interpreting any result. One protein reached the censored regression iteration limit. These controls establish no biological effect.

### Reproduce the checks

Run the [R generator](../../../tools/literature/artms_native/design.R) and [Python verifier](../../../tools/literature/artms_native/verify_design.py) from the repository root with new output paths. Use Python 3.11 or later with assertions enabled. Extract `txt/evidence.txt` from [Ratio2_txt.zip](https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/11/PXD002370/Ratio2_txt.zip). The verifier checks its SHA-256.

```sh
Rscript --vanilla tools/literature/artms_native/design.R controls
python tools/literature/artms_native/verify_design.py --jar build/cli/omicsmatic-0.4.1.jar --controls controls --evidence txt/evidence.txt --out checked
```

For a second check of the same synthetic cases, use [MSstats 4.8.7](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/MSstats_4.8.7.tar.gz) with MSstatsConvert 1.10.5. The optional public mixed-model check uses lme4. The controls passed with R 4.6.2 for MSstats and R 4.6.1 with lme4 2.0.6 for the independent fit.

```sh
Rscript --vanilla tools/literature/artms_native/design.R original --msstats
Rscript --vanilla tools/literature/artms_native/design.R --blocked checked/blocked/results lmer.tsv
python tools/literature/artms_native/verify_design.py --jar build/cli/omicsmatic-0.4.1.jar --controls controls --original original --lmer lmer.tsv --evidence txt/evidence.txt --out checked-again
Rscript --vanilla tools/literature/artms_native/profile.R checked/blocked/results lmer.tsv profile.tsv
```

**Two optimizer differences require review.** Across 2,078 public fits, P38164 and Q04213 differed from the separate lme4 fit by more than 10⁻⁵ in effect, standard error or raw P. The two fits selected different local optima for subject variance. A [dense covariance calculation](../../../tools/literature/artms_native/profile.R) found a lower restricted deviance for the Java estimate in each case. The gap was about 0.237 for P38164 and 0.00277 for Q04213. Retain both estimates in any sensitivity analysis. Neither implementation produced an adjusted P below 0.05 among the 2,077 reviewed rows. This comparison uses Java protein summaries as the inputs to lme4. Only the synthetic check reruns MSstats from features.
