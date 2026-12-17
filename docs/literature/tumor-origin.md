# Tumor-only origin estimates from fixed numerical counts

**Research use only.** Tumor-only data cannot establish inherited status. Do not use these estimates for diagnosis, clinical management or family testing. The command applies the published origin hypotheses of [Sun et al., 2018](https://doi.org/10.1371/journal.pcbi.1005965) to supplied numerical estimates. It has no copy-number fitter, read processing, clinical interpretation or matched-normal analysis.

[R012, Detection of driver alterations](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597819/) reports three exclusions in its Foundation Medicine tumor-only cohort. It excluded SGZ-predicted germline alterations, known germline alterations in dbSNP and alterations occurring more than twice in ExAC. These filters are separate from the study's driver classification and from its other cohorts.

## Prepare the table

Supply one tab-separated row per observation, using nonidentifying, unique IDs. The example is synthetic.

```text
id	alt_count	depth	purity	total_cn	minor_cn	variant_cn	dbsnp_germline	exac_count
a	250	1000	0.5	2	1	1	0	2
b	500	1000	0.5	2	1	1	0	0
c	125	500	0.4	3	1	NA	NA	NA
```

```sh
java -jar omicsmatic.jar tumor-origin assess --input counts.tsv --out result
```

- `alt_count` is the observed alternate count from zero through `depth`. Supply integer depth from 1 through 100,000,000. `purity` is a fraction from zero to one.
- `total_cn` (C) is a positive integer local tumor copy number. `minor_cn` (M) is a nonnegative integer at most C/2. `variant_cn` (V) is the supplied tumor copy multiplicity, either M or C−M. Use `NA` if this is uncertain. The program evaluates each distinct possibility. Use local segment estimates here.
- `dbsnp_germline` is 1 for a known germline annotation and 0 for a checked negative. A dbSNP identifier by itself does not establish this flag. `exac_count` is a nonnegative integer occurrence count. Supply `NA` if either check has not been done. The command performs no database lookups.

## Interpret the hypotheses

`hypotheses.tsv` reports the expected fractions and probability-ordered, two-sided binomial P values for each V. With tumor purity p and denominator D = pC + 2(1−p), the somatic expectation is pV/D. The germline expectation is (pV + 1−p)/D. The latter assumes one alternate copy in the diploid normal component. Each test sums probabilities of counts no more likely than the observed count under that expectation. Numerical ties use a relative probability tolerance of 10⁻⁷. Probabilities within eight floating-point steps of 0.01 are treated as equal to that cutoff.

`assessments.tsv` gives the observed fraction, count of candidate states and largest probability for each origin. For a supplied V, the comparison follows the publication's Methods and [S2 Fig](https://pmc-oa-opendata.s3.amazonaws.com/PMC5832436.1/pcbi.1005965.s004.pdf).

- A hypothesis is compatible when its P value is strictly greater than 0.01. Exactly one compatible hypothesis produces `somatic` or `germline`. These probabilities measure compatibility with each assumed fraction.
- When both hypotheses fail, purity must exceed 0.20 and the observed fraction must be strictly below the somatic expectation divided by 1.5 to report `subclonal_somatic`. Remaining cases are `ambiguous`.
- **Unspecified V is a sensitivity analysis.** Each origin is considered compatible if any tested state is compatible. The subclonal rule requires a fraction below the threshold for every positive multiplicity. No subclonal call is made for V = 0 alone. This convention avoids choosing an unsupported best-fit copy state. It is not an assertion about the production implementation. The command leaves zero alternate counts and purity zero or one ambiguous.

`decision` records `exclude` if any of the three R012 criteria applies. `exclusions` lists all applicable reasons. An ExAC count of two passes that check. With no exclusion, ambiguous origins or missing annotations receive `review`. Remaining rows receive `retain`. The review category is an implementation precaution. R012 does not specify the treatment of every unresolved case. Retention alone establishes neither pathogenicity nor driver status.

**Read `WARNINGS.md` and `analysis-status.json` before using results.** Check uncertain multiplicity, extreme purity and missing annotations. No test establishes that the input copy-state estimates fit the data. A zero numerical P value may reflect underflow. Exit 3 (`SKIP3`) requires restoring the missing table. Exit 2 (`FAIL2`) requires correcting the indicated count, copy state, identifier or option. Use a new output directory. Failed runs publish no assessment tables.

## Independent checks and limitations

The [verifier](tumor-origin/verify.py) reads the pinned public article records and supplements into memory. Use a writable scratch directory and Python with pdfplumber (tested with 0.11.9). No upstream SGZ implementation is required. The [academic SGZ software](https://github.com/FoundationMedicineInc/SGZ/blob/b9334eb00bf1e090cc18322b1969589f001cec8d/license.md) was neither executed nor bundled.

```sh
python -I -B -X utf8 docs/literature/tumor-origin/verify.py --source SCRATCH \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```

- The verifier enumerates all binomial outcomes for 320 synthetic observations and checks 640 probabilities, all four origin categories and the three exclusion rules.
- All 735 expected fractions from [Sun S1 Fig](https://pmc-oa-opendata.s3.amazonaws.com/PMC5832436.1/pcbi.1005965.s003.pdf) agree to the published whole-percentage precision.
- **Partial agreement on selected examples.** [Sun S5 Table](https://pmc-oa-opendata.s3.amazonaws.com/PMC5832436.1/pcbi.1005965.s010.pdf) describes 63 examples. Its two pages contain 62 extractable numerical rows. The verifier uses reported purity, C and M, with V unknown. Rounding the displayed allele fraction times depth to the nearest integer gives 51 agreements, 11 ambiguous estimates and no opposite labels. With displayed percentages held fixed, 59 rows remain stable over 398 candidate counts compatible with two-decimal allele fractions under half-up rounding. This selected table and rounded reconstruction cannot measure clinical performance. The original fitted inputs and R012 patient-level outcomes were not available for this check.
