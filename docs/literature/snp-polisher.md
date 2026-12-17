# Human array quality control with snp-polisher

[R040, Supplementary Methods, lines 470–476 and 490–496](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=30) reports using Applied Biosystems Analysis Power Tools and the SNPolisher R package together on the Japonica NEO array for J-MICC/HERPACC. The authors cite the Axiom best-practices workflow and specify a 95% sample call-rate threshold. They do not identify the exact SNPolisher version or list the individual R functions called.

**These native Java commands start with prepared statistics.** They cover the published human probeset rules and the separate study filters. They do not call genotypes from array intensities, estimate cluster positions, invoke proprietary software or establish equivalence to a specific SNPolisher binary. No license or vendor download is needed. See the [SNPolisher guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017790_SNPolisher_UG.pdf) for vendor workflows.

## Classify probesets and choose one per SNP

```sh
java -jar omicsmatic.jar snp-polisher classify --input metrics.tsv --out new-probesets
```

Prepare a tab-separated table for human autosomal diploid biallelic loci only. Join the probe-to-SNP mapping first. Restrict the file to the following columns. The last column is optional. Use unique probe IDs and repeat a SNP ID for competing probes.

```text
probeset_id	snpid	n_AA	n_AB	n_BB	n_NC	FLD	HomFLD	HetSO	HomRO	min_genotype_p
probe1	rs1	10	6	3	1	3.6	7	-0.1	-0.9	1e-6
probe2	rs1	17	2	0	1	NA	NA	NA	0.3	1
```

- The four counts are AA, AB, BB and no call. Supply nonnegative integers. The command computes the percentage called, the number of occupied genotype clusters and the minor allele count from those counts. At least one homozygote must be present.
- Supply the Fisher discriminants, heterozygous strength offset and homozygous ratio offset from prepared cluster metrics. Supply all metrics for three clusters. Use `NA` for `HomFLD` without both homozygotes and for `FLD` and `HetSO` without a heterozygote. With one homozygote cluster and one heterozygote cluster, provide the available FLD and HetSO values or `NA` when undefined. An undefined statistic has no threshold test and ranks after a measured value in a tie.
- `min_genotype_p` is the smallest available vendor one-sided genotype frequency excess probability, distinct from the downstream Hardy–Weinberg P value. Omit the column if expected frequencies were unavailable. Never fill it with HWE probabilities.

The [Axiom analysis guide, revision F](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018363-AxiomDataAnalysis-UG-RUO.pdf#page=140) supplies the base rules. Table 18 sets the human minimum call rate at 95%, FLD at 3.6, HetSO at −0.1 and HomRO at 0.6, 0.3 or −0.9 for one, two or three clusters. Equality passes. An otherwise isolated reduction in call rate gives `CallRateBelowThreshold`. An isolated HetSO below −0.3 gives an `OTV` candidate. A genotype frequency P value below 1e−6 gives `UnexpectedGenotypeFreq` when all other checks except possibly HomRO pass. Remaining failures give `Other`.

Passing probesets with fewer than two minor alleles receive `MonoHighResolution`. Passing probesets with enough minor alleles but no minor homozygote receive `NoMinorHom`. Other passing probesets receive `PolyHighResolution`. In the example, both probes pass and the three-cluster probe wins. This profile excludes hemizygous, non-autosomal, multiallelic, remote, supplemental and copy-number aware workflows and custom threshold overrides.

Read `Ps.performance.txt` for all probes. `BestProbeset` marks a single winner per SNP, including cases where every probe failed. The [selection rules on pages 147–148](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018363-AxiomDataAnalysis-UG-RUO.pdf#page=147) rank PolyHighResolution, NoMinorHom, MonoHighResolution, OTV, UnexpectedGenotypeFreq, CallRateBelowThreshold and Other in that order. Within one class, higher call rate, FLD, HomFLD and HetSO win successively. The final tie goes to the first identifier in case-sensitive lexical order. The `.ps` category tables contain only winners. `recommended.ps` contains the winners in the first three classes, also marked `BestandRecommended`. Inspect the cluster plots and any OTV candidates before using the results. No calls are changed.

## Apply the R040 Japonica NEO filters

```sh
java -jar omicsmatic.jar snp-polisher study-qc --samples samples.tsv --variants variants.tsv --out new-qc
```

Use two tab-separated tables of already computed statistics. Rates here are fractions. Provide unique identifiers and 0/1 exclusion flags.

```text
sample_id	call_rate	heterozygosity_z	sex_discordant	pca_outlier
s1	0.95	10	0	0
```

```text
snpid	call_rate	maf	hwe_p
rs1	0.95	0.005	1e-30
```

The sample screen excludes call rate below 0.95, high heterozygosity above 10 standard deviations, discordant genetic and clinical sex or a PCA outlier from the Japanese cluster. The heterozygosity test uses the signed upper tail. The variant screen excludes call rate below 0.95, minor allele frequency below 0.005 or Hardy–Weinberg P value below 1e−30. Both example rows pass at equality. Outputs `samples.tsv` and `variants.tsv` preserve the submitted fields and add `pass` and all exclusion `reasons`. Supply variant statistics from the intended analysis population. This command evaluates the two tables independently and does not recompute genotypes or statistics after sample exclusion. Later imputation and relatedness filters are outside this step.

**Check `WARNINGS.md`.** Successful runs record the scope warning. Exit 3 (`SKIP3`) means a required file is missing. Restore it and retry in a new directory. Exit 2 (`FAIL2`) indicates invalid inputs or options. Check the tab-separated headers, cluster counts, undefined metrics, identifiers and probability ranges. An unsuccessful analysis publishes no partial calls or screening tables.

## Independent check

The [historical Affymetrix guide](https://biobank.ctsu.ox.ac.uk/crystal/crystal/docs/axiom_geno_analguide.pdf#page=21), Tables 3.1–3.2, explicitly describes the SNPolisher `Ps_Classification` workflow. The verifier extracts the AX-11481545 example there and in revision F, Table 4. They are two renderings of the same case. It checks the call rate, allele count, cluster count, class, best status and recommendation. It also checks 20 synthetic probesets including five successive selection criteria, six synthetic study rows and three error paths. The synthetic cases test the documented interpretation. No vendor executable or participant data was used.

Save the three linked reference PDFs under a single source directory as `uk.pdf` (historical Affymetrix guide), `Axiom.pdf` (revision F) and `paper-main.pdf` (R040 supplement). The verifier pins each SHA-256 and requires Python with `pypdfium2` (tested with 5.13.0). Supply `--pdf-python` for an alternate interpreter that provides this package.

```sh
python docs/literature/snp-polisher/verify.py --source /path/to/manuals \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```
