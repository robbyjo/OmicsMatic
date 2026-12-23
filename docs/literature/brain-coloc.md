# Compare human brain QTLs with GWAS signals

Use `study-stats brain-coloc` for one GWAS trait with paired QTL and GWAS statistics, or for [Chen et al. (P183)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/) Tables S4–S6. Both run in Java without an R installation.

**Check the source and sample sizes first.** The [quantitative](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/COLOC_SMR/ColocAnalysisQ.R) and [case-control](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/COLOC_SMR/ColocAnalysisCC.R) scripts use different effect scales. Prepare each probe's region, allele alignment and variant intersection before running. Retain the actual input order. Use the [published workbook](#check-the-published-tables) only to review reported results.

## Try a paired analysis

Replace `omicsmatic.jar` with the executable JAR. Run in a fresh directory with the example generator available from the repository. Each invocation needs a new output directory.

```sh
python tools/literature/brain_coloc/example.py example.tsv
java -jar omicsmatic.jar study-stats brain-coloc --source quantitative --input example.tsv --gwas-n 41000 --out fixed --no-config --no-log
java -jar omicsmatic.jar study-stats brain-coloc --source quantitative --input example.tsv --gwas-n 0 --out carry --no-config --no-log
java -jar omicsmatic.jar study-stats brain-coloc --source case-control --input example.tsv --cases 876 --controls 9012 --out binary --no-config --no-log
```

The example uses artificial statistics to exercise both branches. Use separate, correctly scaled studies for real analyses. The default `--qtl-n 2865` follows the [authors' commands](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/COLOC_SMR/com.txt). Supply the appropriate QTL sample size for another study.

Use exactly these 20 columns, in order, separated by tabs. The scripts rename by position. Java checks the header to catch misplaced effects.

```text
SNP	Chr	BP	A1	A2	Freq	Probe	Probe_Chr	Probe_bp	Gene	Orientation	b	se	p	freq2	beta2	se2	p2	N2	minorAF
```

- Supply one aligned pair per row. Use a consistent gene, chromosome and coordinate within each probe. Check build, strand and alleles yourself. Where needed, use hg19 for comparison with P183.
- `b`, `se` and `p` describe the QTL. `beta2`, `se2` and `p2` describe the GWAS. Use finite effects, positive standard errors, and P values in [0,1]. The two minimum P values select leads independently. Ties use the first occurrence. Probabilities come from the effects and variances.
- `Freq` must be between zero and one, exclusive. Both models use the QTL frequency folded to the minor allele. Both scripts overwrite `freq2` and `minorAF`. Those fields may be NA.
- For quantitative traits set a positive `--gwas-n` to standardize using that sample size. Each trait uses z = beta / SE and denominator √(2f(1−f)(N+z²)). The transformed effect is z divided by the denominator and the new SE is its reciprocal.
- **Use zero only to replay the script's carryover rule.** With `--gwas-n 0`, the first probe uses each row's positive N2 for GWAS standardization. Its first N2 becomes the scalar for SD estimation and all later probes. Reordering probes can change the results. In other modes N2 may be NA.
- For case-control traits supply positive case and control counts. Both sets of effects and SEs stay on their original scales. Use log-odds GWAS effects. The active call uses beta and variance. The unused case proportion in the script has no effect.

## Interpret the results

`results.tsv` preserves the authors' 13 output fields. **The column labelled Probe contains Gene.** Use `probes.tsv` in the same order to recover the original probe identifiers, sample sizes, estimated phenotype SDs and PP4 comparisons. Check `variants.tsv` for the source record, effect variances, z scores, log Bayes factors and per-variant probability conditional on H4.

The comparison uses fixed priors 0.0001, 0.0001 and 0.00001, even in large regions. Each input row contributes a pair. Repeated SNP labels get distinct row identifiers. Check for unintended duplicates. The single-causal-variant model distinguishes H3 (different causal variants) from H4 (shared causal variant). The main GWAS methods require PP4 > 0.8. The table legend uses PP4 ≥ 0.8. Review both decisions at the boundary. This command does not reconstruct the separate coloc tests between neighboring RNA traits.

## Check the published tables

Obtain the original [mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12824624.1/mmc2.xlsx) and preserve its bytes. SHA-256 must equal `eaf581e1bedb4e451610a9d96a235564b80e2b92d73e47f98589b06a9d033e70`.

```sh
java -jar omicsmatic.jar study-stats brain-coloc --source p183 --input mmc2.xlsx --out published --no-config --no-log
```

`s4.tsv`, `s5.tsv` and `s6.tsv` preserve the original columns. Read `summary.tsv` for the comparisons. Additional tables explain the counting units.

| Output | Interpretation |
| --- | --- |
| priorities.tsv | Each populated method field in S5 counts once, including each OPERA column. All 7,767 scores agree. Use score ≥2 for prioritized genes. Count distinct GeneID values, keeping other transcript classes separate. |
| signals.tsv | Group by the exact trait label and locus. Exclude 2,182 rows without a locus from locus counts. Keep the two spellings of neuroticism and the two labels for smoking initiation distinct. The 1,038 non-MHC trait–locus pairs cover 983 distinct positions. |
| s4-links.tsv | All 141 S4 entries link to S5 by trait, locus and GeneID. SMR or TWAS precision differs on 131 rows. S4 lists 72 trait–locus pairs at 69 positions. A row can have TWAS alone even where the locus has other evidence. |

**Check MHC sensitivity.** The primary counts exclude rows flagged by Is_in_MHC. Using the lead position alone (chr6, 25–34 Mb inclusive) disagrees on 63 rows. Keep the supplied flag and review the original regions.

| Distinct count | Exclude flagged rows | Include all | Article |
| --- | ---: | ---: | ---: |
| Long noncoding RNAs | 795 | 799 | 795 |
| Newly annotated subset | 402 | 403 | 402 |
| Protein-coding genes | 678 | 701 | 678 |
| Schizophrenia long noncoding RNAs | 176 | 177 | 176 |
| Schizophrenia newly annotated subset | 80 | 81 | 81 |
| Schizophrenia protein-coding genes | 173 | 183 | 173 |
| Schizophrenia loci | 100 | 104 | 104 |

Neither MHC choice reproduces all schizophrenia counts. Obtain the original roster before attributing the differences to any specific exclusion. S6 lists ten rows for eight circular RNA probes and lacks PP4 and clump assignments. S5 alone omits the full splicing and circular RNA comparisons. The three tables cannot establish the complete Figure 3E partition. To repeat that analysis, recover the original [PLINK clumps](plink-clump/README.md), European-ancestry LD panel, eligibility filters, HEIDI values and all QTL-to-signal mappings. The S4 legend reports r² ≤ 0.05 and ±1 Mb.

## Warnings and reproducibility

**Read WARNINGS.md even after a successful run.** On SKIP3 restore the local input. On FAIL2 verify the workbook hash or the header, statistics, sample sizes and probe metadata, then retry in a fresh directory. Do not accept partial tables.

The paper leaves the installed coloc version unspecified. Both scripts ran unchanged with coloc 5.1.0. In 5.2.3 both fail because the input lists omit SNP identifiers. The scripts also fail while naming the output when only one probe is supplied. Java supports one probe and was checked against the corresponding row of a successful multi-probe run.

[Validation results](brain-coloc/RESULTS.json) distinguish synthetic estimates from the published table audit. For the optional independent comparison use Python 3, Rscript, a private library with [coloc 5.1.0](https://cran.r-project.org/src/contrib/Archive/coloc/coloc_5.1.0.tar.gz), another with 5.2.3 and dependencies, and the two unmodified scripts from the links above. Pass absolute paths. The verifier checks the script hashes before executing them. If installation is unavailable, skip the R comparison. The Java operations remain available.

```sh
python tools/literature/brain_coloc/verify.py --java JAVA --jar omicsmatic.jar --rscript RSCRIPT --legacy RLIB510 --library RLIB523 --scripts COLOC_SMR --workbook mmc2.xlsx --out checked
```
