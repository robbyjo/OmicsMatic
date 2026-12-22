# Credible-set colocalization using supplied posterior probabilities

For the R042 lactate analysis use [coloc-clpp metabolic](literature/metabolic-clpp.md). It reads the original Parquet files and tests CLPP > 0.04. The FinnGen and xQTL operation below keeps its own cutoff.

`coloc-clpp` implements the FinnGen/xQTL calculation in P181. For each credible-set pair, it matches GRCh38 chromosome, one-based position, reference allele and alternate allele. It multiplies the two posterior probabilities for each shared variant and adds those products. The paper calls pairs with **CLPP > 0.01** significant. The native command uses decimal arithmetic so a product such as 0.1 × 0.1 lands exactly on the boundary. [P181 methods](https://doi.org/10.1016/j.ajhg.2026.06.005) · [Authors’ scoring function](https://github.com/daniel-munro/laddr-cluster/blob/262444ecbeeddef1cf4a43ebbfe9727e720a9be9/finngen_coloc/scripts/compute_finngen_coloc.py)

```sh
java -jar omicsmatic-<version>.jar coloc-clpp \
  --xqtl xqtl-credible-sets.tsv.gz --finngen eligible-finngen-snps.tsv.gz \
  --no-config --no-log > coloc.tsv
```

| Input | Required tab-separated columns |
| --- | --- |
| xQTL | `tissue`, `phenotype_id`, `cs_id`, `variant_id`, `pip` |
| FinnGen | `trait`, `region`, `cs`, `chromosome`, `position`, `allele1`, `allele2`, `cs_specific_prob` |

The xQTL variant format is `chr20_45927136_GC_G_b38`. Supply FinnGen alleles as reference followed by alternate. The chromosome may have a `chr` prefix on either side. The inputs may contain extra columns. A variant can appear in multiple credible sets. A duplicate variant within the same set triggers an error with its file and line number. Use the original FinnGen primary set assignment and its set-specific probability; the study's upstream workflow selected good FinnGen sets before its final table. Select eligible sets in the input file. [Original FinnGen workflow](https://github.com/daniel-munro/laddr-cluster/blob/262444ecbeeddef1cf4a43ebbfe9727e720a9be9/finngen_coloc/README.md)

**Read the warnings before interpreting an empty result.** The command skips FinnGen rows without an assigned set and reports their number. When no allele-exact variant is shared, it writes a header and gives a warning on standard error. Check the build, ordered alleles and set membership. Invalid probabilities, missing required columns and duplicate members stop the calculation.

Output includes both set identities, the number of shared variants (`cs_overlap`), the summed `clpp` and `passes_clpp_0_01`. The command retains every pair sharing a variant and sorts the highest score first. It takes already fine-mapped probabilities. For the original multi-causal eCAVIAR model used in P183, run the project’s two-trait adapter with signed Z scores and matched LD. [eCAVIAR command](ecaviar.md)

## Comparison with the study

Supplementary Table S3 has 63,741 set-pair rows spanning 13,489 unique gene–trait pairs, matching the article. Every listed score exceeds 0.01, including all 10,151 single-variant overlaps. The authors’ table-generation script uses an inclusive 0.01 cutoff. Their upstream convenience export also accepts a separate CLPA criterion. The published table contains zero rows exactly at 0.01. [Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13361010.2/mmc4.xlsx) · [Table-generation code](https://github.com/daniel-munro/laddr-paper/blob/d3686c40d8b2b778111ab64accb599eace8e3cf3/tableS3.R)

For a pair with one shared allele, the separately published CLPA gives the smaller of the two posteriors. At three selected FinnGen R12 loci, 95 published pairs shared only the corresponding lead allele. In 18 of those pairs the published minimum was below the independent FinnGen display value by more than its rounding uncertainty. This identifies the xQTL probability without using the published CLPP. Nine BMI and nine atopic dermatitis scores agreed with the packaged Java calculation to within the source precision. The maximum absolute difference was 2.70 × 10⁻⁷. The other 77 pairs lacked an identifiable xQTL probability by this approach, including every eligible aneurysm pair. The paper’s complete variant-by-variant GTEx SuSiE posterior input was absent from the reviewed deposits. [Row-level comparisons](literature/credible-set-clpp/P181-RESULTS.json) · [Author data archive](https://doi.org/10.5281/zenodo.19924423)

A separate numerical check passed the same publicly displayed FinnGen posterior vector to both sides of each set comparison. The packaged Java command and the authors’ original scoring function agreed at all three loci. The aneurysm control combined seven shared variants, yielding 0.15666774666342. These controls test the sum across variants. The paper’s multi-variant biological results still require the original per-variant xQTL probabilities. The reference manifest includes the source URLs and exact GCS generations for the supplement, original scripts and regional displays. We acknowledge the FinnGen participants and investigators. [Reference recovery](literature/credible-set-clpp/P181-REFERENCE-GCS.json) · [FinnGen study](https://doi.org/10.1038/s41586-022-05473-8)


The catalog records `coloc-clpp` as the tested native component for P181. P183 used the upstream multi-causal model in a brain regulatory-QTL sensitivity analysis; the adapter and its original-runtime comparisons are now available. A separate catalog entry connects the previously validated binary fastGWA operation used in P140 to its GCTA family. [Original eCAVIAR use in P183](literature/ecaviar/P183.md) · [P140 version discrepancy and command](vignettes/gcta-tools.md)
