# GLnexus in the three catalog studies

| Paper | How the authors used GLnexus | Reproduction details |
| --- | --- | --- |
| P152, UK Biobank | Aggregated DeepVariant exome calls into a project-level population VCF after OQFE alignment to GRCh38. | The Methods specify an AQ1 cutoff of 20. They leave the GLnexus version, preset and remaining settings unspecified. [Nature Genetics paper](https://doi.org/10.1038/s41588-024-01930-4) |
| R029, inversions in families with rare disease | Jointly called small variants after PacBio Sequel IIe sequencing, alignment with pbmm2 1.9.0, and per-sample DeepVariant 1.4 calling. | The authors report GLnexus 1.4.1. The long-read Methods give no preset. Their structural-variant calls came from pbsv 2.8.0. [AJHG paper](https://doi.org/10.1016/j.ajhg.2024.04.018) |
| R032, de novo variants in parent–proband duos | Generated single-sample gVCFs with DeepVariant 1.5.0 and jointly genotyped each duo and its corresponding trio separately. | The authors report GLnexus 1.4.1 with the `DeepVariant_unfiltered` preset. They evaluated candidate de novo calls present in both corresponding joint callsets. [AJHG paper](https://doi.org/10.1016/j.ajhg.2026.02.006) · [Released duo command](https://github.com/sbergercnmc/duonovo/blob/c10f6e540d2db85c3a72247c2c722e052b6f6c55/preprocess/prep_duo_input.sh#L90-L91) · [Released trio command](https://github.com/sbergercnmc/duonovo/blob/c10f6e540d2db85c3a72247c2c722e052b6f6c55/preprocess/prep_trio_input.sh#L103-L104) |

These reports describe different cohorts and configurations. The population VCF in P152 and the family callsets in R032 address different comparisons. [Command and installation guide](../../glnexus.md)

## External benchmark

Individual-level input data for the three papers require study-specific access. The independent benchmark uses Google’s released DeepTrio 1.5.0 exome gVCFs for the Genome in a Bottle family HG002, HG003 and HG004. The released joint VCF identifies GLnexus 1.2.7 and the DeepVariant_unfiltered preset. Comparing the 1.4.1 result against this VCF tests cross-version agreement on a public family. Separate duo and trio runs use the cohort design described by R032.

The published trio has 40,489 variant sites. Across all three samples, the original GLnexus 1.4.1 run reproduced the 121,467 sample genotypes in the released VCF, along with allele depths, depth, genotype quality, likelihoods and the reason-for-no-call field. Direct GLnexus runs on the mother–child and father–child duos yielded 36,071 and 35,836 sites respectively. Seven trio sample vectors had storage after an end marker in a missing AD field, compared with two in the mother–child duo and one in the father–child duo. [HTSlib decoding](https://github.com/samtools/htslib/blob/1.19/vcf.c#L2697-L2755) · [Released DeepTrio joint VCF](https://storage.googleapis.com/deepvariant/case-study-outputs/1.5.0/deeptrio/WES/HG002-3-4.output.vcf.gz)

R032 also released a downstream duoNovo classification table. The 917 data rows agree with the candidate count in the article. This table supports the downstream count and contains no per-sample gVCFs. [Supplementary Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12987547.2/mmc3.xls)
