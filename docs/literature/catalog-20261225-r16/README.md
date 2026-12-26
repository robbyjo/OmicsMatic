# Omics and GWAS catalog, 25 December 2026, revision 16

Search **4,409 reported uses** across **250 papers**, **3,983 paper–tool pairs** and **1,066 tool labels**. The [paper list](papers.tsv) covers 25 December 2023 through 25 December 2026 and includes 102 papers in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations across 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Skip an analysis when a required license, input, runtime or permitted installation is unavailable. Review the [implementation status](implementation-status.tsv) before running a command. Catalog searches do not run analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P020 --id webgestalt --out provider
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r15 --out previous
```

## WebGestalt in P020

The [proteomics methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/#Sec17) identify the WebGestalt website as the provider for a ranked analysis of the community-contributed Hallmarks collection. The authors multiplied signed log2 fold change by the P value. The [new provider record](tool-uses.tsv#L4410) and the [existing GSEA record](tool-uses.tsv#L245) describe the same proteomic analysis. The catalog counts each label once for this study. The GSEA entry also describes RNA analyses with clusterProfiler 3.18.1.

**The website release is unknown.** The [167 supplementary citations](version-evidence.tsv) remain unchanged. Neither the clusterProfiler release nor the local R package version identifies the website release used in P020.

Use [weighted enrichment](../perseus/webgestalt.md) with a two-column table headed `gene` and `score` and a GMT file with matching identifiers. Supply your own mapping from protein groups to genes. Run either command in a fresh output directory.

```sh
java -jar omicsmatic.jar perseus webgestalt --input ranks.tsv --gmt sets.gmt --seed 7 --out java-run
java -jar omicsmatic.jar perseus webgestalt --input ranks.tsv --gmt sets.gmt --engine webgestaltr --rscript PATH --out r-run
```

The second command uses WebGestaltR 1.0.1. Replace `PATH` with the path to Rscript and omit the seed. **Skip historical reproduction.** The exact ID mapping, Hallmarks release and P value column used by the authors remain unresolved. The [DIA ranking guide](../perseus/dia-ranks.md) describes the available proteomic measurements and missing run.

## Verify the edition

The [review](review.json) pins the [previous edition](../catalog-20261225-r15/README.md) and the [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823405.1/PMC12823405.1.xml). Save that XML as `SOURCES/P020.xml` and run from the repository root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r16 --sources SOURCES
```

The verifier checks the file hash and the provider, collection and ranking in body paragraph 46. Omitting `--sources` checks only the tables and review metadata.
