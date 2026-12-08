# DELLY

The breast cancer study P042 used DELLY 0.7.6 to call structural variants in matched tumor and normal whole genomes. P082 also lists Delly2 among the tools it used. Its public methods do not identify a DELLY command or call set. The catalog counts these as two reviewed uses. [Breast cancer paper](https://doi.org/10.1038/s41586-025-09812-3) · [Source audit](SOURCE-ROLES.json)

| OmicsMatic command | Inputs and result |
| --- | --- |
| `delly original-call` | Run original 0.7.6 discovery for one SV class on indexed BAMs and an indexed, dictionary-matched reference FASTA. |
| `delly original-genotype` | Genotype supplied sites in the listed samples using original 0.7.6. |
| `delly original-merge` | Merge compatible site files with the original breakpoint and reciprocal-overlap settings. |
| `delly original-filter` | Run original somatic or germline filtering on genotyped sites. |
| `delly somatic-filter` | Apply the historical release's somatic filtering rules in Java and audit each input record. |
| `delly p042-filter` | Evaluate the four reported paper thresholds in Java with an explicit support definition and a supplied population panel. |

**For original execution**, install DELLY 0.7.6 and bcftools on the execution host. Point `--executable` and `--bcftools` to those programs if they are outside the command search path. Run `omicsmatic delly --help` for each input format and option. The native commands run with the project’s Java runtime. [Historical source and license](https://github.com/dellytools/delly/tree/v0.7.6) · [Native commands](NATIVE.md)

**For interpretation**, inspect `WARNINGS.md`, `summary.tsv` and the per-site output. Supply indexed files and the exact sample identifiers from the input headers. Missing prerequisites can skip an analysis with exit 3. Invalid input fails with exit 2. A successful original discovery can produce zero calls. Keep its log and count. DELLY 0.7.6 can complete an empty discovery without emitting a BCF. [Original operations](ORIGINAL.md)

**Study scope.** P042’s controlled sequencing reads, historical panel and manual review were unavailable for this work. Public human tumor/normal comparisons qualify the commands and thresholds. They cannot establish which patient calls the authors retained. [Paper evidence](PAPERS.md)
