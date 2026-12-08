# Native BayesDel annotation

`bayesdel annotate` retrieves published BayesDel scores for human alleles. The `addAF` model includes maximum allele frequency. The `noAF` model omits that input. A higher raw score indicates higher predicted deleteriousness. The command reports the two models in separate columns and records the source files and their SHA-256 values in `manifest.yaml`. [Original model and score releases](https://bjfenglab.org/BayesDel.html) · [Feng, 2017](https://doi.org/10.1002/humu.23158)

## Queries and score sources

Supply an ordinary VCF or a tab-separated file with columns `chrom`, `pos`, `ref`, `alt` and optional `id`. Positions are **one-based**. Both alleles must describe a variant on the forward genomic reference. Multi-allelic input produces one result per alternate, in its original order. The first input record and its first alternate have indices 1 and 1. Chromosome aliases such as `11` and `chr11`, or `MT` and `chrM`, are recognized. The supplied alleles retain their input orientation. A transcript on the reverse strand still requires forward genomic alleles.

**Author tables.** Supply the historical GRCh37 `BayesDel_170824` files with `--add-af` and `--no-af`, or select either flavor with `--model`. The original five tab-separated fields are `#Chr`, `Start`, `ref`, `alt` and `BayesDel_nsfp33a_addAF` or `BayesDel_nsfp33a_noAF`. The program uses a matching Tabix `.tbi` beside the BGZF file when available and otherwise scans the table once. A filename template containing `{chrom}` selects the corresponding chromosome file. The later GRCh38-labelled author noAF file is supported with `--build GRCh38 --model noAF`. For a renamed noAF file, verify the release assembly against the explicit build declaration. [Original score releases](https://bjfenglab.org/BayesDel.html)

```sh
omicsmatic bayesdel annotate --input missense.vcf.gz --build GRCh37 --model noAF \
  --no-af BayesDel_170824_noAF.GRCh37.gz --out results-noaf

omicsmatic bayesdel annotate --input missense.tsv --build GRCh37 --model both \
  --add-af 'addAF/BayesDel_170824_addAF_chr{chrom}.gz' \
  --no-af 'noAF/BayesDel_170824_noAF_chr{chrom}.gz' --out results-both
```

**dbNSFP.** Supply the original `#chr`, `pos(1-based)`, `ref`, `alt` and requested `BayesDel_addAF_score` or `BayesDel_noAF_score` fields. The primary coordinates in dbNSFP 4.7 are GRCh38. Additional `hg19_chr` and `hg19_pos` columns in a source worksheet are separate coordinates. `BayesDel_*_rankscore` and `BayesDel_*_pred` are copied separately when supplied. The reported `D` and `T` values come directly from the database. One row per exact allele can be supplied as a compact TSV for a bounded cohort. [dbNSFP](https://sites.google.com/site/jpopgen/dbNSFP)

```sh
omicsmatic bayesdel annotate --input variants.GRCh38.tsv --build GRCh38 \
  --dbnsfp 'dbNSFP4.7a_variant.chr{chrom}.gz' --out results-dbnsfp
```

**UCSC allele tracks.** Put the `MaxAFBayesDelMutA.bw`, `NoAFBayesDelMutA.bw` and corresponding C/G/T tracks in one directory. Supply the matching GRCh37 FASTA and its `.fai`; a block-gzipped FASTA additionally requires `.gzi`. The exact, unzoomed single-base BigWig lookup uses `[pos-1, pos)` on the alternate-specific track. UCSC encoded the unmutated reference base as zero. FASTA validation and exclusion of identical REF/ALT prevent that sentinel from being reported as a mutation score. A covered zero for a true alternate is preserved, and an uncovered base yields `NA`. The tracks represent published values in binary32 precision. [UCSC hg19 tracks](https://hgdownload.soe.ucsc.edu/gbdb/hg19/bayesDel/) · [UCSC conversion source](https://github.com/ucscGenomeBrowser/kent/tree/master/src/hg/makeDb/outside/bayesDel/hg19)

```sh
omicsmatic bayesdel annotate --input missense.vcf --build hg19 \
  --tracks bayesDel --reference hg19.fa --out results-ucsc
```

## Reading the output

`annotations.tsv` includes the original query index, allele index, ID, chromosome, position, REF and ALT. The `addAF` and `noAF` columns hold raw scores. Each model has a status column. Optional dbNSFP ranks and predictions occupy separate columns. Results follow input order and repeated query alleles retain their identities.

| Status | Interpretation and action |
| --- | --- |
| `scored` | The supplied allele matched a finite source score. |
| `no_score`, `alt_absent`, `score_missing` | No score exists in the supplied source at the queried position, another ALT was present, or the exact source row explicitly lacked a score. Verify file coverage. |
| `source_ref_mismatch`, `ref_mismatch` | The source table or supplied FASTA disagrees with the query REF. Check assembly and forward orientation before rerunning. |
| `unsupported_allele`, `ref_equals_alt` | The input is a symbolic, ambiguous, indel or identical allele. The missense single-nucleotide score table cannot assign a score. |
| `reference_contig_absent`, `outside_reference`, `track_contig_absent`, `outside_track` | Restore the corresponding chromosome and check the coordinate. |
| `not_requested` | The run selected only the other score model. |

**Warnings and required action.** Read `WARNINGS.md` and `analysis-status.json` before downstream comparisons. Missing required source files produce `SKIP3`. A conflicting duplicate, malformed score, known build mismatch, or incompatible source/model selection produces `FAIL2`. The output directory must be new. A successful search can yield no covered alleles; its output records each query and flags the missing coverage. The implementation covers lookup of existing scores. New variant score computation, liftover and clinical interpretation require separate methods.

The author makes registration optional for research use and directs commercial users to the University of Utah licensing office. Obtain the appropriate reference for the intended use. [Author’s research and commercial-use information](https://bjfenglab.org/)

## Study validation

The P174 supplement reports 11 KDM2A missense variants in both genome assemblies. All 11 noAF scores agreed exactly with independent release tables on GRCh37 and GRCh38. All 22 addAF and noAF values read by Java from the UCSC tracks agreed exactly with a direct pyBigWig query; the maximum difference from the supplement’s decimal values was 2.48 × 10⁻⁸. Reading the supplement in dbNSFP format preserved all 22 raw scores, 22 ranks and 22 D/T predictions. The accompanying diagnostics cover build disagreements, alternate splitting, missing source files, reference conflicts, conflicting duplicate scores, and preserving an existing result directory. [Numerical comparison](ANNOTATION-STUDY.json) · [Packaged diagnostics](ANNOTATION-DIAGNOSTICS.json)

The indexed author interval on GRCh38 contains 5,194 score rows. Its full compressed payload and the source byte-range checksums are recorded with the GCS generation and an exact restoration command. The private archive of the ten study inputs and numerical result tables was reread member by member. The historical GRCh37 releases, UCSC tracks, and hg19 FASTA have a separate reference receipt. [GRCh38 reference](ANNOTATION-REFERENCES.json) · [GRCh37 and historical references](ORIGINAL-REFERENCES.json) · [Study-result retention](ANNOTATION-RETENTION.json)
