# Numbat copy-number inference

Use `omicsmatic numbat --help` for the command line. The original workflow fits allele-specific copy-number changes, cell genotypes and clone trees from RNA counts, a diploid expression reference, and phased allelic observations. The Java operations below also accept existing likelihood or interval tables for individual analyses. The original runtime is pinned to [Numbat 1.4.2](https://github.com/kharchenkolab/numbat/tree/v1.4.2).

| Operation | Required data | Result |
| --- | --- | --- |
| `original` | Raw gene-by-cell count matrix, diploid reference matrix and phased allele table | Upstream iteration files under `original/` and completion information in `fit-status.tsv` |
| `allele-bulk` | `snp_id, CHROM, POS, cM, REF, ALT, GT, gene, AD, DP` | Phased pseudobulk depth, allelic ratio, within-chromosome index and switch probability in `bulk.tsv` |
| `allele-hmm` | `CHROM, POS, pAD, DP, p_s`; optional `seg, snp_id, GT, theta` | Two-state phase probabilities and GT-relative allele assignment in `sites.tsv`; segment likelihood and LLR in `likelihoods.tsv` |
| `allele-segment` | The same site coordinates, counts and phase-switch probabilities | Five-state Viterbi decoding in `states.tsv` and successive runs of each state in `segments.tsv` |
| `joint-posterior` | Cell/segment genotype likelihoods and five altered-state priors | Neutral and altered-state probabilities, log Bayes factor and reported state in `posterior.tsv` |
| `clone-posterior` | Tree genotype labels and cell/segment log evidence from expression and alleles | Per-clone probabilities in `clones.tsv` and per-cell assignments in `cells.tsv` |
| `clone-composition` | Cell-level clone labels or published per-cluster counts | Counts, fractions and denominator status for each embedding and cluster in `composition.tsv` |
| `compare-calls` | Matched truth and called segments for one specimen on the same assembly | Covered bases, overlap, union, precision, recall and Jaccard by chromosome and overall |

```sh
omicsmatic numbat original --counts counts.rds --reference diploid.rds \
  --alleles phased.tsv.gz --out tumor-fit
omicsmatic numbat allele-bulk --input annotations.tsv.gz --out pseudobulk
omicsmatic numbat allele-hmm --input pseudobulk/bulk.tsv --theta 0.2 --out phase
omicsmatic numbat allele-segment --input pseudobulk/bulk.tsv --out segmentation
omicsmatic numbat joint-posterior --input genotype-likelihoods.tsv --out posteriors
omicsmatic numbat clone-posterior --clones tree.tsv --expression expr.tsv \
  --alleles allelic.tsv --out cell-clones
omicsmatic numbat clone-composition --input published-counts.tsv --out composition
omicsmatic numbat compare-calls --truth wgs.tsv --calls rna.tsv --state nonneutral --out concordance
```

Use a new output directory for each invocation. Tables have tab-separated, case-sensitive headers. Use `numbat original --help` for upstream options.

### Interpreting results

- **Pseudobulk.** Only phased heterozygous observations with a genetic map position contribute. The site index is assigned before depth filtering. A chromosome needs at least two retained sites. The first retained position has switch probability zero. `--nu` controls switching per centimorgan, and `--min-depth` applies to pooled depth. Output chromosomes sort by their label, with positions ordered numerically.
- **Allele HMM.** Sort each chromosome and segment by position. The two-state model estimates the probability that the paternal haplotype has the higher abundance, using a beta-binomial emission with precision `--gamma`. A per-site `theta` column overrides `--theta` for the two-state operation. Missing counts carry neutral emission weight, and singleton segments have no reported phase posterior. The five-state model labels the direction and size of allelic imbalance. An imbalance alone does not distinguish gain from loss.
- **Genotype posterior.** Supply `cell,seg,l11,l20,l10,l21,l31,l22,l00` and `prior_loh,prior_amp,prior_del,prior_bamp,prior_bdel`. Likelihoods are natural logs. Alternatively supply paired likelihood columns suffixed `_x` and `_y` after joining expression and allele evidence on the same cell and segment. The original assigns missing modality contributions a log likelihood of zero. Both combined and paired inputs retain the probability for biallelic deletion. The upstream categorical MLE and MAP labels exclude that state.
- **Clone posterior.** Supply `clone,GT,compartment` in the tree table. The normal genotype has an empty GT, and other GTs list comma-separated altered segment IDs. Clone IDs are consecutive integers. Each modality supplies `cell,seg,cnv_state,Z_cnv,Z_n`. A header-only table represents an unavailable modality. Tumor probability sums over all tree nodes designated as tumor clones.
- **Adrenal composition.** Use `embedding,cluster,cell,clone` or `embedding,cluster,normal,aberrant,other`. The adrenal study maps clone 1 to normal and clone 2 to aberrant. Count tables preserve unavailable categories and explicitly mark empty clusters. The focused adrenal embedding is a subset of the general embedding.
- **Interval comparison.** Supply one specimen per run, with `CHROM,seg_start,seg_end` in both tables. Endpoints are inclusive. Supply `cnv_state` when filtering. The packaged hg38 assembly gaps are masked by default. For another assembly supply matching gaps with `--gaps FILE` (columns `CHROM,start,end`) or explicitly request `--gaps none`. An empty denominator gives an undefined ratio.

**If a run skips or fails**, read standard error and the run's `WARNINGS.md`. Exit 3 identifies a missing input or runtime. Restore the named prerequisite before retrying in a new directory. Exit 2 identifies a malformed input or failed computation. Original fits can also return early with limited products. Check the recorded fit status before interpreting an upstream clone tree.

The adrenal paper reports “Numbat (2.6).” Its released analysis notebook reads a saved model. The pinned runtime supplies a reproducible full-fit test on independently released thyroid data. The public adrenal figure and atlas metadata support a separate check of the reported adrenal clone composition. [Adrenal study audit](PAPERS.md) · [Original runtime and public tumor test](ORIGINAL.md) · [Comparison with matched DNA assays](REVIEW.md)

## Numerical validation on public thyroid data

The ATC2 example distributed with Numbat contains 41,167 allele observations. The Java pseudobulk matched all 3,791 retained sites at default settings and all 116 sites at a minimum depth of 12 with switching disabled. Both two-state runs matched the major/minor assignment at every site. Five-state Viterbi labels matched all 3,791 sites. The largest absolute difference in the segment likelihood calculations was approximately 6.23 × 10⁻¹¹.

Both representations of the 3,806 cell/segment likelihood rows produced the same categorical MLE and MAP calls as the reference, and all 173 cell assignments matched. The test also compared all 865 cell-by-clone probabilities, including expression-only and allele-only posteriors. Raw cell-level outputs stay in the private evidence archive. [All-row comparison](NATIVE-COMPARISON.json) · [Private evidence receipt](NATIVE-RETENTION.json) · [Numerical build](BUILD-NUMERICAL.json) · [Final package and 15 tests](BUILD.json)

In an independent whole-genome fit on the same tumor, all 173 cell assignments and all 865 cell-by-clone probability triplets were checked against the original results. The original segment table also exhibited a subnormal-prior serialization discrepancy. Reloading the archived table in R reproduced it. [Whole-genome iteration comparison](NATIVE-FULL-ITERATION.json)

The reference exporter prints doubles with 17 significant digits. The initial export changed one subnormal amplification prior in the tab-delimited text. Its log evidence differed by 0.392 before the exporter was corrected. The private archive retains that diagnostic and the successful rerun. The reference calls use the release's original R matrices and the numerical comparison reads the same values from text. [Reference script](../../../tools/literature/numbat/native_reference.R) · [Comparison script](../../../tools/literature/numbat/native_compare.py)

The command surfaces the original R logger's scientific warnings, including substitution of a copy-number baseline. In the whole-genome thyroid test, three original clone posterior sums exceeded one by more than 10⁻¹². The release preserves those reported values and warns about their magnitude. Its post-fit check rejects excursions larger than the square root of machine epsilon (about 1.49 × 10⁻⁸), infinities and wholly missing posterior tables. The upstream fit call and inputs are identical across the builds. All 12 native thyroid tables in the release replay matched the numerical build byte for byte. [Warning-build replay](NATIVE-FINAL-BUILD.json) · [Release replay](NATIVE-RELEASE.json) · [Release build record](BUILD.json)
