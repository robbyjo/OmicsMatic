# HECA endometriosis GWAS operations for R004

[Marečková et al.](https://www.nature.com/articles/s41588-024-01873-w) studied cell-type enrichment in endometriosis. The [released notebooks](https://github.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/tree/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS) document input preparation and interpretation of an existing forest table. [Supplementary Note 6](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-024-01873-w/MediaObjects/41588_2024_1873_MOESM1_ESM.pdf#page=20) describes the intermediate gene evidence.

**The original enrichment fit remains unverified.** The authors' local submission wrapper, historical coordinate conversion, exact prior parameters, expression inputs and complete forest table have not been recovered. These Java commands make no network calls. Use a fresh output directory for each step. Read `WARNINGS.md` and `analysis-status.json` first.

## Prepare summary statistics

```sh
java -jar omicsmatic.jar heca-fgwas prepare-gwas --input GCST90205183.h.tsv.gz --build GRCh38 --out ready
```

Use the [harmonized GRCh38 release](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90205001-GCST90206000/GCST90205183/harmonised/) and confirm the [assembly metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90205001-GCST90206000/GCST90205183/harmonised/GCST90205183.h.tsv.gz-meta.yaml). The top-level deposited file is on GRCh37. The command cannot infer the assembly from the allele fields. `--build` declares the existing coordinates and performs no liftOver.

[Notebook 2](https://github.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/blob/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS/Endometriosis_fGWAS2_prepare_summary.ipynb) uses chromosome, base_pair_location, other_allele, effect_allele, beta, standard_error, effect_allele_frequency and p_value. The converter collapses runs of spaces to tabs, drops chromosomes containing an underscore, sorts numerically by chromosome and position and keeps ties in source order. It preserves the other allele before the effect allele and retains the supplied decimal tokens. The output `GCST90205183_buildGRCh38_corrected.tsv` includes the header emitted by the notebook's code, including two identical `hm_pos` fields. Avoid automatic header repair. No BED conversion or index is implied.

The default external sort uses 200,000 rows per chunk. Lower `--chunk-rows` for smaller heaps. Allow space for merge runs and the corrected file on the output volume. Repeated positions are reported and retained.

## Check evidence near transcription start sites

```sh
java -jar omicsmatic.jar heca-fgwas cis-evidence \
  --input ready/GCST90205183_buildGRCh38_corrected.tsv --build GRCh38 \
  --tss sites.tsv --prior-variance 0.04 --decay-bp 50000 --out evidence
```

Provide a tab-delimited file with columns `feature`, `chrom` and `tss`. Use unique feature IDs, autosomes 1–22 and 1-based positions on GRCh38. Select a single transcription start site per ID. The example parameters are **explicit sensitivity settings**, chosen to check the calculation. Use justified values for your own inputs. Both are mandatory.

For each variant, let V be the squared standard error of the log odds ratio, z the coefficient divided by that standard error, W the chosen prior variance and D the distance scale. The [Wakefield calculation](https://doi.org/10.1086/519024) uses an alternative-to-null log Bayes factor.

```text
log BF = 0.5 * (log(V / (V + W)) + z² * W / (V + W))
log weight = -abs(position - TSS) / D
regional log BF = logsumexp(log BF + log weight) - logsumexp(log weight)
```

The window extends 500,000 bases on either side, including both endpoints. Each variant counts in every matching window. No LD correction or MHC exclusion is applied. The command writes signed distances and unnormalized log weights to `associations.tsv` and a normalized log Bayes factor to `regions.tsv`. A row suffix disambiguates variants at repeated positions. A site with no variants receives `NA`. If all sites are empty, check the build and input coverage before rerunning.

Gene evidence does not determine cell-type enrichment by itself. The separate [PHM workflow](../trait-evidence/PHM.md) can fit a model with user-supplied cell-type and baseline expression. Match the feature IDs exactly. A fit using these assumptions cannot establish the identity of the historical HECA model.

## Plot supplied estimates

```sh
java -jar omicsmatic.jar heca-fgwas forest --input forest.tsv --out display
```

Supply columns `celltype`, `logOR`, `CI_lower95`, `CI_upper95`, `P.value` and `FDR`, or the legacy R table with five header fields and six data fields including row names. The renderer preserves the P values and FDRs. [Notebook 4](https://github.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/blob/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS/Endometriosis_fGWAS4_plot_results_R.ipynb) excludes the two pooled immune groups, orders by lower confidence bound and highlights only positive effects with FDR strictly below 0.05. Check `forest.tsv` and the labeled `forest.svg`. The supplied panel is flagged if any of the 53 original input groups is missing.

**SKIP3** means restore the named file. **FAIL2** means correct the reported problem, such as conflicting positions, an invalid interval or an incompatible assembly. Retry in a new directory. The program withholds partial products on failure.

## Reproduce the public controls

Keep the original filenames of the [harmonized statistics](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90205001-GCST90206000/GCST90205183/harmonised/GCST90205183.h.tsv.gz), [fourth notebook](https://raw.githubusercontent.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS/Endometriosis_fGWAS4_plot_results_R.ipynb) and [GENCODE v32 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz). From a directory containing those files, run the two preparation commands, the three Java commands above and then the two verification commands. Use Python 3.11 or later and substitute the path to the repository for `REPO`.

```sh
python REPO/tools/literature/heca-fgwas/compare.py prepare .
python REPO/tools/literature/heca-fgwas/verify_cis.py prepare .
# Run the three Java commands here.
python REPO/tools/literature/heca-fgwas/compare.py verify . ready display comparison.json
python REPO/tools/literature/heca-fgwas/verify_cis.py verify . evidence windows.json
```

| Comparison | Results |
| --- | --- |
| GWAS conversion | All 8,312,193 rows agreed, including the order of two repeated-coordinate pairs |
| Gene windows | 45 independently selected GENCODE sites, 42 with variants and three without |
| Overlaps | 88,724 matched GWAS rows, including 57,295 shared across windows, yielded 146,019 variant–feature pairs |
| Numerical agreement | Maximum absolute regional log Bayes factor error below 6 × 10⁻¹³ |
| Reported estimates | Six printed rows matched. All six effects are negative, including five with FDR below 0.05. None meets the positive-effect rule. |

These 45 sites test the computation across all autosomes. They are not a reconstruction of the authors' transcript list. The six rows are a saved preview of the forest table. They cannot establish the number of positive enrichments or reproduce multiple-testing adjustment across the full panel.
