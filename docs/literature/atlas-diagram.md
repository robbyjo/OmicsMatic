# Atlas assembly diagrams

[Oliver et al., Nature (R046)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) credit BioRender for the schematic in Fig. 1a. They used a healthy reference and projected disease cohorts onto it with transfer learning. `atlas-diagram draw` depicts that relationship with original editable SVG geometry and user-supplied quantitative summaries. It does no projection or inference. It uses no BioRender software, templates, images or accounts.

## Draw a figure

Create a UTF-8 tab-separated file named `cohorts.tsv` with exactly these three roles. The example is synthetic.

```text
role	label	tissue	condition	cells	samples	participants	mapped
reference	Reference cohort	Gut	Control	12000	24	20	NA
query	Validation cohort	Colon	Inflammation	3000	10	8	2700
atlas	Combined atlas	Gut	Both groups	14700	34	28	NA
```

```sh
java -jar omicsmatic.jar atlas-diagram draw --input cohorts.tsv --out figure \
  --title "Gut cell atlas" --method "Label transfer" --source "Synthetic example" \
  --note "Cell counts reflect the post-filtering cohort." --palette marine
```

* `atlas.svg` shows the three independently supplied totals. Curves and cell symbols indicate relationships. They carry no numerical scale. Use `--palette violet` for a second color scheme. Text remains editable. Check font substitution after import into the target editor.
* In `cohorts.tsv`, counts are nonnegative integers of at most 12 digits. Use `NA` for unknown counts and prefix an estimated cell count with `~`. Missing sizes are omitted. Avoid filling gaps by subtracting rounded values. Labels can contain up to 300 printable characters on one line.
* Only `query` may provide `mapped`. When present it must be at most the supplied query cell count. Exact mapped and positive exact query counts produce a percentage. If the query denominator is missing, the diagram can show the mapped yield alone.
* Set `--source` and `--note` to document evidence, units, processing stage and discrepancies. Use aggregate counts and public labels. The command puts the supplied text in the figure.

## Check the studies behind a diagram

Optionally add `--studies studies.tsv --study-totals 15000,34,28` to the example. Supply up to 100 study rows. A row can span reference and query groups.

```text
study	tissue	condition	cells	samples	participants
Study A	Gut	Control	12000	24	20
Study B	Colon	Inflammation	3000	10	8
```

All counts in `studies.tsv` must be exact nonnegative integers, even if you omit `--study-totals`. The `NA` and `~` conventions apply only to the cohort table.

`studies.svg` preserves input order, wraps metadata and draws cell-count bars relative to the largest study. `study-sums.tsv` records arithmetic sums. Supply expected totals as exact ungrouped integers in the order cells, samples, participants to check the study rows before either figure is released. Study-level sums cannot establish unique participants across studies. Neither these sums nor the query counts replace the independently supplied atlas statistics.

**Read the diagnostics.** An omitted source triggers a warning. **SKIP3** means a required file is unavailable. Restore it and retry. **FAIL2** covers duplicate roles, invalid counts, conflicting study totals and other input errors. Inspect stderr, `WARNINGS.md` and `analysis-status.json`, fix the indicated issue and choose a fresh output directory. Failed or skipped analyses publish no figures.

## Verification on R046

The [verifier](atlas-diagram/verify.py) transcribes approximate reference and extension sizes from the [abstract and results](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) and downloads the [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578898.1/41586_2024_7571_MOESM3_ESM.xlsx) in memory. The workbook SHA-256 is `e28ba7cba2a9396e867ad49526bc4147efaa756395b22bbb5ae2a4bd2d457072`.

* The initial healthy inputs were 385 samples from 189 controls. The paper reports approximately 1.1 million reference cells, about 500,000 additional cells and 1.6 million total cells. The example uses the approximate addition as the mapped yield and leaves its denominator unknown.
* Supplementary Table 1 gives 27 studies including mixed cohorts. The verified sums are 1,596,203 cells, 688 samples and **270 donors**. The article reports **271 donors**. The figure preserves the discrepancy. The verifier also checks that substituting 271 for the study sum fails.
* Supplementary Table 5 supplies an independent metadata test. Grouping by sample condition gives 19 control samples from 9 donors and 5 active or treated coeliac samples from 5 donors. Donor keys pair source and donor ID. The grouping illustrates the diagram roles only. The workbook provides no mapping yields for this subset.

Use Python 3.11+, openpyxl, Pillow and resvg-py 0.5.0. An isolated resvg-py installation under `STAGE/atlas/deps` is supported. Choose a trusted writable scratch directory. The verifier checks image rendering, the numeric labels, all 27 bar widths, independently rasterized text bounds, an XML and long-label stress case and negative paths. Add `--preview NEW_DIRECTORY` to retain editable SVG figures and PNG previews of the overview and study list.

```sh
python -I -B -X utf8 docs/literature/atlas-diagram/verify.py \
  --source STAGE/atlas --java /path/to/java --jar /path/to/omicsmatic.jar --out new.json
```
