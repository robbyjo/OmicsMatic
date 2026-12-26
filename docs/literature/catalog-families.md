# Search papers by shared implementation

[Search for a method within a paper](catalog-methods.md) with `--method` for reviewed components, statistical methods and functions. Use `--family` for related software labels.

Select one exact paper label with `--id`. Select its related methods and primary implementation with `--family`. This option searches the commands available in OmicsMatic while preserving each paper's name for the software. The current [250-paper catalog](catalog-20261224-r2/README.md) contains **85 observations across 54 papers** marked `validated-family-alias`. The 23 related labels lead to 18 shared implementations.

```sh
java -jar omicsmatic.jar omics-catalog search --family gcta --out gcta-all
java -jar omicsmatic.jar omics-catalog search --id cojo --out cojo-only
java -jar omicsmatic.jar omics-catalog search --status validated-family-alias --out shared
java -jar omicsmatic.jar omics-catalog search --family ldstore --paper R010 --out regional-ld
```

Both `--family gcta` and `--family cojo` include the GCTA label, COJO, fastGWA, fastGWA-GLMM and GREML. The current edition returns 35 observations. The exact `--id cojo` search returns 10. Family IDs are case insensitive. Names outside the reviewed groups match only their own ID. Additional filters such as `--paper`, `--id`, `--status` and `--release` narrow the result. Each output directory must be new.

## Read the results

1. **Check `skipped.tsv` and any `WARNINGS.md` first.** A search can succeed even if some analyses cannot run. Skip those operations and follow the listed next steps. If an installation is prohibited or a required license, reference or input is missing, skip the affected analysis until it is available.
2. Use `observations.tsv` for the authors' reported use, evidence URL and version. Match `observation_row`, `paper_id` and `tool_id` to `families.tsv` from the same search. Observation numbers refer to that edition's original row order. Multiple observations from a single paper are retained.
3. Use `family_id` to find the primary command in `tools.tsv` or run a new family search. The family report contains rows only for recognized, available aliases. A header alone is expected when no such rows match. The `public_source_url` points to the shared Java entry point. The alias keeps its original publication status.
4. Read `scope_limits` and the linked guide before using the `command_hint`. These are starting points. Replace placeholders and select one option at each vertical bar. Confirm the original study method, release, inputs, license and runtime. Search runs offline and performs no installations or study analyses.

**Interpret family matches cautiously.** P090 mentions SKAT-O as a comparator. R010 reports LDscore 2.0, while its released code uses LDstore 2.0 for signed genotype correlations. The LD score regression method has a separate route. GenomeStudio export requires already called genotypes. Similar names alone do not establish that an operation reproduces a study.

## Reviewed labels

[Browse all 85 uses and commands](catalog-families/related-uses.tsv) with study titles, reported versions, method descriptions and evidence links. The table follows the observation order of the 24 December revision 2 catalog.

| Paper label ID | Family ID | Command and guide |
| --- | --- | --- |
| `popscle` | `demuxlet` | [`popscle`](../popscle.md) |
| `subread-suite` | `featurecounts` | [`feature-counts`](../subread-counts.md) |
| `cojo` | `gcta` | [`gcta-tools cojo`](gcta-cojo.md) |
| `fastgwa` | `gcta` | [`gcta-tools`](fastgwa-quantitative.md) |
| `review-fastgwa-glmm` | `gcta` | [`gcta-tools`](../vignettes/gcta-tools.md) |
| `review-gcta-greml` | `gcta` | [`gcta-tools`](../vignettes/gcta-tools.md) |
| `review-pc-air` | `genesis` | [`genesis-tools pcair`](pcair-native.md) |
| `review-pc-relate` | `genesis` | [`genesis-tools`](GENESIS_INTEGRATION.md) |
| `review-harmonypy` | `harmony` | [`cell-embed`](harmony-fit.md) |
| `review-ldpred2-auto` | `ldpred` | [`ldpred2-tools`](LDPRED2_AUTO_SCALE.md) |
| `review-ld-score-regression-method` | `ldsc` | [`ldsc-tools calibrate`](ldsc-calibration.md) |
| `review-ldscore` | `ldstore` | [`ldstore-tools from-bgen`](../qctool.md) |
| `voom` | `limma` | [`limma-tools voom`](voom-native.md) |
| `hmmratac` | `macs` | [`macs3 hmmratac`](macs3-hmmratac/ORIGINAL.md) |
| `multixcan` | `metaxcan` | [`metaxcan-tools`](METAXCAN_WORKFLOWS.md) |
| `predixcan` | `metaxcan` | [`metaxcan-tools`](METAXCAN_WORKFLOWS.md) |
| `review-minimac3` | `minimac` | [`minimac-tools`](minimac3/README.md) |
| `review-cytotrace` | `review-cellrank` | [`cellrank cytotrace`](../cytotrace.md) |
| `review-genomestudio-plink-input-report` | `review-genomestudio` | [`genomestudio plink-report`](panel-models/GENOMESTUDIO.md) |
| `review-arboreto` | `review-grnboost2` | [`grnboost2 infer`](../grnboost2.md) |
| `review-storey-method` | `review-qvalue` | [`qvalue estimate`](qvalue-grouped.md) |
| `review-scanvi` | `scvi` | [`scvi-tools`](SCVI_DEVELOPMENT.md) |
| `skato` | `skat` | [`skat-tools`](ACAT_SKAT_CATALOG_INTEGRATION.md) |

## Verify the packaged search

The [comparison record](catalog-families/CHECKS.json) tracks the reference test source and command entry point for each label. Run the offline check with Python 3.11+ from a source checkout, a packaged JAR and fresh output paths.

```sh
python -B tools/literature/check_catalog_families.py --java JAVA_EXE --jar JAR --work NEW --out NEW.json
```

The checker reads the original use tables, checks joins for six editions, compares each current family query with independently selected observations, verifies the guide and test paths and checks the public entry class in the JAR. The validation covers catalog search and routing. No extra tools are added to the count of 933 separately validated labels.
