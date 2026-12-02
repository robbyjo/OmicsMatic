# BayesSpace spatial clustering and subspot expression

OmicsMatic runs the original BayesSpace 1.5.1 R package for joint spatial clustering and subspot expression. Its Java `module-means` profile summarizes existing spot scores. The three studies used these operations for different purposes. [Paper-specific evidence](literature/bayesspace/SOURCE-ROLES.json) · [Archived code and checksums](literature/bayesspace/STUDY-SOURCES.json)

**Choose the iteration setting before interpreting a subspot fit.** The temporal-cortex paper reports 100,000 iterations with a 10,000-iteration burn-in. Both deposited scripts use 10,000 iterations and a 1,000-iteration burn-in for every section. `subspot-paper` and `subspot-script` preserve those choices. Script 29 also assigns marker names in an order that differs from the order of measured genes in its flattened matrix. Use `expression.tsv` or `positive.tsv` for gene-labelled results. To examine the archived plot inputs, use `--marker-panel 29` and compare the two label columns in `script29-positive.tsv`. [Study](https://doi.org/10.1038/s41588-024-01990-6) · [Archived scripts 28 and 29](https://zenodo.org/records/13321265)

## Install the R profiles

Use a writable private prefix on x86-64 Linux. The installer checks pinned software archives and installs the locked R packages, compiler and historical XGBoost interface. Each report directory must be new. A preflight without `--allow-install` can verify an existing prefix. [Tagged upstream release](https://github.com/edward130603/BayesSpace/releases/tag/v1.5.1) · [Bioconductor package](https://bioconductor.org/packages/BayesSpace/)

```sh
python3 tools/literature/bayesspace/install.py --allow-install \
  --prefix /work/private/bayesspace --report install-report
```

**If the runtime is unavailable, the R analysis is skipped with exit code 3.** Read `WARNINGS.md` and the installer’s `install.log` or the command’s `runtime.log`. Supply the `rscript` and `library` paths from `dependency-status.json` when running the CLI. An input or model failure exits with code 2. Correct the reported input, iteration setting or runtime error and use a new output directory. The Java module summary works without R.

## Infer subspot expression

```sh
java -jar omicsmatic-0.4.1.jar bayesspace --profile subspot-script \
  --input /data/sample/outs --marker-panel 29 \
  --rscript /work/private/bayesspace/runtime/bin/Rscript \
  --library /work/private/bayesspace/lib --out sample-subspots
```

Supply either a classic Space Ranger output directory with a filtered MEX and headerless `spatial/tissue_positions_list.csv`, or a trusted SingleCellExperiment RDS with raw counts. The RDS needs unique gene names and spot IDs and numeric `row`, `col`, `imagerow`, and `imagecol` columns. Run each capture area separately.

The study profiles log-normalize counts, select 2,000 variable genes and calculate seven PCs. They fit eight spot clusters, infer six subspots per spot and use the original gene-specific XGBoost regression with held-out round selection. Both archived scripts also call `qTune` on q values from 2 through 10 before resetting the fitting seed. The CLI uses their selected q of 8. The exploratory q sweep and its plots remain separate. Script 28 supplies eight markers. Script 29 adds RERGL. To predict a different set, supply one exact feature name per line using `--markers FILE`. A missing requested gene fails the run visibly.

The results include spot and subspot clusters, PCs, parent spot IDs, image coordinates, a subspot-by-gene expression table, counts of positive subspots, and an R session record. The study profiles retain both HDF5 chains by default. For smaller outputs, set `--save-chain false`. `--iterations`, `--burn-in` and `--seed` are explicit overrides. The study scripts reset the preprocessing seed to 102 and the clustering seed to 149.

## Cluster multiple slides

```sh
java -jar omicsmatic-0.4.1.jar bayesspace --profile joint-human \
  --input cortex-slides.rds --sample-field Sample --image-field slide_id \
  --rscript /work/private/bayesspace/runtime/bin/Rscript \
  --library /work/private/bayesspace/lib --out joint-cortex
```

Provide one combined SingleCellExperiment. The sample field supplies Harmony batches. The image field identifies individual slides and defaults to the sample field. Order slides in their original first-appearance order. The command offsets each image by multiples of 100 array rows and 150 array columns, checks for overlapping spots and cross-slide neighbors, and keeps the original image pixel coordinates. It computes 50 PCs, adjusts by sample with Harmony and clusters the adjusted representation using BayesSpace.

The human script evaluates q from 5 through 10 and lays out four images per grid row. The mouse script lays out eight and explicitly fits q values of 15, 10 and 20. The mouse paper describes screening 10 through 20. Pass other candidates explicitly with `--clusters 10,11,12,13,14,15,16,17,18,19,20`. The archived runs used 5,000 iterations. This command exports all candidate labels in `clusters.tsv` and adjusted coordinates in `harmony.tsv`. Select anatomical regions using the histology. The authors chose nine human and fifteen mouse clusters. Their paper did not specify a BayesSpace edition. The validated runtime is 1.5.1 with Harmony 1.2.3. [Study](https://doi.org/10.1038/s41588-024-01961-x) · [Human and mouse analysis code](https://github.com/swaruplabUCI/DSAD_Spatial_Miyoshi_Morabito_2024/tree/5775f130506d80917461fb27226f44130e2ba783/spatial/clustering)

## Average module scores using published labels

```sh
java -jar omicsmatic-0.4.1.jar bayesspace --profile module-means \
  --input spot-scores.tsv --out domain-means
```

The TSV requires `module`, `barcode`, `sample`, `cluster` and `PC1`. Each spot can appear in multiple modules. A barcode must be unique within each module and sample. The developmental atlas used precomputed nine-domain labels. The command averages the supplied scores within each sample and cluster, then averages available sample means equally within each cluster. Missing PC1 values are omitted at each step. A group with no observed scores is reported as NaN. Outputs retain the number of observed scores or sample means and their denominators. Original per-module PC1 estimation and anatomical plots are upstream and downstream steps, respectively. [Study notebook](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories/6_traDEGs_validation_Visium.ipynb)

## Numerical comparisons

The comparison used raw gene counts from 96 adjacent spots in each of four public human cortical sections. The joint fits compared 3,456 candidate spot labels and 50 Harmony components per spot. For a separate grid check, the same four sample batches were split into twelve technical image IDs, reaching the third human grid row and the second mouse grid row. Inspect which cluster labels are occupied on small samples before interpreting anatomical domains. The subspot comparison used the DH1a section patch under both published iteration settings. Full original cohorts, anatomical annotations and conclusions about age remain outside these controls. [Comparison results](literature/bayesspace/QUALIFICATION.json) · [GEO data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280570) · [GCS recovery information](literature/bayesspace/REFERENCE-GCS.json)

On the DH1a patch, changing from the archived-script settings to the article settings changed whether 661 of 5,184 predictions exceeded zero. The median absolute difference was 0.0454 on the model's log-expression scale. Subspot cluster assignments had an adjusted Rand index of 0.0217 across those two fits. These measurements describe this specific patch and seed. [Numerical evidence](literature/bayesspace/QUALIFICATION.json)
