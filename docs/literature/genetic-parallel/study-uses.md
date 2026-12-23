# Genomic SEM in seven studies

The [current catalog](../catalog-20261223/tool-uses.tsv) records one Genomic SEM use for each study below. Use the [original integration guide](../GENOMICSEM_CATALOG_WORKFLOWS.md) for the preparation and model-fitting commands. Its historical counts describe the first five studies. The [current implementation table](../catalog-20261223/implementation-status.tsv) counts Genomic SEM once as a tested upstream adapter.

**Only P150 is mapped here to genetic parallel analysis.** The other studies used distinct models. Reproducing them requires the study-specific summary statistics, LD references, trait order, sample overlap, software version and model syntax.

| Study | How the authors used Genomic SEM | What to verify |
| --- | --- | --- |
| [P035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779569/) | Compared common and five-factor models across 14 psychiatric traits, tested stratified variance enrichment and performed multivariate GWAS. | Preserve the factor definition, annotation set and heterogeneity tests. |
| [P125](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695632/) | Compared correlations for earlier and later depression onset, then estimated associations conditional on the other subtype. | Confirm which subtype is the outcome and which is the adjustment variable. |
| [P131](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553304/) | Estimated factor relationships and ran genome-wide and transcriptome-wide multivariate analyses. | Keep the 0.0.5 contexts and the transcriptome inputs separate. |
| [P140](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/) | Used Cholesky subtraction to adjust for educational attainment and compared heritability estimates across models. | Confirm the subtraction order and the 0.0.3f genetic structure analysis. |
| [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) | Used multivariate LDSC matrices for [parallel analysis](../genetic-parallel.md), compared genetic models of seven metabolic traits and tested variant heterogeneity. | Preserve the 0.0.5 context. The [study driver](https://doi.org/10.5281/zenodo.13137680) defines its own function. Obtain both original standardized matrices and random state before historical replay. |
| [R022](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/) | Decomposed genetic correlations with neurodevelopmental conditions by conditioning on cognitive performance or educational attainment. | The conditioning trait defines the latent residual. The catalog provides no version for this use. |
| [R039](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) | Compared age-at-diagnosis and geographic factors, single-factor, bifactor and hierarchical models across six autism GWAS. | The authors used 0.0.5, compared fit indices and parsimony, and repeated analyses with alternative input GWAS. |

The [historical five-study checkpoint](https://github.com/robbyjo/OmicsMatic/tree/d50450ee26660b398590dfc2282e021d82e1c6b0/docs/literature/genomicsem-catalog-checkpoint) checks a fixed snapshot. Run its saved checker against that revision. Later edits to repository metadata, catalog exports and website inputs change its file hashes.
