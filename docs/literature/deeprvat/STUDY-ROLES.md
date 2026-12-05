# DeepRVAT and adjacent human genetics tools

The frozen corpus includes two papers that used DeepRVAT. P154 developed the rare-variant models and reports DeepRVAT v1.0 in its reporting summary. P141 used the released models as one comparator for RareEffect and gives no DeepRVAT release number. P204 discusses possible future use. Its mention earns no paper–tool observation. [P154](https://doi.org/10.1038/s41588-024-01919-z) · [P141](https://doi.org/10.1038/s41588-026-02705-9) · [Frozen primary-source records](SOURCE-ROLES.json)

P141 used 30 pretrained models with 34 annotations. Supplementary Note 2 describes three lipid traits, while the published comparison table contains five traits. The accessible P154 release supports comparison of published aggregate association values. Original individual UK Biobank genotypes and scores remain controlled. The native software benchmark covers the authors’ 1,000 simulated samples, all 269 genes, and both grouping conventions. [Independent paper comparisons](STUDIES.md) · [Native scoring](NATIVE.md)

| Software | Direct uses established in this review |
| --- | --- |
| RareEffect | P141 estimated gene-level heritability and rare-variant effects and used them to predict traits. The archived implementation is part of SAIGE 1.5.2. |
| SEAK | P154 used v0.4.3 for score tests of gene impairment, comparator tests and conditional analyses with independently associated variants within 500 kb. |
| DeepRiPe | P154 generated RNA-binding protein annotations. P238 examined predicted binding differences at observed exon-associated human cis-SNPs. Neither study identifies a software version. |
| PheWAS R package | P090 reports v2018-03-12 in R 4.0.3. P141 mapped ICD-10 diagnoses to phecodes. P147 used PheCode Map 1.2 with the library. P235 used it for code conversion and phenome-wide association. |
| bgen (Python) | P154 used the 1.6.1 writer to encode gene scores as BGEN pseudovariants. Mentions of BGEN file input in P106, P136 and P191 describe the format. |
| LOFTEE | P141 used the LoF transcript effect estimator for confidence classes. The full-text census identifies eight previously cataloged papers plus this spelled-out use. |
| SAMtools | The P154 reporting summary identifies v1.9 in exome preprocessing alongside BCFtools 1.10.2. The SAMtools subcommand is unspecified. |
| kipoi-veff2 | The P154 reporting summary and supplementary annotation table identify this program as the runner for DeepSEA. The study reduced 919 predictions to six principal components. P065 used models from the Kipoi repository. |

P154 also specifies the PyTorch 1.13.1 and PyTorch-Lightning 1.5.10 training environment and R 4.2.0 linear and logistic prediction functions. AbSplice and AlphaMissense scores came from existing resources. Supplementary Table S3 attributes SpliceAI scores to VEP, while the reporting summary excludes SpliceAI from its general VEP attribution. The component record preserves both statements. The associated methods are tracked at paper level. [Component sources and editions](STUDY-METHODS.json) · [Reporting summary, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM2_ESM.pdf#page=1) · [New and updated paper records](RELATED-SOURCE-ROLES.json)
