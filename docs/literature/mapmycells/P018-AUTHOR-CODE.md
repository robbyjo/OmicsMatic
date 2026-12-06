# The two P018 MapMyCells runs

Sancho and colleagues used raw RNA counts to map mouse visual-cortex nuclei onto Allen’s 10x Whole Mouse Brain taxonomy CCN20230722. Their R script names two hierarchical mapping jobs. The first job’s saved filename records 6 February 2025 and the second records 14 February 2025. Both precede the July 2025 commit used for the v1.5.5 software control. The authors identify their taxonomy and mapping algorithm but leave the deployed software version and seed unspecified. [Study methods](https://doi.org/10.1038/s41586-025-09770-w) · [Authors’ code release](https://doi.org/10.5281/zenodo.17156454) · [Mapper comparison revision](https://github.com/AllenInstitute/cell_type_mapper/commit/d79f2a5a0780170be392da3ba0e7d0eb86a36238)

For the first job the authors printed the eight most frequent class counts and the 25 most frequent subclass counts in their script. Those lists contain 23,105 and 22,501 assignments respectively. They then selected 19 cortical subclasses and ran the mapper on the selected count matrix. The first export refers to the selected Seurat object before the script defines it. Reproducing the first run requires the corresponding historical cell and gene membership. For the second run, GEO’s `vc_3.rds` contains the RNA counts and historical per-nucleus labels. The source workbook for Figure 4 covers panels C, E, G and I and Extended Data Figure 10A. [Extracted counts, filenames and script lines](P018-AUTHOR-CODE.json) · [GEO GSE298814](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298814)

## Restore the public code and figure workbook

The two reference objects received complete generation-specific readbacks. Restore both originals in an empty directory, then pass the local paths to the audit script. The compact result is reproducible from the authors’ deposited code and the publisher’s original worksheet inventory. [Source lock](P018-REFERENCE-LOCK.json) · [Generations and checksums](P018-REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/mapmycells/P018/source-audit-v1/singlenucleusRNASeq_2.R#1796535856445341' .
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/mapmycells/P018/source-audit-v1/41586_2025_9770_MOESM13_ESM.xlsx#1796535966276863' .
python /path/to/OmicsMatic/tools/literature/mapmycells/p018_author_source.py --code singlenucleusRNASeq_2.R --workbook 41586_2025_9770_MOESM13_ESM.xlsx --out /path/to/OmicsMatic/docs/literature/mapmycells/P018-AUTHOR-CODE.json --check
```
