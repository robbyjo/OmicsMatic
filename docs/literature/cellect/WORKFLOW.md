# CELLECT 1.3.0 cell-type prioritization

CELLECT estimates whether variants near genes that are specific to a cell type carry excess GWAS signal. The workflow maps gene specificity to variants, calculates LD scores in a reference population and fits a stratified LD-score regression for each cell type. P192 applied CELLECT 1.3.0 to three Finnish adipose cohorts and three GWAS traits. Supplementary Table S1 provides the coefficient, standard error, one-sided P value and a multiplicity-adjusted P value for 108 cell-type, trait and cohort combinations. [Study](https://doi.org/10.1016/j.ajhg.2024.10.001) · [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568758.1/mmc2.xlsx) · [Pinned original workflow](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/cellect-ldsc.snakefile)

## Prepare gene identifiers

The Java commands accept the `esmu.tsv.gz` file created by OmicsMatic's CELLEX command and the original CELLECT CSV with a `gene` column. If the matrix already uses the reference Ensembl IDs, pass it directly to `annotate`, `ld-scores` or `prioritize`. For gene symbols or GEO feature IDs, run the identifier crosswalk first.

```sh
java -jar "$jar" cellect map-genes --specificity esmu.tsv.gz --reference "$ref" --out mapped
```

Use `--features features.tsv.gz` for a headerless GEO feature table. A one-column table supplies symbols directly. A two- or three-column table supplies the ID and symbol in the first two columns. The command accepts direct autosomal reference IDs, then looks for exact, case-sensitive symbols in the release's Ensembl v90 name map and v91 coordinate table. It excludes ambiguous matches and all input rows that claim the same target gene. `mapped/results/crosswalk.tsv` contains the decision for every input row. The retained matrix preserves cell types, source order and score values. This project crosswalk uses resources distributed with CELLECT. [Three-cohort mapping comparison](GENE-MAPPING.json) · [Ensembl name map](https://github.com/perslab/CELLECT/tree/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/data/maps) · [Coordinate reference](https://github.com/perslab/CELLECT/tree/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/data/shared)

## Annotate variants

```sh
java -jar "$jar" cellect annotate --specificity mapped/results/specificity.csv \
  --chrom 22 --reference "$ref" --out chr22-annotations
```

The default Java implementation places each chromosome's BIM variants in windows around the reference genes. It takes the maximum specificity for each cell type across the overlapping genes selected by the original intersection rules. The default window extends 100 kb on either side of each gene. `annotation.tsv.gz` contains the thin annotation columns, `control.tsv.gz` contains the all-genes control, and `variants.tsv.gz` gives the BIM row and overlapping genes. Variants outside the windows retain their position on the BIM axis. Select `--backend original` to run the pinned CELLECT rules. Override the reference with `--gene-coordinates`, `--chrom-sizes` and `--bim` for a matched standalone chromosome. [Annotation implementation and boundary cases](NATIVE.md) · [Genome-wide KOBS comparison](NATIVE-GENOME.json)

## Prepare LD scores and fit a GWAS

Set `ref` to the parent of the release's `data/ldsc` and `data/shared` directories. The original workflow uses the 1000 Genomes Phase 3 European PLINK panel, a 1-cM LD window, the HapMap SNP list, the v1.1 baseline annotations and regression weights excluding the MHC. Supply munged GWAS statistics with the `SNP`, `N` and `Z` columns. Confirm the ancestry, genome build and phenotype against the study. [Original CELLECT-LDSC specification](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/cellect-ldsc.snakefile) · [Pinned LDSC implementation](https://github.com/pascaltimshel/ldsc/tree/d869cfd1e9fe1abc03b65c00b8a672bd530d0617)

```sh
for c in $(seq 1 22); do
  java -jar "$jar" cellect ld-scores --specificity mapped/results/specificity.csv \
    --reference "$ref" --chrom "$c" --out "blocks/chr$c" || exit $?
done
java -jar "$jar" cellect prioritize --ld-scores blocks --reference "$ref" \
  --sumstats trait.sumstats.gz --out prioritization
```

Use the 22 saved chromosome blocks for additional traits from the same reference and specificity matrix. For a single run, supply `--specificity mapped/results/specificity.csv` in place of `--ld-scores blocks`. The option `--threads N` controls the number of chromosome workers. The final command writes the original regression output and `prioritization.tsv` with the effect estimate, standard error and one-sided P value for each cell type. Apply the appropriate correction across the full analysis family when comparing with the paper's adjusted P values. [Study methods](https://doi.org/10.1016/j.ajhg.2024.10.001)

## Runtime and warnings

Native mapping and annotation run on Java. Original annotation, LD scores and prioritization require a Linux CELLECT 1.3.0 installation with the release-matched LDSC fork. Set `--runtime DIR` or `CELLECT_RUNTIME` for a nondefault prefix. Set `--python EXE` or `CELLECT_PYTHON` for the Python 3 workflow launcher. `CELLECT_REFERENCE` supplies the default reference root. [Original runtime installation and reference restoration](ORIGINAL.md) · [P192 study data and comparisons](P192.md)

**SKIP3** means an input, reference or original runtime is unavailable. Restore the path named in `WARNINGS.md` or install the documented runtime on a permitted Linux host. **FAIL2** identifies invalid data, a failed process or an unreportable result. Inspect the retained decisions, `original.log` and `results/run.json` where present. Select a new output directory when retrying. A zero-overlap chromosome can produce valid zero annotation rows. Inspect the identifiers, chromosome and assembly before using an all-zero matrix in a regression.
