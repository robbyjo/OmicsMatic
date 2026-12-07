# Original dRep 2.6.2 on freshwater reference genomes

Matt Olm published the 58,470-byte dRep 2.6.2 source distribution on May 28, 2020. All 15 checked files, including the executable script, package modules, version and setup script, match the upstream commit labelled `2.6.2`. The package metadata and CLI banner identify the MIT licence. The historical source commit has no separate top-level licence file. [Original PyPI release](https://pypi.org/project/drep/2.6.2/) · [Original source commit](https://github.com/MrOlm/drep/tree/71c9ca297f365129f3607797e25644414a742d0d) · [Original environment and file digests](ORIGINAL-ENVIRONMENT.json)

The independent Linux installation uses the unchanged original Python modules, Mash 2.3 for primary comparisons and either MUMmer 3.23 or fastANI 1.33 for secondary comparisons. NUCmer's own program version within MUMmer 3.23 is 3.1. ANImf runs NUCmer and filters alignments through `delta-filter`. The source release defaults to 99% secondary ANI, 10% minimum alignment coverage, the larger directional coverage and average linkage. The empirical comparison below explicitly sets secondary ANI to 95% and minimum coverage to 40%. [2.6.2 CLI settings](https://github.com/MrOlm/drep/blob/71c9ca297f365129f3607797e25644414a742d0d/drep/argumentParser.py)

## Reference assemblies

These four public RefSeq assemblies of freshwater cyanobacteria provide close relatives and a separate genus. The FASTAs include all deposited replicons. Lengths, species labels and CheckM estimates were verified against the original accession records. The quality table uses NCBI's measured completeness and contamination. Those records do not supply strain heterogeneity. dRep uses zero for that score term when the column is absent. [Reference digests and generation-pinned recovery](ORIGINAL-REFERENCES.json) · [Original scoring code](https://github.com/MrOlm/drep/blob/71c9ca297f365129f3607797e25644414a742d0d/drep/d_choose.py)

| Reference | RefSeq assembly | Bases | Replicons | Completeness (%) | Contamination (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| *Synechococcus elongatus* PCC 7942 | GCF_000012525.1 | 2,742,269 | 2 | 98.63 | 0.62 |
| *S. elongatus* PCC 6301 | GCF_000010065.1 | 2,696,255 | 1 | 96.81 | 0.54 |
| *S. elongatus* UTEX 2973 | GCF_000817325.1 | 2,744,626 | 3 | 98.63 | 0.72 |
| *Synechocystis* sp. PCC 6803 | GCF_000009725.1 | 3,947,019 | 5 | 99.41 | 1.24 |

With a 90% primary ANI cutoff, Mash produced 16 directed rows and placed the three *S. elongatus* assemblies in one group. The separate *Synechocystis* group contains a single assembly. Secondary comparison therefore produced 10 directed rows, including self-comparisons. Both ANImf and fastANI recovered the same two groups. With measured quality included, PCC 7942 scored 98.74535213100089 and was selected within the three-genome group. The singleton PCC 6803 scored 96.48654507023144. Under the source's explicit `--ignoreGenomeQuality` mode, the winner in the first group changed to PCC 6301 (3.215380481738731).

At 98% minimum completeness and 1% maximum contamination, PCC 7942 and UTEX 2973 passed and PCC 7942 was selected. Upstream `Bdb.csv` contains the two survivors. Its `genomeInformation.csv` still retains quality records for all four inputs, with missing assembly-length and N50 values for the two rejected rows. Reading that input-quality table as a list of passing assemblies would double the reported denominator.

**Pairwise identity.** The original UTEX 2973 paper describes 99.8% genomic identity to PCC 7942. On the versioned assemblies used here, ANImf reported 99.98795% identity across its aligned segments in either direction, with 330 alignment errors. Its larger-direction coverage was 99.8305% or 99.8318%, depending on alignment direction. fastANI estimated 99.9959% and 99.9935% from its mapped fragments. These estimators describe sequence included in each method's comparison, and the original paper provides a separate genome-wide summary. [UTEX 2973 reference publication](https://doi.org/10.1038/srep08132)

## Packaged comparison

The original executable and the packaged command agreed on all 1,290 fields across 238 rows in 43 output tables, including row order. The comparison uses the FASTA basename for the input-location column. Seven representative FASTA copies matched byte for byte. All 32 expected PDFs had the original filenames and valid PDF headers. Figure pixels were outside the comparison. [Original and packaged results by run](ORIGINAL-COMPARISON.json)

The five native Java operations reproduced all four genome lengths and N50s, both genomes passing the stricter quality filter, 22 primary cluster assignments from Mash and 22 secondary cluster assignments from ANImf or fastANI. All 21 original genome and representative scores across four dereplication runs matched with zero absolute error. The number of assignments counts repeat checks across six runs. [Native measurements and cluster assignments](ORIGINAL-COMPARISON.json)

## Reproduction

The reference receipt records each source URL, byte size, SHA-256, GCS URI and exact generation. Download each `uri#generation` entry using `gcloud storage cp`. Supply the resulting directory as `ORIGINALS`. The install helper uses a caller-provided Linux micromamba executable and the 95 exact conda-forge/Bioconda package records in the environment lock. It checks original module bytes against the source and validates the dRep banner. The four environmental reference genomes have measured quality already, so these controls do not require a new CheckM database run. [Reference receipt](ORIGINAL-REFERENCES.json) · [Environment restore helper](../../../tools/literature/drep/original_environment.py)

```bash
python3 tools/literature/drep/original_environment.py \
    --lock docs/literature/drep/ORIGINAL-ENVIRONMENT.json \
    --source "$ORIGINALS/drep-2.6.2.tar.gz" --micromamba "$MICROMAMBA" --prefix "$RUNTIME"
python3 tools/literature/drep/original_inputs.py \
    --references docs/literature/drep/ORIGINAL-REFERENCES.json --originals "$ORIGINALS" --out freshwater-inputs
python3 tools/literature/drep/original_compare.py --inputs freshwater-inputs --runtime "$RUNTIME" \
    --run-direct --direct direct-results --jar "$JAR" --out packaged-results
```

Use new output directories. The locked environment was restored independently on Linux using micromamba 2.10.0 and all 95 original dependency packages. Both installations reported dRep 2.6.2. The Linux micromamba archive used for the check has SHA-256 `9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b`. [Original micromamba archive](https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2) · [Environment lock](ORIGINAL-ENVIRONMENT.json)
