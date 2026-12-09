# Classic GERMLINE in the 250-paper review

Ringbauer, Huang and colleagues used classic GERMLINE 1.5.3 to benchmark identity-by-descent detection after downsampling and imputing ancient human genomes. Supplementary Note 10 reports **zero between-person segments** among the four benchmark individuals at the settings tried. The full-text review identified one indexed paragraph using classic GERMLINE as software. The article separately lists GERMLINE2 v1.0. [Nature Genetics article](https://doi.org/10.1038/s41588-023-01582-w) · [Supplementary Note 10, PDF pp. 27 and 30](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27) · [Attribution and screening of all 250 source texts](SOURCE-ROLES.json)

## Study settings and unavailable historical inputs

For classic GERMLINE, the authors applied the same SNP thresholds as for IBDseq, with minor allele frequency above 1% and imputation INFO above 0.8. They describe trying genotype extension and permitting up to ten homozygous and heterozygous mismatches per slice. The paper gives no full grid of flags or output records for the individual GERMLINE runs. The transversion-only sensitivity appears in the IBDseq analysis. [Supplementary Note 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27)

The benchmark involved six pairs among Afanasievo individuals I2105, I3950, I5273 and I5279. The study describes 50 downsampling replicates per depth at six whole-genome and four 1240k capture depths. Its visually curated reference contained 134 intervals from higher-quality genomes. The authors suggest phase-switch errors as an explanation for the negative calls. With zero detected segments, precision has a zero denominator. [Supplementary Note 5, PDF pp. 12–14](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=12)

**Historical replay skipped.** Exact replication requires the four-person phased replicates with their filters and maps, the GERMLINE argument grid and the 134 reference intervals. In the reviewed released files, the eight Extended Data Figure 2 worksheets supply precision and sensitivity for ancIBD and IBIS. The genome-wide ancIBD release has five between-person calls for the two benchmark IDs found under their exact published labels. Neither source provides a per-replicate GERMLINE call set. [Figure source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM9_ESM.xlsx) · [Published segment release](https://doi.org/10.5281/zenodo.8417049) · [Author code](https://github.com/hringbauer/ancIBD/tree/96cba990b29fde5b0e2a8275a05463a34e86e898)

## Reanalysis of released Hazleton genotypes

The authors' public examples contain six different ancient individuals from Hazleton. Their imputed phased genotypes are available for chromosomes 3 and 20. We preserved sample order, allele phase and marker identity when converting to PED. Each four-column PLINK MAP contains the physical position and interpolated cumulative centimorgans. The filtered panels use INFO >0.8 and the released reference-panel allele frequency strictly between 0.01 and 0.99. The target panels include eligible unfiltered loci on the released chr3 target list or in the chr20 HDF5 file. The filtered chr3 panel includes qualifying loci beyond that target list. Records at duplicate coordinates were excluded in all panels. [Panel definitions and checksums](STUDY-INPUTS.json) · [Published references and restoration details](STUDY-REFERENCES.json)

Each comparison uses 128-marker slices and a minimum length of 3. The original 1.5.3 executable reports these intervals in cM on the supplied genetic maps. The first column of results uses the default extension with one homozygous and zero heterozygous mismatches allowed. The remaining four results enable genotype extension, with the displayed mismatch allowances. These settings are specified for the Hazleton comparison. The paper's report gives the upper mismatch allowance for the Afanasievo benchmark. [Study settings](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27) · [Complete per-setting results](STUDY-COMPARISON.json)

| Panel | SNPs | Default | Genotype 1/0 | Genotype 1/1 | Genotype 5/5 | Genotype 10/10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Chr3, filtered | 102,890 | 17 | 87 | 105 | 154 | 193 |
| Chr3, targets | 76,636 | 1 | 57 | 43 | 54 | 106 |
| Chr20, filtered | 4,737 | 3 | 6 | 5 | 5 | 4 |
| Chr20, targets | 28,714 | 1 | 27 | 29 | 23 | 50 |

All counts are between-person segments. The native Java and packaged upstream commands each reproduced all 970 reported segments over the 20 configurations. All 15 fields and record multiplicities agreed. The 20 packaged upstream outputs also matched the direct executable byte-for-byte. These configurations overlap, so the 970 aggregate records count some intervals more than once. For the chromosome 20 comparison, the seven author-provided ancIBD example intervals span 462.637 cM across seven pairs. Overlapping classic GERMLINE intervals contribute their union once per reference interval. On the filtered panel, default calls covered 12.369 reference cM and none of the seven reference intervals reached half coverage. Genotype extension with 10/10 mismatches covered 389.043 reference cM and at least half of four intervals. All four classic calls at this setting were at least half covered by a same-pair reference interval. [Seven author-released example intervals](https://github.com/hringbauer/ancIBD/blob/a8e0e9b0b476666f30b6884975859dc079a07287/docs/test/example_hazelton.ch20.tsv) · [Measures for all settings and the separate genome-wide release](STUDY-COMPARISON.json)

The unfiltered chr20 target panel illustrates a different trade-off. Genotype extension at 10/10 covered 450.101 of the 462.637 reference cM. Only six of its 50 calls were at least half covered by a reference interval. Broader coverage of the seven references can therefore coexist with many additional calls. The two callers' intervals provide a measure of agreement on released data. Independent genealogical truth for these intervals is unavailable. [Interval comparison](STUDY-COMPARISON.json)

## Reproduce

Supply Python with NumPy and h5py for the first genotype projection, the original 1.5.3 executable and the packaged Java CLI. The ten input generations are already stored. The script checks each complete local input after restoration. Choose fresh output directories and set `G1` and `JAR` to the absolute runtime paths. [Reference record](STUDY-REFERENCES.json)

```sh
classic=tools/literature/germline-ibd
previous=tools/literature/germline2
existing=docs/literature/germline2
python3 -B "$classic/study_references.py" "$existing/STUDY-REFERENCES.json" refs refs-verified.json
python3 -B "$previous/study_inputs.py" refs oxford
python3 -B "$classic/study_inputs.py" oxford "$existing/STUDY-INPUTS.json" ped
python3 -B "$classic/study_run.py" ped "$G1" direct-study
python3 -B "$classic/study_run.py" ped "$G1" packaged-study --direct direct-study --jar "$JAR"
python3 -B "$classic/study_compare.py" refs ped direct-study packaged-study study-comparison.json
```
