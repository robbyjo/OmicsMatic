# P169 colorectal cell-line ChIP-seq and ATAC-seq deposits

Law and colleagues used nf-core/chipseq 1.2.1 for ChIPmentation and nf-core/atacseq 1.2.1 for Omni-ATAC. The primary methods report default parameters for both pipelines. The EGA submissions include the original reads and BED peak files for both assays. Public metadata identifies the read designs and cell lines. Downloading either the reads or the peak files requires EGA authorization. [Paper, Methods and Data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/) · [ChIP dataset](https://ega-archive.org/datasets/EGAD50000000295) · [ATAC dataset](https://ega-archive.org/datasets/EGAD50000000296)

| Published dataset | Designs and registered cell lines | EGA runs | FASTQ files | BED peak files |
| --- | --- | ---: | ---: | ---: |
| ChIP, EGAD50000000295 | H3K4me1, H3K4me3, H3K27ac, H3K27me3, H3K36me3, CTCF and input control in C32, CL11, HT29, SW403, SW480 and SW948 | 84 single-end | 84 (294,051,189,705 bytes) | 36 (177,365,394 bytes) |
| ATAC, EGAD50000000296 | C32, CACO2, CL11, HT29, SW403, SW480, SW948 and HCEC-1CT | 19 paired-end | 38 (219,731,775,636 bytes) | 8 (33,834,067 bytes) |

Each ChIP design has two registered runs per cell line, including each matched input. ATAC has two registered runs per colorectal cancer line and five for HCEC-1CT, the normal colonic epithelial line. Counts refer to EGA run accessions. Both deposits list Illumina NovaSeq 6000. [ChIP experiments](https://metadata.ega-archive.org/datasets/EGAD50000000295/experiments) · [ATAC experiments](https://metadata.ega-archive.org/datasets/EGAD50000000296/experiments)

EGA identifies the BED outputs as peaks from each named nf-core pipeline. The public analysis records leave the genome field empty. The BED file listings omit filenames. Each one of the 36 ChIP BED accessions links to all six ChIP lines and zero experiments. All eight ATAC BED accessions link to all eight ATAC lines and zero experiments. The published file counts therefore cannot establish which individual BED belongs to a specific line or mark. [ChIP analysis record](https://metadata.ega-archive.org/analyses/EGAZ50000000193) · [ATAC analysis record](https://metadata.ega-archive.org/analyses/EGAZ50000000194) · [Metadata audit with individual BED accessions](EGA-DATASETS.json)

The authors also provide a UCSC browser session for GWAS-region annotations. Its link returned an interactive human-verification page during this audit. Track names, genomic intervals and file formats could not be verified from that response. Source Data Fig. 3 independently provides the authors’ SNP-level annotations for the example risk regions. [Authors’ UCSC session](https://genome.ucsc.edu/s/philip.law%40icr.ac.uk/CRC%20GWAS%20annotation) · [Publisher’s Source Data Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM6_ESM.txt)

## Reproduce the public audit

From the project root, run the following with Python 3 and a fresh output path. The driver reads the EGA public metadata API and verifies that experiment-specific runs account for the entire dataset. It checks both sample and experiment links for each BED and FASTQ. The output records the smallest complete FASTQ set for each assay, measured by the public file sizes and including same-line input reads for ChIP.

```sh
python tools/literature/nfcore_p169/ega_catalog.py --out ega-p169.json
```

The smallest complete ChIP comparison is SW948 CTCF, with two target FASTQs plus two input FASTQs totaling 11,941,882,184 bytes. The smallest ATAC comparison is SW403, with four paired-end FASTQ files totaling 16,553,978,417 bytes. The JSON records the eight individual file accessions. [Public file census](EGA-DATASETS.json)

For both assays in the **same cell line**, SW403 has the smallest total among the six shared lines. Two single-end CTCF runs plus two matched single-end input runs account for 16,500,395,613 bytes. Two paired-end ATAC runs add 16,553,978,417 bytes. The joint comparison requires eight FASTQ files totaling **33,054,374,030 bytes**, plus the two author-mapped BEDs. EGA records identify the runs and leave biological replicate assignments to the submitter’s manifest. [All six transfer totals and the selected FASTQ accessions](EGA-DATASETS.json)

**Original peak replay skipped.** An authorized analyst needs a grant for both datasets or the specific assay of interest under policy EGAP50000000052. With access, use the file manifest to confirm FASTQ mates or libraries, the matching author BED, assembly, and whether that BED combines replicates. Run the corresponding pinned workflow on the complete listed cell-line/design read set and compare the original and regenerated peak intervals in the same coordinate system. Report interval counts, exact coordinate matches and base-pair intersection and union. A comparison on a reduced read subset cannot qualify whole-library peak recovery. [EGA access policy](https://ega-archive.org/policies/EGAP50000000052) · [ChIP file list](https://metadata.ega-archive.org/datasets/EGAD50000000295/files) · [ATAC file list](https://metadata.ega-archive.org/datasets/EGAD50000000296/files)

## Reconciling the reported defaults with read layout

The paper describes both workflows as using default parameters. In the original 1.2.1 source for each workflow, `single_end` and `narrow_peak` both default to `false`. EGA lists the ChIP reads as single-end and the ATAC reads as paired-end. To reconstruct the ChIP analysis from these deposited reads, set `single_end=true` in the ChIP parameters file and supply the input-DNA control. For ATAC, supply both FASTQ mates. The release default selects broad peaks for both workflows. A historical command line or matching original BED metadata would establish whether the authors changed the peak mode. [ChIP 1.2.1 configuration](https://github.com/nf-core/chipseq/blob/0f487ed76dc947793ab48527d8d3025f5f3060a5/nextflow.config) · [ATAC 1.2.1 configuration](https://github.com/nf-core/atacseq/blob/1b3a832db5a53c92c2c89a4d6d79455e860461ad/nextflow.config)

## Compare authorized genome-wide BED files

Once the original BEDs and their file-to-design mapping are available, create a tab-separated file with the header below. Each row pairs one decrypted original EGA file with its reconstructed output. Obtain the cell line, target and original assembly from the authorized metadata. Use the assembly actually used by the reconstruction in the second assembly column. ChIP targets use the published protein or mark name, such as `CTCF`. Use `ATAC` for accessibility. Paths may be absolute or relative to the mapping file.

```text
ega_accession	cell_line	target	original_assembly	reconstructed_assembly	original_bed	reconstructed_bed
```

```sh
python tools/literature/nfcore_p169/compare_released_peaks.py --pairs approved-pairs.tsv --out comparison.json
```

For a whole-study comparison add `--require-all`, which checks that all 44 EGA BED accessions are present. For a selected cell line omit that flag; the report gives both the comparison count and the release count. The command verifies each original against EGA's public unencrypted SHA-256. It compares complete peak records with duplicate multiplicity, exact coordinates, and the number of common covered bases under BED's zero-based, half-open convention. File ordering and byte identity are recorded separately from record equality. **FAIL2** retains a comparison report when the complete peak records differ. **SKIP3** identifies a missing or inaccessible local file. Store the resulting study-specific report according to the EGA access agreement. [Comparator](../../../tools/literature/nfcore_p169/compare_released_peaks.py) · [Controls with released yeast broad peaks](../../../tools/literature/nfcore_p169/test_compare_released_peaks.py)

## Restore the three public publisher supplements

The archive contains the supplementary methods and figures, supplementary tables and Source Data Fig. 3. All 6,313,145 bytes passed generation-specific readback and SHA-256 verification. With access to the project reference bucket, run these commands in a new directory. The lock also provides the versioned PMC source URLs and expected SHA-256 values. [Source lock](PUBLIC-REFERENCE-LOCK.json) · [Generations and full readback](PUBLIC-REFERENCE-GCS.json)

```sh
prefix=gs://fhs-data/joehanes/omicsmatic/references/nfcore/P169/public-supplements-v1
gcloud storage cp "$prefix/41588_2024_1900_MOESM1_ESM.pdf#1796524900407281" .
gcloud storage cp "$prefix/41588_2024_1900_MOESM4_ESM.xlsx#1796524986621034" .
gcloud storage cp "$prefix/41588_2024_1900_MOESM6_ESM.txt#1796525065205101" .
```
