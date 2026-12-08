# Original Manta 1.4.0 human DNA workflow

P089 used Manta 1.4.0 to identify lymphoma rearrangements involving BCL2 and MYC. The authors then inspected candidates in IGV and estimated allele fractions from reads at the two loci. The adapter runs the original discovery and scoring program. Its public validation uses separate samples, and the paper's visual review remains a separate step. [P089 Methods](https://doi.org/10.1038/s41588-023-01561-1) · [Tagged source](https://github.com/Illumina/manta/tree/a7eaafedd8bb67589b8ab3efa65fdc2c1caa7e79)

Install the original Linux x86-64 release and a working Python 2.7 interpreter. The adapter checks the Manta version and supports `--config-manta /path/to/bin/configManta.py` and `--python2 /path/to/python2.7`. The authorized Linux installation uses `$HOME/.local/opt/omicsmatic/manta/1.4.0` and a private symlink to the existing conda-forge Python 2.7.15 installation. The original license is GPL-3.0-or-later. [Upstream release](https://github.com/Illumina/manta/releases/tag/v1.4.0) · [Copyright and license](https://github.com/Illumina/manta/blob/a7eaafedd8bb67589b8ab3efa65fdc2c1caa7e79/COPYRIGHT.txt) · [Runtime and digests](ORIGINAL-RUNTIME.json)

```text
omicsmatic manta original-call --mode paired --normal normal.bam --tumor tumor.bam --reference genome.fa --out paired
omicsmatic manta original-call --mode germline --normals samples.tsv --reference genome.fa --out joint
omicsmatic manta original-call --mode tumor-only --tumor tumor.bam --reference genome.fa --out tumor
```

Use one normal BAM or CRAM with `--normal` for single-sample diploid analysis. A joint germline manifest contains one alignment path per line with an optional `path` header. Relative paths resolve from the manifest's directory. Inputs must be coordinate sorted and indexed, with a matching indexed reference FASTA. Manta reports the sample from the first read group and substitutes underscores for spaces. Read the output sample header to confirm its labels. Missing prerequisites produce **SKIP3** and a recovery instruction.

`--region 8:107652000-107655000,11:94974000-94989000` supplies two 1-based inclusive regions. `--regions targets.bed.gz` supplies a bgzip-compressed, tabix-indexed BED with 0-based half-open intervals. These options constrain calling. The original program still derives alignment statistics from the input BAMs. `--exome true` selects the upstream targeted-data depth-filter setting. Distribution defaults govern omitted caller settings. `--threads` and `--memory-gb` control local workflow execution. [Original user guide](https://github.com/Illumina/manta/blob/a7eaafedd8bb67589b8ab3efa65fdc2c1caa7e79/docs/userGuide/README.md)

## Reading the results

`original/results/variants/` holds the original BGZF VCFs and TBI indexes, and `original/results/stats/` contains the scientific workflow statistics. The adapter verifies that the expected callsets exist and their first records can be read through their indexes. `summary.tsv` gives records, PASS, filtered, unassessed and sample columns. **FILTER=. means the candidate was unassessed.** An indexed VCF with zero records remains a valid output and produces a warning.

| Mode | Output interpretation |
|---|---|
| Paired | `somaticSV` scores tumor–normal calls, `diploidSV` scores the normal. |
| Germline | `diploidSV` contains diploid genotype calls for the supplied normal sample or samples. |
| Tumor-only | `tumorSV` reports single-tumor evidence and source filters. This mode has no matched normal or calibrated somatic score. |
| All | `candidateSV` and `candidateSmallIndels` contain candidate records. |

The original C++ programs read supplementary-alignment coordinates from SA tags. If an alignment points to a contig absent from a reduced BAM/FASTA dictionary, Manta reports an error. The adapter stops the owned workflow, emits **FAIL2** and names the missing chromosome. Restore the complete matching dictionary and FASTA, or explicitly prepare a regional sensitivity retaining only alignments fully represented by its dictionary. Failed runs publish the warning and status. Rerun corrected input into a new directory. [Observed regional diagnosis](ORIGINAL-REGIONAL.json) · [Seven diagnostic checks](ORIGINAL-DIAGNOSTICS.json)

## Measured comparisons

The vendor's demonstration contains paired HCC1954 breast cancer and matched-normal TCGA Benchmark 4 reads spanning COSMIC rearrangement COST16011. Running the distributed demonstration reproduced its expected somatic VCF under the authors' comparison rule. Across all five profiles, the package reproduced 17 original callsets including the full record order, sample fields, INFO/FORMAT declarations and scores. Only the five kinds of date, source or run-path header excluded by the vendor's own verifier were ignored. [Vendor demonstration](https://github.com/Illumina/manta/blob/a7eaafedd8bb67589b8ab3efa65fdc2c1caa7e79/src/demo/README.md) · [Original-versus-packaged results](ORIGINAL-COMPARISON.json)

| Measured input | Candidate SV / small-indel records | Scored records |
|---|---:|---|
| TCGA demonstration, matched pair | 5 / 0 | 5 PASS somatic, 0 diploid |
| TCGA demonstration, tumor only | 5 / 0 | 5 PASS tumor-only |
| TCGA demonstration, normal only | 0 / 0 | 0 diploid |
| Independent 10x linked-read assay of the same HCC1954 cell line, chr21 | 107 / 74 | 7 diploid, 2 somatic |
| Two independent 1000 Genomes Phase 3 participants, joint chr21 | 78 / 70 | 5 PASS diploid |

The five vendor somatic records comprise four breakend records forming two mate pairs and one inversion record. The two 10x somatic inversion records both failed `MinSomaticScore` with scores 16 and 14. **The 10x regional sensitivity yielded zero PASS somatic records.** The original regional BAMs contained SA tags to contigs omitted from the chr21 dictionary. The separate sensitivity omitted 8,257 tumor and 10,493 normal alignment records with such tags. It retained 444,468 tumor and 454,942 normal alignments with their original coordinates and sequence fields. [10x input recovery](../delly/ORIGINAL-INPUTS.json) · [Regional counts](ORIGINAL-REGIONAL.json) · [Phase 3 input recovery](../delly/NATIVE-RETENTION.json)

The unmodified release archives, their vendor-supplied demonstration and the hg19 chr21 reference have exact GCS restore commands. The separately obtained human alignments and measured results are retained on the authorized Linux host. [Reusable references](ORIGINAL-REFERENCES.json) · [Scientific retention](ORIGINAL-RETENTION.json) · [Reproducible scripts](../../../tools/literature/manta/)
