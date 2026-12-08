# REViewer 0.2.7 original pileups

Use `reviewer original` to render reads from an ExpansionHunter graph BAM against the repeat genotypes in the same individual's caller VCF. It runs the original Illumina executable. P179 used these visualizations to assess repeat calls. The independent HG002 benchmark below exercises the software on a public reference genome. [Tagged release](https://github.com/Illumina/REViewer/releases/tag/v0.2.7) · [GPLv3 license](https://github.com/Illumina/REViewer/blob/7cd3be55cd67566d23d9272600e484edc72edbf8/LICENSE.txt)

```sh
samtools sort -o graph.sorted.bam genotypes_realigned.bam
samtools index graph.sorted.bam
samtools faidx genome.fa
java -jar omicsmatic.jar reviewer original \
  --reads graph.sorted.bam --vcf genotypes.vcf.gz --reference genome.fa \
  --catalog loci.json --locus AR,HTT --region-extension-length 1000 \
  --executable /path/to/REViewer --out review
```

Supply the genome build, contig names, catalog and graph flank length used for the original ExpansionHunter call. The BAM must carry the caller's graph alignment tags. The executable can also be installed in `$HOME/.local/opt/omicsmatic/reviewer/0.2.7/bin/REViewer` or made available on `PATH`. Use a new output directory for each run. The timeout defaults to 3,600 seconds. The pinned binary and reference reconstruction steps are in the [runtime record](ORIGINAL-RUNTIME.json) and [generation-specific restore commands](ORIGINAL-REFERENCES.json).

Each requested locus needs a complete haploid or slash-delimited diploid `FORMAT/REPCN` for every catalog repeat. Loci can include multiple repeat motifs. Supply a single-sample VCF with its header, or subset a multisample VCF to the individual who generated the BAM. Release 0.2.7 reads the third sample field and looks for a semicolon following the INFO variant identifier. When necessary, the adapter stages the selected records with their existing REPCN values in that position and supplies the delimiter. It reports the change in `WARNINGS.md`. Single-nucleotide variant graphs require a different visualization workflow.

| Output | Interpretation |
| --- | --- |
| `original/plot.<locus>.svg` | Read placement against the selected haplotype or diplotype. |
| `original/plot.metrics.tsv` | Original repeat copy counts and matched-base allele depth by variant. The executable can cap a plotted copy count at the numeric mean fragment length. Use the caller VCF for the original call. |
| `original/plot.phasing.tsv` | Original candidate diplotypes and their phasing scores. Ties appear in the figure summary. |
| `figures.tsv` | Locus-level figure inventory, mean fragment length, candidate counts, score ties and plotted graphic element counts. |
| `analysis-status.json`, `WARNINGS.md`, `caller.log` | Completion state and repair instructions. The private caller log can contain read names and sequence. |

### Qualification on public human data

The packaged call matched the original binary **byte-for-byte for 32 SVGs and 14 numeric tables**, covering 37 repeat metrics, 70 plotted allele depths and 32 phasing candidates. Five profiles from NIST HG002 exercised seeking, streaming, CRAM, alternative graph alignment and the caller's default sex configuration. They cover six loci on four reference chromosomes, including a compound repeat. The other two cases use independent human samples from the tagged author's test suite. Their regenerated figures and deposited historical SVGs have the same XML element counts but differ in their contents. These comparisons used the executable's freshly generated figures as the reference. [Original comparison](ORIGINAL-COMPARISON.json) · [Independent native comparison](NATIVE-COMPARISON.json)

**If a run fails**, read `WARNINGS.md`. Exit 3 identifies a missing prerequisite, such as the executable, BAM index or FASTA index. Exit 2 identifies a failed or unusable analysis, such as a missing genotype, an incompatible graph, a timeout or incomplete output. Restore the indicated input and rerun into a fresh directory. When the genuine HG002 PathAligner BAM was rendered with a 1,000-base flank, the caller logged 53 inconsistent alignments and stopped. Its originating 750-base setting produced all six figures. A separate measured read-pair control completed and reported its single missing mate. Zero allele depth and tied maximum phasing scores are also reported when observed. [19 diagnostic controls](ORIGINAL-DIAGNOSTICS.json)

The source and executable archives and four reusable GRCh38 sequence references have fully verified GCS generations. The human alignments, output figures, original mismatch log and per-allele tables remain in the private research archive. Its 78 members were independently read back. [Reusable reference records](ORIGINAL-REFERENCES.json) · [Private custody receipt](ORIGINAL-RETENTION.json)

To repeat the full comparison from the previous ExpansionHunter human-data archive, prepare an empty private run directory and run these scripts on Linux. The release and original data checksums are verified before computation. The last step reruns the exact published binary, compares its outputs and tests common recovery paths. [Scripts](../../../tools/literature/reviewer)

```sh
python3 tools/literature/reviewer/original_inputs.py "$stage" docs/literature/expansionhunter/ORIGINAL-REFERENCES.json
python3 tools/literature/reviewer/original_compare.py "$stage" "$jar" "$jar_sha256" "$stage/tagged-oracles"
python3 tools/literature/reviewer/original_diagnostics.py "$stage" "$jar" "$jar_sha256"
```
