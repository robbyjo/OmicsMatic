# Run original CIRI2 and CIRIquant

Use `ciri detect-original` to identify candidates in a BWA-MEM SAM alignment. Use `ciri quantify-original` to quantify endogenous circular RNA from paired FASTQs. P183's public workflow names CIRI2 2.0.6. Its CIRIquant command has no version identifier. The single-ended MSBB analysis used CIRI2. CIRIquant 1.1.3 provides a separately pinned comparator. [P183 analysis code](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/tree/532bb9334753e4c753ca92c5d8afb34ec6215a97) · [CIRIquant v1.1.3](https://github.com/bioinfo-biols/CIRIquant/releases/tag/v1.1.3)

## Runtime and reference

On Linux, restore the publisher's environment and the standalone Perl caller into a new private prefix using the checked-in script and exact hashes. The script requires Python 3.11 or later, Perl, tar and zstd. The adapter defaults to the prefix shown below. The CIRI2 and CIRIquant code is executed by its original interpreter. Its launcher invokes the archived Python 2.7 interpreter explicitly. The standalone and bundled scripts both report CIRI2 2.0.6 and have distinct SHA-256 hashes. The standalone package includes the GPL version 2 license. CIRIquant is MIT licensed. The publisher's binary includes SAMtools 1.6, while its documentation recommends 1.9 or newer. The complete installed version and file manifest is in [ORIGINAL-RUNTIME.json](ORIGINAL-RUNTIME.json).

```sh
mkdir -p ciri-restore
python3 tools/literature/ciri/original_runtime.py ciri-restore \
  --restore docs/literature/ciri/ORIGINAL-REFERENCES.json \
  --prefix "$HOME/.local/opt/omicsmatic/ciri/1.1.3"
```

[ORIGINAL-REFERENCES.json](ORIGINAL-REFERENCES.json) gives the exact generation, restore command, SHA-256 and member hashes for the human hg19 chromosome 1 FASTA, GTF and the BWA and HISAT2 indexes. For another assembly, configure its matching FASTA, annotation, BWA and HISAT2 indexes. Paths in a configuration are relative to the YAML file, or may be absolute.

```yaml
name: hg19Chr1
reference:
  fasta: chr1.fa
  gtf: chr1.gtf
  bwa_index: chr1.fa
  hisat_index: chr1.fa
```

In the optional `tools` mapping, set `bwa`, `hisat2`, `stringtie`, `samtools`, `perl` and `java` to the installed executables. The configured HISAT2 must have its matching `hisat2-build` beside it.

## Commands and outputs

```sh
java -jar omicsmatic.jar ciri detect-original \
  --sam reads.sam --reference chr1.fa --annotation chr1.gtf \
  --stringency high --threads 2 --out detected
java -jar omicsmatic.jar ciri quantify-original \
  --left reads_1.fq.gz --right reads_2.fq.gz --reference-config chr1.yml \
  --prefix sample --threads 6 --out quantified
```

The option `--reference-config` selects the CIRIquant YAML; the top-level `--config` selects an OmicsMatic project configuration.

Read the candidate records in `detected/original/calls.ciri`. To use the standalone GPL release, pass `--ciri2 "$HOME/.local/opt/omicsmatic/ciri/1.1.3/standalone/CIRI2.pl"`. Quantification retains the upstream GTF in `quantified/original/sample.gtf`. It includes the original BSJ, FSJ and junction ratio attributes and the sequencing-depth headers. The original pipeline can use `--bed` with six columns (chromosome, **one-based inclusive** start and end, identifier, score, strand), `--bam` with the corresponding sorted, indexed genomic alignment, or `--rnaser` with a separate RNase R–treated GTF. A junction-realigned BAM serves a separate role from the supplied genomic alignment. The source defines library type 0 as unstranded, 1 as read 1 matching the sense strand, and 2 as read 1 matching the antisense strand. Use `--no-fsj true` and `--no-gene true` to request their original modes. Both commands accept `--timeout-seconds` and require a new output directory.

See `summary.tsv`, `analysis-status.json` and `WARNINGS.md` for reportability. Exit 3 identifies missing Linux software, inputs or reference resources. Exit 2 identifies invalid input, analysis failures or incomplete upstream output. When an empty analysis is reportable, the original header and zero count remain available.

## Measured comparison

The independent benchmark uses the first 750,000 synchronized public HEK293 read pairs from each of SRR3479243 (rRNA-depleted) and SRR3479244 (additionally treated with RNase R). Both run against hg19 chromosome 1. This provides real endogenous candidates and reads with a regional mapped-depth denominator. Only the reference and annotation from the original test distribution enter this benchmark. The accession reads come from the published experiment. [Gao et al., Nature Communications](https://doi.org/10.1038/ncomms12060) · [SRR3479243](https://www.ebi.ac.uk/ena/browser/view/SRR3479243) · [SRR3479244](https://www.ebi.ac.uk/ena/browser/view/SRR3479244)

[ORIGINAL-COMPARISON.json](ORIGINAL-COMPARISON.json) compares the raw direct and packaged CIRI2 and CIRIquant products. [ORIGINAL-DIAGNOSTICS.json](ORIGINAL-DIAGNOSTICS.json) records the prerequisite, input and source no-result controls. [ORIGINAL-RETENTION.json](ORIGINAL-RETENTION.json) locates the private scientific archive and [ORIGINAL-RESTORE.json](ORIGINAL-RESTORE.json) records independent runtime restoration.

The original detector found 67 high-stringency, 72 low-stringency and 314 unrestricted candidates in SRR3479244. End-to-end quantification retained 285 of the 314 enriched-library candidates and 84 of the 87 untreated-library candidates. The supplied-BAM, library-type-1 run retained zero candidates and the original returned a header-only GTF.

The original CIRIquant RNase R correction retained 79 untreated-library loci. Its direct and packaged GTFs were byte-identical on these independent runs, including the estimated correction parameters. The upstream Gaussian-mixture model does not set a random state.

For a supplied human interval with no supporting reads, both direct and packaged CIRIquant exited successfully with the same header-only GTF. The adapter also emitted a zero-call warning.

## Replay both observed libraries

All seven final CIRIquant GTFs matched every reported field, including zero-candidate and corrected results. Each of the six runs that requested gene abundance matched the original coverage, FPKM and TPM for all 5,321 genes. The four CIRI2 detector comparisons matched every scientific field after ignoring ordering within gene/read membership lists.

From the repository root, use a new staging directory and the retained Linux runtime. These commands verify the archive and all 15 extracted members before alignment. Each call invokes the published software and preserves its complete output.

```sh
stage="$PWD/ciri-replay"
mkdir -p "$stage/test_data/quant"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/ciri/1.1.3/hg19-chr1-original-indices.tar.gz#1796755328858103' "$stage/indices.tar.gz"
echo "ad4fa313f343323df01ee22ee5a4327f3993ec723873da29302460ff017510e3  $stage/indices.tar.gz" | sha256sum -c -
tar xzf "$stage/indices.tar.gz" -C "$stage/test_data/quant"
python3 tools/literature/ciri/original_inputs.py "$stage/observed" --pairs 750000
python3 tools/literature/ciri/original_initial.py "$stage" --reference-manifest docs/literature/ciri/ORIGINAL-REFERENCES.json
python3 tools/literature/ciri/original_profiles.py "$stage" --threads 2 supplied no-fsj strand1 strand2 correction bundled-high standalone-high standalone-low standalone-none
python3 tools/literature/ciri/original_profiles.py "$stage" --jar /path/to/qualified/omicsmatic-0.4.1.jar --threads 2
python3 tools/literature/ciri/original_compare.py "$stage" /path/to/qualified/omicsmatic-0.4.1.jar
```
