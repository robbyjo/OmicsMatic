# snpAD for ancient human diploid genomes

Run `java -jar omicsmatic-0.4.1.jar snpad --help` to list the seven operations. A BAM and reference are needed to prepare sites. Calling from an existing snpAD site file requires its priors and error matrices. Filtering and heterozygosity need only a VCF and, where applicable, a BED mask. The Java caller and both VCF operations run directly from the JAR. [Native caller and validation](NATIVE.md) · [Packaged build](BUILD.json)

## From aligned reads to diploid calls

For the four original operations, install the checksum-pinned original programs and point `--runtime-dir` to the installation root or its `bin` directory. The tested installer takes the original release archive and two new directory paths. Its Ubuntu 24.04 build uses Python 3.12, g++, BamTools, popt, NLopt and zlib. It records the resulting binaries and copies the authenticated original sources into the installation. [Installer](../../../tools/literature/snpad/original_runtime.py) · [Original source archive](https://bioinf.eva.mpg.de/snpAD/snpAD-0.3.11.tar.gz)

```bash
python3 tools/literature/snpad/original_runtime.py snpAD-0.3.11.tar.gz build-work snpad-runtime
JAR=/path/to/omicsmatic-0.4.1.jar
RUNTIME=$(realpath snpad-runtime)
snpad() { java -jar "$JAR" snpad "$@"; }

snpad prepare-original --bam sample.bam --index sample.bam.bai \
    --reference chromosome21.fa --region 21:20000001-20100000 \
    --source "$RUNTIME/source" --runtime-dir "$RUNTIME" --out prepared

snpad fit-original --input prepared/sites.snpAD --cpus 2 \
    --source "$RUNTIME/source" --runtime-dir "$RUNTIME" --out fit

snpad call --input prepared/sites.snpAD --priors fit/priors.txt \
    --errors fit/errors.txt --name sample --out java-calls

snpad call-original --input prepared/sites.snpAD --priors fit/priors.txt \
    --errors fit/errors.txt --name sample --source "$RUNTIME/source" \
    --runtime-dir "$RUNTIME" --out original-calls
```

Use the reference coordinate system and contig labels present in the BAM. The original converter includes reads at its minimum mapping quality and bases at its minimum Phred quality. A comma-delimited list such as `--read-groups lib1,lib2` selects those exact BAM read-group IDs. For separately prepared libraries, write a TSV with the header `input` and one path per subsequent line. Relative paths are resolved from the TSV. Run `join-original --inputs libraries.tsv` with the original runtime options above. The original join compares positions numerically, so join sorted libraries from the same chromosome. For chromosome-specific estimates, fit on all eligible sites chosen for that chromosome. The example fits one interval. [snpAD method](https://doi.org/10.1093/bioinformatics/bty507)

## How the two catalog papers used snpAD

**P025, Ranis13 and Zlatý kůň.** The authors selected base quality 30 and sequences at least 30 bp long, with a 35 bp sensitivity analysis. They realigned around indels using GATK 1.3-14, then fitted the error profiles and genotype frequencies separately on each chromosome. Downstream exclusions covered tandem repeats, indels, the extremes of GC-corrected coverage and sites outside depth 10–50. OmicsMatic's existing `org.jlinalg.cli.NfcoreEagerFilterCli` applies minimum query sequence length to BAM records. Supply the appropriately prepared and indexed BAM to `prepare-original`. Supply the actual retained-site intervals for the downstream VCF step. [Nature article](https://doi.org/10.1038/s41586-024-08420-x)

**P045, southern Africa.** The supplementary methods describe terminal base-quality correction, indel realignment, separate processing of untreated and UDG-treated libraries, and profile offset 31 for the treated libraries. The authors used snpAD calls from six ancient individuals, a 35 bp unique-mappability track, minimum depth four and minimum quality 30. They report each person's heterozygous count divided by all called genotypes. Their separate divergence analysis uses a strict `QUAL > 30` condition. The Zenodo release holds the study's pseudohaploid population-genetics data. A diploid estimate requires the called VCF, including callable invariant sites. [Nature article](https://doi.org/10.1038/s41586-025-09811-4) · [Zenodo deposition](https://doi.org/10.5281/zenodo.17295109)

On Vindija chromosome 21, the Java caller reproduced the complete original VCF byte for byte at 99,479 sites in the standard, reference-bias and GL comparisons. The local fit also reproduced all 68,859 deposited genotype and depth pairs for that window. Its genotype qualities matched the historical fit at only 15 of those positions. [Native comparison](NATIVE-COMPARISON.json) · [Original and historical comparison](ORIGINAL.md)

## Filter and measure heterozygosity

The original snpAD VCF uses `FORMAT/DP` for sample read depth. Site `QUAL` and genotype `FORMAT/GQ` are different scores. For the P045 genome-wide filter, the paper names a quality threshold without specifying which field it used. Choose the field explicitly. For a sensitivity comparison run the other choice into a second new directory. This example selects site `QUAL`.

```bash
snpad filter-calls --vcf java-calls/calls.vcf --mappable-bed unique35-pass.bed \
    --depth-field FORMAT/DP --min-depth 4 --quality-field QUAL --min-quality 30 --out filtered
snpad heterozygosity --vcf filtered/filtered.vcf --out summary
```

`--mappable-bed` takes retained intervals in zero-based, end-exclusive BED coordinates. Extract the passing intervals from a scored bigWig or bedGraph before supplying them. Extra BED columns are annotations. The filter processes one sample at a time, uses inclusive depth and quality thresholds, and preserves retained VCF rows. An optional `--max-depth` sets the inclusive upper bound. `filter-counts.tsv` assigns each input row to its first exclusion reason or to the retained count.

`heterozygosity` reads one or more samples and can restrict them to `--regions-bed`. The per-chromosome and all-chromosome rows show homozygous-reference, heterozygous and homozygous-alternate counts, the called diploid denominator, missing calls and other ploidies. Supply one record per selected nucleotide position, sorted within each chromosome. A fully observed phased or unphased diploid genotype with two different nucleotide alleles contributes one heterozygote. Duplicate coordinates and called symbolic or indel alleles trigger an error. An empty denominator yields `NA`. Variant-only data estimate a fraction among submitted variants. Genome-wide heterozygosity requires callable invariant positions too.

## Warnings and recovery

- **Exit 3, skipped.** Read `WARNINGS.md` for the missing file, executable, source or runtime manifest. Restore the specified input or install the pinned runtime, then choose a new output directory.
- **Exit 2, failed.** Read `WARNINGS.md` and any `runtime-error.txt` or `runtime.log`. Check coordinates, sample format, prior and error profiles, and the named field or dependency. A per-site posterior with zero probability for every genotype is undefined.
- **Completed with warnings.** Read the warning and the exclusion counts before interpreting a result. A zero denominator is reported directly. A single-pass upstream fit (`--no-repeat true`) produces priors only. Subsequent calling requires a compatible supplied error profile. Select fast fitting or reference-bias estimation separately. For both GL and log-posterior output, run two calls in separate directories.
