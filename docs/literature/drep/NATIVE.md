# Native dRep 2.6.2 operations

Build the current source with `./gradlew executableJar` or `gradlew.bat executableJar`. The examples use `omicsmatic.jar` for the resulting JAR under `build/cli`. Provide a new output directory for every run. Source defaults below are from the original **2.6.2 command-line parser**. [Pinned upstream release](https://github.com/MrOlm/drep/tree/71c9ca297f365129f3607797e25644414a742d0d) · [Original executable workflows](ADAPTER.md)

## Assembly statistics and genome quality

```sh
java -jar omicsmatic.jar drep genome-info --genomes genomes.txt --out assembly
java -jar omicsmatic.jar drep filter --genomes genomes.txt --genome-info quality.csv \
    --min-length 50000 --completeness 90 --contamination 5 --out screened
```

List one FASTA path per line, relative to the list file or absolute. Use distinct basenames because dRep uses the basename as the genome ID. The `genome-info` command writes `genomeInformation.csv` with the file location, total sequence length, N50 and genome ID. It reads assemblies a line at a time and keeps contig lengths in memory. The historical dRep N50 uses the first contig that takes cumulative length **strictly above** half the assembly length. Contigs of lengths 6, 3 and 3 therefore yield an N50 of 3. An empty assembly has length zero and a missing N50. The Java reader accepts plain or gzip-compressed FASTA.

The `filter` command accepts a dRep genome information table with `genome`, `length`, `completeness` and `contamination`. Supplying the FASTA list allows it to calculate lengths directly and add missing assembly-statistic columns. Completeness and contamination are on a percentage scale. The defaults are 50,000 bases, 75% minimum completeness and 25% maximum contamination. Equality passes all three thresholds. In this historical release, zero disables the corresponding percentage cutoff. Explicit `--ignore-genome-quality true` applies only the length filter. The output contains the passing rows. An empty result includes a warning explaining the cutoffs.

## Recluster existing pairwise comparisons

```sh
java -jar omicsmatic.jar drep primary-clusters --pairs Mdb.csv --primary-ani 0.90 --out primary
java -jar omicsmatic.jar drep secondary-clusters --pairs Ndb.csv --algorithm ANImf \
    --secondary-ani 0.95 --minimum-coverage 0.40 --out secondary
```

`primary-clusters` reads the original Mash table columns `genome1`, `genome2` and `similarity`. It checks reciprocal distances and the diagonal, preserves the original single-precision Mash conversion and writes assignments to `Cdb.csv`. This stage needs at least two genomes.

`secondary-clusters` reads `reference`, `querry` (the original spelling), `ani`, `alignment_coverage` and the original `primary_cluster` where available. A table without the primary-cluster column describes one primary group. Rows must supply both directions and self-comparisons for each group. Each direction at or below the coverage cutoff contributes zero ANI. Self-ANI is set to one. The program averages reciprocal ANI, then clusters the resulting distances within each primary group. The default secondary ANI is **0.99** and minimum coverage is **0.10**. A singleton primary group gets the source's secondary label ending in `_0`. The selected comparison algorithm controls input precision for ANImf and ANIn. Specify `--algorithm fastANI` for fastANI tables.

Both native stages support `--linkage average` (the dRep default), `complete` and `weighted`. They operate on already calculated similarities. To calculate Mash and whole-genome comparisons from FASTAs, use `compare-original` or `dereplicate-original`. Primary and secondary files correspond to the inputs from their original run. Changing primary groups can require computing additional pairwise ANI. [Runtime guide](ADAPTER.md)

The two native linkage stages were checked against the released Python functions with SciPy 1.9.3. Six primary cases checked 138 genome assignments. Eighteen secondary cases checked 2,682 assignments, including reciprocal comparisons with coverage below, equal to and above the threshold, ties, singleton primary groups and both ANImf and fastANI input precision. All **2,820 assignments** agreed in their actual cluster labels and row order on Windows and Linux. These are controlled software cases. The environmental study comparison uses observed assemblies and quality values. [Linkage results](NATIVE-LINKAGE.json) · [Portable original-version check](../../../tools/literature/drep/native_linkage_checks.py) · [Study evidence](PAPERS.md)

## Select one representative per secondary cluster

```sh
java -jar omicsmatic.jar drep choose --clusters secondary/Cdb.csv \
    --genome-info screened/genomeInformation.csv --out representatives
```

Each secondary cluster must have a matching information row for every genome. The default score is completeness minus five times contamination, plus contamination times the strain heterogeneity fraction, plus one half of log₁₀(N50). The weight for log₁₀(assembly length) defaults to zero. Use `--completeness-weight`, `--contamination-weight`, `--strain-weight`, `--n50-weight` and `--size-weight` to set the five terms. A missing strain-heterogeneity column contributes zero. A missing value in a present column propagates to the score. In quality-ignored mode, only the N50 and length terms contribute. Supplying `--genomes` allows the program to calculate missing length or N50 columns.

`Sdb.csv` gives every candidate score in cluster-table genome order. `Wdb.csv` gives one winner per cluster, in order of first appearance. For exactly tied maxima, the first genome in the cluster table wins. A missing score remains visible and cannot win against a scored candidate. A cluster with all scores missing fails with a diagnostic.

A separate comparison exercised four scoring specifications and five filters on 72 assemblies with tied candidates, missing values and quality measurements on the cutoffs. All 48 representative decisions and 360 filter decisions matched the released Python functions. Across 288 candidate scores the largest absolute difference for the finite values was 2.22 × 10⁻¹⁶. Windows and Linux agreed on every case. [Quality comparison](NATIVE-QUALITY.json) · [Source-based check](../../../tools/literature/drep/native_quality_checks.py)

**If a run is skipped or fails**, read `WARNINGS.md` and `analysis-status.json`. Exit 3 identifies a missing input. Restore the named file and rerun. Exit 2 reports malformed or incompatible inputs, including missing reciprocal pairs and unscorable clusters. Inspect genome names, numeric scales, column meanings and the chosen thresholds. Failed analyses leave diagnostics in the result directory.
