# UCSC bigWigMerge in P113

The Nature Genetics study *Disentangling the architectural and non-architectural functions of CTCF and cohesin in gene regulation* used deepTools and UCSC bigWigMerge to make EU-seq signal tracks for visualization with scaling factors from DESeq2. The Methods report bigWigMerge in paragraph 79. The frozen corpus audit identified this use in one of 250 papers. [Study](https://doi.org/10.1038/s41588-025-02404-x) · [Source audit](STUDY-SOURCE-ROLES.json)

**Historical reproduction remains unresolved.** GSE262520 contains 60 samples and 22 processed BigWigs. The paper and series metadata omit the exact merge command, Kent release, intermediate input groups and scaling procedure needed to recreate the historical tracks. The deposited files already contain processed signal. Running DESeq2 normalization again would change the benchmark. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262520) · [Deposited files and restoration commands](STUDY-REFERENCES.json)

## Measured comparison on public mouse data

For each of two CC71 conditions, we merged its forward and reverse series-level tracks with the UCSC v479 executable and the OmicsMatic JAR using default sum and threshold settings. GSM8970950/51 identify control replicates and GSM8970952/53 identify the 100 nM AGB1, two-hour replicates. GEO does not identify either strand file as belonging to a single replicate. The comparison measures the merge operation on real data. Antisense regulation, differential expression and the effect of AGB1 require separate analyses.

| Condition | Output intervals | Bases above zero | Independent source positions | Full bedGraph bytes |
|---|---:|---:|---:|---:|
| Control, TC0 | 32,372,888 | 730,724,399 | 6,153 | 1,036,500,486 |
| AGB1, 100 nM, 120 min | 33,210,039 | 748,692,039 | 6,295 | 1,061,652,583 |

The two implementations produced identical bedGraph bytes within each condition. Independent probes used full-resolution input values at reproducibly sampled positions, including interval boundaries and gaps. Each probed signal passed the original strict threshold and six-significant-digit output check. The full-file inspection also checked chromosome grouping, non-overlap and coordinate bounds. [Output hashes and probe results](STUDY-QUALIFICATION.json)

All four tracks contain 22 chromosomes. The deposited files declare each of the 21 nuclear chromosomes one base longer than the UCSC mm10 reference. The mitochondrial length agrees. Both implementations used the deposited lengths. If another input declares different lengths for the same chromosome, use matching inputs before merging. [Archived dictionary](STUDY-DICTIONARY.json) · [UCSC mm10 chromosome sizes](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes)

## Run the comparisons

Supply Java 21 or later, local readable BigWigs and a fresh bedGraph output path. The native merge runs independently of UCSC software. The guide covers chromosome ordering, formatting, clipping and thresholds. [Native usage and errors](NATIVE.md)

```sh
java -jar omicsmatic.jar bigwig-merge --input forward.bw --input reverse.bw --out combined.bedGraph
```

To repeat the P113 benchmark, set `STAGE` to a fresh directory, `JAR` to the qualified package, `JAR_SHA` to its SHA-256 and `UCSC` to the verified v479 executable. Use Python 3.11 or later with requests and pyBigWig, plus gcloud with access to the reference prefix for the reference capture scripts. The manifests also provide generation-specific restoration commands. Put the five GEO objects under `$STAGE/inputs` and the sizes file under `$STAGE`. The comparison reads the input manifest as `$STAGE/inputs/references.json`.

```sh
tools="$REPO/tools/literature/bigwig_merge"
prefix="gs://fhs-data/joehanes/omicsmatic/references/bigwig-merge/P113-v1"
python3 "$tools/study_inputs.py" "$STAGE/inputs" --prefix "$prefix"
python3 "$tools/study_dictionary.py" "$STAGE" --prefix "$prefix"
python3 "$tools/study_qualify.py" original "$STAGE" --ucsc "$UCSC"
python3 "$tools/study_qualify.py" native "$STAGE" --jar "$JAR" --jar-sha256 "$JAR_SHA"
python3 "$tools/study_qualify.py" compare "$STAGE" --jar "$JAR" --jar-sha256 "$JAR_SHA" --ucsc "$UCSC"
```

**If a prerequisite is missing or a checksum differs**, restore the pinned files and rerun in a fresh writable output directory. The benchmark fails if an original or Java command fails, paired input lengths differ, complete outputs differ or the independent source checks fail. [Original controls and installation](ORIGINAL.md) · [Build and tests](BUILD-FINAL.json) · [Original control results](ORIGINAL-QUALIFICATION.json)

After qualification and catalog publication, cleanup recovered **8,364,691,456 bytes (7.79 GiB)** of measured free space. The Linux measurements were taken sequentially on a shared filesystem. Six reusable study inputs and the original software bundle have generation-specific restore instructions. Active human analyses and shared runtimes were preserved. [Local build cleanup](CLEANUP-BUILD.json) · [Study file cleanup](CLEANUP-STUDY.json) · [Original runtime cleanup](CLEANUP-ORIGINAL.json)
