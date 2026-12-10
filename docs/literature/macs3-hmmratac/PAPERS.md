# P023 · MACS3 HMMRATAC in RPE1 and Jurkat

Ota and colleagues used MACS3 3.0.3 to remove duplicate fragments and call accessible chromatin regions in two human cell lines. They used those regions as annotations for stratified linkage disequilibrium score regression (S-LDSC). The frozen 250-paper collection contains six papers naming MACS3. P023 alone explicitly names the `hmmratac` command. P003, P007, P110, P133 and P171 used other MACS3 operations. [Paper and Methods](https://doi.org/10.1038/s41586-025-09866-3) · [250-paper source audit](STUDY-SOURCE-ROLES.json)

## Biological samples and deposited products

| Cell type | Paper's public input | Independent source-laboratory product |
|---|---|---|
| RPE1 | SRR30621812, GSM8506788, one wild-type/mock bulk ATAC-seq library. The SRA contains 167,915,227 paired spots and 335,830,454 reads. | The source laboratory supplies a GRCh38 BigWig. Its GEO processing record names Bowtie2, Picard duplicate removal and deepTools. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8506788) |
| Jurkat | SRR12368304 and SRR12368305, both GSM4706085 and BioSample SAMN15702276. The two sequencing runs represent one control sample. | The original GEO study supplies an hg19 TDF coverage track generated after BWA mapping, Picard duplicate removal and a mapping-quality filter. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4706085) |
| K562 | The authors downloaded ENCODE replicated ATAC-seq peaks and lifted them to hg19. The authors' deposited four-column K562 BED is available for an annotation positive control. | The same paper also downloaded precomputed HepG2 and CD4+ ATAC-seq peaks. These three sources have distinct provenance from the RPE1 and Jurkat peak calls. [K562 ENCODE record](https://www.encodeproject.org/files/ENCFF590CPE/) |

The version 3 author deposit contains 1,427 ZIP entries. We checked the ZIP central directory, the CRC and SHA-256 of all 70 nondirectory entries under `code/`, and the names of all candidate peak and fragment files. Its 19 released LDSC BED files cover K562 and 18 hematopoietic populations. The archive supplies no identifiable RPE1 or Jurkat narrowPeak, fragment alignment, HMM model or command line for these calls. The five supplementary workbooks and three publisher PDF supplements include downstream statistics and sample descriptions. Supplementary Table 2 gives reference SNP fractions, enrichment and regression statistics. These files do not establish the authors' exact peak counts, coordinates, model parameters or duplicate cap. [Versioned author archive](https://doi.org/10.5281/zenodo.17174974) · [Archive-member audit](STUDY-ZENODO.json) · [Supplement audit](STUDY-SUPPLEMENTS.json) · [Run and sample crosswalk](STUDY-METADATA.json)

## Genome-wide reconstruction

The Methods specify Trim Galore 0.5.0, Bowtie2 2.3.4.1, hg19, MACS3 3.0.3 duplicate filtering and MACS3 3.0.3 HMMRATAC. The following choices make the reconstruction reproducible where those methods omit flags.

1. Recover the paired FASTQ files using SRA Toolkit 3.2.1. For RPE1, divide each mate into 17 corresponding contiguous shards in original order. Run Trim Galore in paired mode with its adapter detector and default quality and length settings. Use Cutadapt 1.18, which supports the historical `-f fastq` invocation. Check each shard's two source reports, retained count and adapter choice against the first million read-1 records used by the whole-lane detector.
2. Submit the retained RPE1 shards to a single Bowtie2 paired-end alignment in original order. Use normal end-to-end defaults and coordinate-sort with samtools. The author Methods do not identify the original hg19 Bowtie2 index build. The independently archived public index contains 84 sequence records. Nine alternate haplotypes found in newer UCSC metadata are absent from this index. Use the published index shards for both reconstructions. [Index pins](PREPROCESS-REFERENCES.json) · [Preprocessing runtime](PREPROCESS-RUNTIME.json)
3. Run the original default duplicate filter on paired BAM fragments with the built-in human effective genome size of 2,913,022,398 bp. Its automatic cap depends on the number of eligible fragments in the complete input. Use a separately labelled RPE1 `--keep-dup 1` run to measure sensitivity. The Jurkat reconstruction pools its two query-order BAMs; the RPE1 reconstruction uses one coordinate-sorted BAM. The paper provides no numerical cap.
4. Pass the resulting three-column MACS fragment file to `hmmratac` with BEDPE format and normal model defaults. Use `--save-states` for an additional diagnostic. The reconstruction leaves the HMMRATAC internal duplicate remover disabled after the separate duplicate filter. The original default training-region seed is 10151. Use one BLAS thread and a fixed Python hash seed for paired direct/packaged comparisons. [MACS3 3.0.3 implementation](https://github.com/macs3-project/MACS/blob/8a833cf29e7357311ae6dc34d69175be5702b0ba/MACS3/Commands/hmmratac_cmd.py) · [Original caller and installation](ORIGINAL.md)

The direct and packaged commands below use the same positionally deduplicated fragment input to test the original HMM fit, state path and narrowPeak output. The native paired filter is tested separately against the upstream fragment stream, including multiplicity and per-chromosome order. For a controlled repeat, create a new output directory for each command.

```sh
macs3 filterdup -i aligned.sorted.bam -f BAMPE -g hs -o direct.bedpe
macs3 hmmratac -i direct.bedpe -f BEDPE -n RPE1 --save-states --outdir direct-hmm
java -jar "$JAR" macs3 filterdup --input aligned.sorted.bam --format BAMPE --gsize hs --out native-filter
java -jar "$JAR" macs3 hmmratac --input direct.bedpe --format BEDPE --name RPE1 \
  --macs3 "$MACS3" --save-states --out packaged-hmm
```

## Check against the paper's reference SNP fractions

The authors' annotation script intersects zero-width positions at the original BIM coordinates with the autosomal BED intervals. A point exactly on either interval boundary is included by the original bedtools operation. We joined all 9,997,231 Phase 3 European reference SNP rows across 22 autosomes by their original ordered SNP ID and allele pair. Of these, 5,961,159 have minor allele frequency above 5%. No row has reported frequency equal to the cutoff. The paper's regression used HapMap3 SNPs, and its reported annotation fraction uses the broader common reference SNP set. [Authors' original archive and Figure 1 annotation script](https://doi.org/10.5281/zenodo.17174974) · [LDSC source reference](https://doi.org/10.5281/zenodo.10515792) · [Exact reference generations](STUDY-LDSC-REFERENCES.json)

The authors' K562 BED contains 254,662 autosomal intervals. The original boundary convention places 198,029 common reference SNPs within these intervals, giving 0.03321988. This rounds to the 0.033 reported for all seven K562 traits in Supplementary Table 2. Counting all reference SNPs gives 0.03418927. Mapping each BIM position as a conventional one-base BED interval instead includes 197,729 common variants. The source table reports 0.028 for RPE1 and 0.012 for Jurkat. These rounded fractions provide a benchmark for reconstructed annotations. They cannot identify the original interval coordinates. [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12893915.1/41586_2025_9866_MOESM4_ESM.xlsx) · [Measured positive control](STUDY-LDSC-K562.json)

A separate RPE1 check compares the reconstructed hg19 summit with paired flanks 2 kb away in the source laboratory's GRCh38 BigWig. Each signal window spans 100 bp and must lift uniquely, with preserved width, to the same chromosome. The design samples evenly spaced peak ranks on each canonical chromosome and excludes flanks overlapping any called peak. It records both the result treating missing bases as zero and a complete-coverage sensitivity. This comparison tests enrichment in a public track derived from the same library with independently documented processing. [Source-track comparison code](../../../tools/literature/macs3-hmmratac/study_signal.py) · [Raw reads, BigWig and chain restore commands](STUDY-REFERENCES.json)

**Warnings.** Public source data support a whole-library reconstruction and the downstream checks described here. Exact agreement with the study authors' own RPE1 and Jurkat peaks remains unverified. Compare the direct and packaged exit status, retained-fragment counts, fitted model, called intervals and any `WARNINGS.md` before interpreting an output. An unavailable runtime or failed fit needs a verified 3.0.3 installation or repaired input. A successful call with zero peaks has no summit-signal comparison.

## Handover · live whole-library qualification, 10 December 2026

| Library | Verified input → retained read pairs | Where to check progress |
|---|---:|---|
| RPE1 SRR30621812 | 167,915,227 → 166,969,988 | `$RPE/align-run.log`, `$RPE/alignment/bowtie2.log`, then `$RPE/STUDY-ALIGNMENT.json`. All 17 paired chunks selected Nextera. [Trim receipt](STUDY-TRIM.json) |
| Jurkat SRR12368304 | 17,910,190 → 17,800,084 | `$JURKAT/lanes/SRR12368304/align.json` |
| Jurkat SRR12368305 | 17,905,786 → 17,791,142 | `$JURKAT/lanes/SRR12368305/align.json`. Pool the two runs for 35,591,226 retained read pairs. [Trim receipt](JURKAT-TRIM.json) |

Both full Jurkat alignments have completed. Of 71,182,452 primary mate records, 70,644,738 mapped and 65,742,074 carried the properly paired flag. Duplicate filtering pools both lanes before peak calling. [Alignment results](JURKAT-ALIGNMENT.json)

 The RPE1 launcher waits for the verified alignment receipt, runs the direct and packaged default and cap-one comparisons, then starts the source-track, SNP-fraction and peak-overlap checks. Its progress logs are `$RPE/study-calls.log` and `$RPE/postprocess.log`. The Jurkat launcher waits for both verified BAMs before applying the pooled default filter and calling peaks. Look for `$JURKAT/whole-jurkat/{filter,direct,package,verify}.json` and `$JURKAT/whole-jurkat.log`.

For a fresh replay after alignment, set `REPO` to the project checkout, `RPE` and `JURKAT` to the corresponding prepared analysis directories, `JAR` to the checked project JAR, and `MACS3` to the MACS3 3.0.3 executable. Use a fresh RPE1 output name and a prepared Jurkat directory whose `whole-jurkat/` outputs have not been created. An interrupted job's existing logs and partial products should remain available for diagnosis. The RPE1 follow-up requires NumPy 1.26.4, pyBigWig 0.3.24 and pyliftover 0.4.1 in the selected Python environment.

```sh
tools="$REPO/tools/literature/macs3-hmmratac"
python3 "$tools/study_calls.py" --stage "$RPE" --jar "$JAR" --macs3 "$MACS3" --output replay-calls &&
python3 "$tools/study_postprocess.py" --stage "$RPE" --calls "$RPE/replay-calls"

for step in filter direct package verify; do
  python3 "$REPO/tools/literature/macs3_hmmratac/jurkat_qualify.py" "$step" \
    --root "$JURKAT" --jar "$JAR" --macs3 "$MACS3" || exit 1
done
python3 "$tools/study_jurkat_snp.py" --rpe "$RPE" --jurkat "$JURKAT" \
  --out "$RPE/STUDY-LDSC-JURKAT.json"
```

After the pooled Jurkat verifier passes, the queued Jurkat reference check revalidates its peak digest, peak count and the original K562 positive control. It writes `$RPE/STUDY-LDSC-JURKAT.json`, including an explicit skip if the successful call contains zero peaks.

The live RPE1 result is `$RPE/study-calls/STUDY-RESULTS.json`. The postprocessing step writes `STUDY-SIGNAL.json`, `STUDY-SENSITIVITY.json` and `STUDY-LDSC-RPE1.json` for eligible outputs, and identifies skipped comparisons in `study-postprocess-summary.json`. Treat the two trim receipts and K562 source check as completed evidence. Report human whole-genome calls only once the result receipts and input digests have been checked. The authors' own RPE1 and Jurkat narrowPeak files remain unavailable.

The pooled Jurkat default duplicate filter parsed 32,871,037 paired fragments. Its automatic cap of two retained 17,269,332 and removed 15,601,705. Native Java matched every retained fragment after independent per-chromosome sorting. The pooled peak comparison follows below. [Whole-library duplicate filtering](JURKAT-FILTER.json)

The RPE1 alignment retained 166,969,988 trimmed pairs from 167,915,227 starting pairs. Bowtie2 2.3.4.1 produced 333,939,976 primary mate records, with 329,039,892 mapped (98.53%). The complete BAM and its index passed checksum verification. [Whole RPE1 alignment](RPE1-ALIGNMENT.json)

The original MACS3 Jurkat call and its independently launched packaged counterpart produced the same 37,402 accessible regions. All four output files matched byte for byte and every summit fell within its reported interval. [Original Jurkat outputs](JURKAT-ORIGINAL-PEAKS.json) · [Packaged comparison](JURKAT-QUALIFICATION.json)

**Published SNP-fraction discrepancy.** The reconstructed Jurkat peaks include 12,977 of 5,961,159 common SNPs (fraction 0.002177). The authors report 0.012 in Table S2. The K562 positive control includes 198,029 common SNPs and reproduces the printed fraction of 0.033 after rounding. These are direct SNP membership counts. Estimating stratified LD scores and heritability requires a separate analysis. [Counts and reference denominators](STUDY-LDSC-JURKAT.json)

The two full-library RPE1 duplicate filters each read 162,016,586 fragments. The automatic cap of three retained 132,372,918. A cap of one retained 109,609,111. The Java and original filters agreed on the retained rows and counts for every chromosome. Their genome-wide output files enumerate chromosomes in different orders. [Whole RPE1 duplicate filtering](RPE1-FILTER.json)

**RPE1 handover, 2026-12-10 21:35 UTC.** The direct MACS3 calls have finished. The strict duplicate cap yielded 210,877 accessible regions and the automatic cap yielded 240,444. On the authorized Linux host, both packaged calls were still running in `/tmp/omicsmatic-macs3-hmmratac-study-20261210/study-calls/`, under `strict/` and `primary/` respectively. The existing watcher is queued to run `study_postprocess.py` after both finish. Check `postprocess.log` in the parent study directory for comparison status before interpreting the peak counts. The authors’ original peak files remain unavailable. [Postprocessing script](../../../tools/literature/macs3-hmmratac/study_postprocess.py)
