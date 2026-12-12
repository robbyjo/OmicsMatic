# Prepare HPRep anchor bins

Run `hprep anchors` on the peak list for a HiChIP or PLAC-seq library. It writes `anchors.txt` with tab-separated `chr`, `start` and `end` columns for the HPRep scoring manifest. Use the same genome build, bin width and set of autosomes when preparing the normalized contacts. [Full workflow](README.md)

```sh
java -jar omicsmatic.jar hprep anchors --peaks library.bed.gz \
  --resolution 5000 --chromosomes 22 --out library-anchors
```

Supply a headerless peak file with chromosome, start and end in its first three columns. The command uses the literal autosome names `chr1` through `chrN` and accepts plain or gzip-compressed input. Duplicate peaks and overlapping bins produce one output row per genomic bin. Output follows numeric chromosome order and ascending genomic position.

The standalone exporter accepts nonnegative integer coordinates and bin ends through 2⁵³. It writes a warning when a bin exceeds the Java scorer’s signed 32-bit range. The original R helper and Java exporter both produced bins starting at 2,999,995,000 and 3,000,000,000 in a wide-coordinate control. At positions near 2⁵³, R can treat adjacent bin starts as numerically indistinguishable when expanding a peak. The command reports that condition and follows the original bin selection. [Wide-coordinate controls](ORIGINAL-ANCHORS.json)

Both endpoint coordinates determine which bins to include. At 5-kb resolution, a peak from 4,990 to 5,000 contributes `chrN 0 5000` and `chrN 5000 10000`. In the public cortex peak set six peaks ended exactly on a 5-kb boundary. Using an end-exclusive interval rule would omit six real anchor bins. [Original helper](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/find_anchor_bins.R)

**Skipped analysis (exit 3).** Restore the missing peak file and run the command again in a fresh output directory.

**Failed analysis (exit 2).** Inspect the reported peak coordinates, chromosome spelling and requested bin width. The upstream helper needs at least one peak spanning two or more bins on each requested autosome. If the diagnostic identifies a chromosome with only within-bin peaks, verify the peak set against the assay and genome build. Any change of bin width also requires regenerating the associated contact inputs. The upstream R control exited with a non-finite start error on this case. [Independent original controls](ORIGINAL-ANCHORS.json)

## Verify a prepared anchor table

The public cortex study contributed 23,340 peaks across 22 autosomes. At a 5-kb bin width, Java and the original R helper emitted the same 31,045 sorted bins. The source control set also covers unsorted and overlapping peaks, duplicates, ignored non-autosomes, wide coordinates and the upstream failure when a requested chromosome has only within-bin peaks. [Study inputs](P046-STUDY.json) · [Original controls](ORIGINAL-ANCHORS.json) · [Package tests](ANCHOR-PACKAGE.json)

The new JAR scored all 12 libraries using the Java-generated anchors. Its 1,452 chromosome scores, 290,400 distance-stratum records, 80 smoothing trials and 66 wide-format result rows matched the earlier run with R-generated anchors byte for byte. All 15 focused Java tests passed. [End-to-end comparison](ANCHOR-VALIDATION.json) · [Retained study score tables](NATIVE-STUDY-SCORES-ARCHIVE.json)

If you have both output tables, check every coordinate against the input peaks with the supplied verifier.

```sh
python tools/literature/hprep/check_anchor_bins.py --peaks library.bed.gz \
  --reference original-anchors.txt --native library-anchors/anchors.txt \
  --resolution 5000 --chromosomes 22 --out anchor-check.json
```

## Cleanup

After publication, the dedicated Windows build and its two daemon logs, the Linux study replay and the synthetic R controls were removed. Those cleanups increased free space by 1,083,215,872 bytes across the measured filesystems. The public study inputs and exact scientific score tables have verified recovery records. [Windows build cleanup](CLEANUP-ANCHORS-WINDOWS.json) · [Study replay cleanup](ANCHOR-STUDY-CLEANUP.json) · [Original controls cleanup](ANCHOR-ORIGINAL-CLEANUP.json) · [Score archive](NATIVE-STUDY-SCORES-ARCHIVE.json)

The superseded Windows HPRep qualification build was also removed after its executable and reference files were verified against retained copies. This recovered another 831,299,584 bytes. [Superseded build cleanup and restoration](SUPERSEDED-BUILD-CLEANUP.json)
