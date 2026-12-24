# Measure intron retention from STAR alignments with SIRI

Use `study-stats siri` to calculate two intron retention fractions (PI) per sample from local SAM or BAM files and a GTF. This native Java command follows [SIRI at 20d10d0](https://github.com/Xinglab/siri/tree/20d10d0cdc9cca369222734698b2485970dac8bb) with the annotation classes fixed before counting (`update=false`). It requires no separate SIRI, Python or samtools installation.

[Park and Xing (P193)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/) used SIRI with Ensembl release 87 to quantify intron retention in GTEx v8 and in a separate analysis of merged STAR alignments. The article does not specify the SIRI revision. The revision above identifies the comparison program.

**Before using PI in a tissue analysis, review `WARNINGS.md` and `samples.tsv`.** Check library orientation and sample order. Keep missing PI values as `NA`. An intron in `intron.U.txt` can have no supporting reads. Keep sample data, paths, manifests and outputs private.

For the P193 tissue filters, cis associations and comparison with released results, see [intron retention QTLs](retention-qtl.md). Choose a PI measure and supply a matched donor roster and indel mask.

## Run the public example

Build with `./gradlew executableJar` on Linux or `gradlew.bat executableJar` on Windows. Run from the project root. Place the three files from the [upstream test directory](https://github.com/Xinglab/siri/tree/20d10d0cdc9cca369222734698b2485970dac8bb/test) in `example/`. Check the [input hashes and comparison results](siri/RESULTS.json). Save this tab-separated table as `example/samples.tsv`. Each BAM is a separate sample in this test, even though the filenames contain R1 and R2.

```tsv
sample	alignment
s1	test_R1.bam
s2	test_R2.bam
```

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats siri --input example/samples.tsv --gtf example/test.gtf --length 100 --anchor 8 --read P --lib first --out retention --no-config --no-log
```

Expect 85 introns, including 21 of class U. The two samples have 11,269 and 10,348 eligible alignments. Warnings about multiple junctions and missing values are expected.

## Prepare your own run

- Use a new output directory and one unique sample ID and alignment file per row. Relative alignment paths start at the directory containing the sample table. The Java reader scans the alignments sequentially, so no index is needed.
- Supply a plain or gzipped nine-column GTF with `exon` rows, one-based inclusive coordinates, `+` or `-` strands and quoted `gene_id` and `transcript_id` attributes. Use the same assembly and contig names as the alignments. For example, `1` and `chr1` are different names. Introns are the positive-length gaps between consecutive exons of a transcript.
- Set `--read P` for paired-end data or `--read S` for single-end data. Choose `--lib first` when read 1 or the single read is antisense to the transcript, `second` when it is sense, or `unstrand` to pool strands. The second mate has the opposite orientation. Unstranded mode can change the overlap classification.
- Supply a common read length `L` and minimum anchor `A`, both positive integers in bases, with `2A ≤ L ≤ 1,000,000`. Run libraries with different lengths or protocols separately. The specified length controls the body counts and PI denominators even if the observed lengths differ.
- Allow 24 bytes of temporary storage per intron per sample, plus the exported tables. The counts file used for transposition is removed after processing.

Mapped records must carry an integer `NH` tag. The counter keeps `NH=1`, excludes CIGARs with clipping, insertions or deletions, and expects `M` or alternating `M` and `N` blocks ending in `M`. Paired records need the proper-pair bit. Use ordinary single-end flags 0 or 16. The implementation preserves the original single-end test for a decimal flag contained in the string `0,16`. For each qualifying splice, both flanking blocks need at least `A` bases for skipping support. An interior block in a multi-junction alignment contributes to the inclusion test at each adjacent junction. Counts represent alignment evidence and may include multiple contributions from a read.

## Interpret the tables

`samples.tsv` maps the one-based output column to the input sample and records its alignment hash and exclusion counts. Review `other_contigs` and `length_difference` even if the run succeeds. The `used` count includes otherwise eligible records on contigs without annotated introns.

`intron.PI.txt` has one row per distinct intron. Sample-specific counts and fractions are comma-separated in manifest order. `Annotated` indicates that an exon of the same gene and strand covers the intron. `Attributes` uses E for an exon endpoint inside the intron, I for overlap with another distinct intron, EI for both, and U for neither. `intron.U.txt` contains just the U rows.

`count_intron.txt` has no header. Its first seven fields give the intron ID, gene IDs, strands, two comma-separated flags, chromosome, start and end. Both flags switch to false when an eligible splice endpoint occurs strictly inside the intron in any sample. These flags do not reclassify U events. Each sample adds six counts in order.

1. Inclusion and skipping at the first boundary.
2. Inclusion and skipping at the second boundary.
3. Exact skips matching both ends, then unspliced reads wholly inside the intron.

The first boundary is the lower coordinate if a plus-strand gene is present and the higher coordinate otherwise. Let `J` be the sum of the two inclusion counts, `B` the intron-body count, `S` the exact skips, `n` the inclusive intron length and `K = L − 2A + 1`. The normalized skipping rate is `S/K`.

| Output | Normalized inclusion rate R |
| --- | --- |
| `PI_Junction` | `J / (L − 4A + 2 + min(n, L))` |
| `PI_JunctionIntron` | `(J + B) / (n + K)` |

Each fraction is `R / (R + S/K)`, from 0 to 1. When both rates are zero, that fraction is missing. A body-only observation can yield `NA` for the first measure and 1 for the second. Choose one measure explicitly before comparing samples.

**The P193 filters are separate.** Within each tissue the authors required mean support of at least two reads each for the spliced and unspliced forms, mean total support of at least ten and a 90th-to-10th percentile PI difference of at least 0.10. They excluded annotated indel overlaps and retained class U. Their 28,953 distinct filtered introns across 49 tissues require those additional steps and the cohort data. This command performs neither tissue selection nor QTL association.

**If analysis stops**, read `analysis-status.json` and `WARNINGS.md`. For `SKIP3` (exit 3), restore missing inputs or correct their paths. For `FAIL2` (exit 2), check sample IDs, GTF structure, alignment encoding, NH tags, eligible contigs, library settings and free space. If a short intron gives a nonpositive inclusion length, verify the read and anchor settings before retrying. Use a fresh output directory.

## Check against upstream SIRI

The [comparison](siri/RESULTS.json) covers the two public BAMs and one synthetic single-end case under all three library orientations. All 3,168 raw counts and all 406 missing PI values agreed. The largest absolute difference among 650 numeric fractions was below `5 × 10⁻¹³`. No GTEx participant data were used.

For this optional comparison, use an isolated Linux environment and a checkout of the linked revision in `siri-source`. Use Python 3.11 or later for the verification scripts with assertions enabled. The upstream program needs `python` on PATH to resolve to Python 2.7.18 with pysam 0.15.4. The comparison used samtools 1.19.2. Use simple absolute paths without spaces or shell metacharacters and fresh output folders.

```sh
python3 tools/literature/siri/original.py siri-source control
python3 tools/literature/siri/verify.py java build/cli/omicsmatic-0.4.1.jar control native-check
```

For the separate annotation check, use `Homo_sapiens.GRCh38.87.gtf.gz` and an unstranded Java run against that GTF. The upstream script processes exon rows one contig at a time. The checker compares sorted intron IDs, annotated retention indicators and overlap classes per contig. It does not compare read counts on this annotation.

```sh
python3 tools/literature/siri/annotation.py original siri-source Homo_sapiens.GRCh38.87.gtf.gz annotation-control
python3 tools/literature/siri/annotation.py check retention87/intron.PI.txt annotation-control/annotations.json
```

The original and Java annotations matched across all 36 contigs with introns, including all intron IDs, annotated retention flags and overlap classes. The Java run produced 350,697 introns and 110,072 U events across all contigs. Of those U events, 104,359 were autosomal and 4,495 were on X. Their sum equals the published 108,854. Another 1,139 were on Y and 79 on other contigs. This numerical agreement alone cannot establish which contigs the authors selected.
