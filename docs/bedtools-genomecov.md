# Whole-genome coverage with BEDTools semantics

The native Java `intervals --method genomecov` command counts how many input features cover each base. It accepts ordinary BED, compressed BED, SAM, BAM and reference-backed CRAM. Input records can overlap or repeat. Each occurrence contributes to depth. The related `intervals --method coverage` command computes the fraction of each query interval covered by a mask.

To convert BED intervals to a bedGraph of positive depth, supply a tab-separated chromosome-size file in the same assembly as the BED file.

```sh
java -jar omicsmatic-0.4.1.jar intervals --method genomecov --input junctions.bed --sizes hg38.chrom.sizes --genome-build hg38 --report bg --out junction-coverage
```

For BAM, the chromosome names, sizes and order come from its header. This example reports depth at every position, including positions with zero depth.

```sh
java -jar omicsmatic-0.4.1.jar intervals --method genomecov --input filtered.bam --genome-build GRCh38 --report d --out alignment-depth
```

| Report | Output | Coordinate and zero-depth convention |
| --- | --- | --- |
| `hist` (default) | `histogram.tsv` | Counts bases by raw depth for each chromosome and the whole genome. Fractions use chromosome or genome length, including chromosomes without records. |
| `bg` | `coverage.bedgraph` | Zero-based, half-open intervals of constant positive depth. |
| `bga` | `coverage.bedgraph` | The same intervals, including runs with depth zero. |
| `d` | `depth.tsv` | One-based positions for every base. Large assemblies can produce billions of rows. |
| `dz` | `depth.tsv` | Zero-based positions with positive raw depth. |

BED records must be grouped by chromosome. Order within a chromosome can vary. The command reports encountered chromosomes first, followed by unused sequences in dictionary order where the output mode includes them. For CRAM, supply `--reference reference.fa` and its matching adjacent `.fai`. All computations run in Java. BEDTools and SAMtools were used for independent validation.

**Choose the counting unit before running.** By default, mapped alignments contribute independently, including mapped records the caller has marked as duplicates or nonprimary. In P229, the investigators filtered those records and low-MAPQ alignments before calculating coverage. In P098, they counted chromatin-state intervals across samples and divided by the sample count. Supply the intended inputs and normalization denominator. [Methods in the reviewed papers](literature/bedtools-genomecov/SOURCE-ROLES.json)

| Option | Effect |
| --- | --- |
| `--scale X` | Multiplies bedGraph or per-base depth by X. Use the study’s read, spike-in or sample denominator. |
| `--split true` | Uses BED12 blocks, or splits aligned reads at CIGAR N operations. By default N contributes to coverage. D operations create gaps unless `--count-deletions true` is set. |
| `--strand +` or `--strand -` | Selects one strand. Strand-filtered BED requires a valid strand in column six. `--flip-mate2-strand true` reverses the strand used for selecting mapped paired second mates. |
| `--end 5` or `--end 3` | Counts the chosen end of each interval or alignment. Select either blocked coverage or an end. |
| `--paired-fragment true` | Uses the insert span for qualifying paired alignments under the BEDTools `-pc` rules. |
| `--fragment-size N` | Uses strand-oriented fixed-length alignment fragments. Reference boundaries clip the resulting span. |
| `--max-depth N` | Pools histogram depths at or above N. BEDTools 2.31.1 also caps interior bedGraph runs, emits the last run at its original depth and leaves per-base depth unchanged. |

**Warnings and recovery.** Zero covered bases produce a valid result and `WARNINGS.md`. Check input records, chromosome names, strand and fragment selection. An unknown chromosome, a chromosome that reappears after another group, invalid blocks, an inconsistent FASTA index or a changing input produces exit 2. Read `WARNINGS.md`, correct the named issue and choose a fresh output directory. Partial reports are quarantined. The manifest records assembly, input hashes, number of records and the number of bases with positive raw depth.

The packaged command matched **34 complete upstream outputs, totaling 1,236 lines**. These covered all 18 official genomecov regressions and 16 additional comparisons. Cases included overlapping BED intervals, spliced alignments, deletions, paired fragments, a populated CRAM, empty chromosomes, scaled values and one million reads covering the same 100 positions. Seven papers explicitly named genomecov or genomeCoverageBed. P111 named BEDTools for per-base depth and left the subcommand unspecified. [Upstream regression suite](https://github.com/arq5x/bedtools2/blob/705ccfdf2c9a77d71560c8adcece0663c2f5e18e/test/genomecov/test-genomecov.sh) · [Qualification](literature/bedtools-genomecov/QUALIFICATION.json) · [Pinned reference recovery](literature/bedtools-genomecov/REFERENCE-GCS.json)

To repeat the comparison, run the first command on a host with BEDTools 2.31.1 and SAMtools. Give the second command the resulting JSON, the local Java executable and a built JAR. Use a new output directory. The verifier downloads the pinned regression sources and checks their hashes.

```sh
python tools/literature/bedtools_genomecov/release_controls.py --references docs/literature/bedtools-genomecov/REFERENCE-GCS.json --oracle upstream.json
python tools/literature/bedtools_genomecov/release_controls.py --references docs/literature/bedtools-genomecov/REFERENCE-GCS.json --oracle upstream.json --java /path/to/java --jar build/cli/omicsmatic-0.4.1.jar --out coverage-check
```
