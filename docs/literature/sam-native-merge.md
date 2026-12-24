# Pool and filter sorted SAM/BAM files in Java

Use one list per biological group. For example, place these two paths in a UTF-8 file named `lanes.txt`. Relative paths start at the list's directory. Keep spaces literal and omit blank lines.

```text
donor-A/lane-1.bam
donor-A/lane-2.bam
```

```sh
java -jar omicsmatic-0.4.1.jar hts-tools --engine native --method sam-merge --input lanes.txt --out donor-A --seed 1 --create-index true --no-config
```

**Check the group and counts before using the BAM.** Every occurrence of a path contributes reads. Check `inputs.tsv` for repetitions, unexpected input or retained counts, and unresolved tags. Repeated paths, tags removed because their definitions are missing, and empty selections produce warnings. Fix the list or header and rerun in a fresh output directory if the warnings affect sample identity. A successful run writes `alignment.bam`, optional `alignment.bai`, per-file counts and hashes in `inputs.tsv`, totals in `results.tsv` and provenance in `manifest.yaml`. The program checks the merged stream by reading the BAM back in order.

**Skipped or failed merge.** Exit 3 for a missing file means restore the file or correct the path. Exit 2 for invalid data or arguments means inspect the diagnostic, check reference names, lengths and order, sort each lane by coordinate if needed and retry. Do not use partial results. Inspect `WARNINGS.md` when present.

## Choose the read-selection rule

Use the same options on native `sam-merge` and on `sam-view` with either engine. The default [upstream merge](../samtools-merge.md) runs an external program and does not accept these selection options. Selection acts on individual records. A surviving read does not imply that its mate survived.

| Option | Keep a record when |
| --- | --- |
| `--min-mapq Q` or `--exact-mapq Q` | MAPQ is at least Q or equals Q, respectively. Choose one. Range 0 to 255. A minimum of 60 also retains 255. |
| `--min-query-length N` | At least N bases from CIGAR operations M, I, S, H, = and X, including hard clips. A missing CIGAR contributes zero, regardless of SEQ. |
| `--require-flags F` / `--require-any-flags F` | All / at least one of the specified bits are present. |
| `--exclude-flags F` / `--exclude-all-flags F` | None / fewer than all of the specified bits are present. |
| `--region chr1:100-110` | In native mode a mapped alignment overlaps the one-based inclusive interval. Native streaming requires no input index. Upstream region selection requires indexed BAM. |

Masks are decimal integers from 0 to 4095. Zero disables the mask. Enabled conditions are combined with AND.

## Examples from the paper catalog

[P068](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600919/) required MAPQ 60 and excluded secondary and supplementary records. This example applies just that selection, before any haplotype-specific processing.

```sh
java -jar omicsmatic-0.4.1.jar hts-tools --engine native --method sam-view --input reads.bam --exact-mapq 60 --exclude-flags 2304 --out primary60 --no-config
```

[P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) describes separate selection rules. Its STAR equality case uses `--exact-mapq 255`. For the paired case, 3 requires paired and properly paired, and 3340 excludes unmapped reads, unmapped mates, secondary, supplementary and duplicate records. Prepare each donor and cell type separately.

```sh
java -jar omicsmatic-0.4.1.jar hts-tools --engine native --method sam-merge --input lanes.txt --min-mapq 30 --require-flags 3 --exclude-flags 3340 --create-index true --out pairs --no-config
```

[P025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839475/) used a library-specific length threshold. Check the length definition for each library before using the CIGAR rule. The length and mapping-quality options alone do not implement an indel filter.

Pooling units also differ. Keep [MNase concentrations](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) separate, group [resequenced libraries](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/) before duplicate handling, pool [cells by individual](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/), and check [replicates](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553301/) or [lanes](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078719/) against sample metadata. [Modified-base processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/) and [donor-specific PAR processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568759/) require further study-specific steps. These examples cover file pooling and selection only. They do not reproduce historical software versions or patient results.

## Compatibility and verification

The merge holds one current alignment per open lane and checks every input's actual order, including records that selection drops. Use local coordinate-sorted SAM or BAM with compatible dictionaries. The union must preserve each lane's order and length for each shared reference. The heap compares reference, position, forward before reverse, then input order. Ties within a lane retain their input order. A fixed seed controls identifier collision resolution. Read-group and program references are translated within each lane. Missing record-level RG or PG definitions cause the tag to be removed with a warning. Allow an open file handle per input. CRAM, name-sorted merging, duplicate detection and automatic sample inference are outside this command.

The [comparison report](sam-native-merge/RESULTS.json) includes the source passages' identifiers and hashes, seven [pinned regression inputs](samtools-merge/REFERENCE-GCS.json), and output checks against SAMtools 1.24 [merge](https://github.com/samtools/samtools/blob/dc71c7274044d1050ccb64901731373ec7e915b6/bam_sort.c) and [view](https://github.com/samtools/samtools/blob/dc71c7274044d1050ccb64901731373ec7e915b6/sam_view.c). To repeat with Python 3.11 or later, keep the paths relative to the reference directory. Put the six SAM and BAM inputs in `reference-dir/dat/` and the expected SAM in `reference-dir/merge/2.merge.expected.sam`. Supply a new report filename.

```sh
python tools/literature/samtools_merge/compare_native.py --java java --jar build/cli/omicsmatic-0.4.1.jar --samtools samtools --reference reference-dir --report checked.json
```

The official SAM and BAM fixtures each yielded 40 records, nine read groups, nine programs and five unresolved tags. Compare decoded records in order, including all optional tag types and values. HTSJDK writes VN 1.6, makes coordinate order explicit and can change optional field order. The release's expected SAM omits program lines, so the direct run checks those separately. The additional lanes and filter checks use synthetic inputs, including ties, clipping, MAPQ 255 and mixed flags. Index checks query a covered position. The verifier also requires withheld output on an out-of-order or missing lane.
