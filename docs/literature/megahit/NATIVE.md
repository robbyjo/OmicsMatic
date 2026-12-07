# Native MEGAHIT finalization, length filters and read statistics

The Java commands support both published releases. They default to 1.2.9. Select `--release 1.1.4` for the older table semantics. Each destination must be a new directory. These operations work from supplied reads or existing contigs. To compute a new assembly, use `assemble-original`. [Original assembly guide](ADAPTER.md)

```sh
java -jar build/cli/omicsmatic-0.4.1.jar megahit read-stat --inputs reads.list --out reads-summary
java -jar build/cli/omicsmatic-0.4.1.jar megahit filter-contigs --release 1.2.9 --inputs contigs.list --min-contig-len 1000 --out filtered
java -jar build/cli/omicsmatic-0.4.1.jar megahit finalize --release 1.2.9 --intermediates assembly/intermediate_contigs --final-k 127 --min-contig-len 1000 --out final-merge
```

List one input path per line. Relative paths resolve against the list file. The reader decodes plain, gzip and bzip2 files, then streams their bytes in list order. It supports multiline sequences and qualities. An input may end in the middle of a line if the next file continues the same record. Filtering retains original base case, preserves record order, discards qualities and writes unwrapped FASTA. The minimum length is inclusive and defaults to 200.

`finalize` reads the visible `*.final.contigs.fa` fragments in lexical filename order and appends `kN.contigs.fa` for the actual final iteration. Supply the completed k value from the original assembly. The final-k file is necessary for a complete merge. The original runtime can retain its intermediate directory with `--keep-intermediates true`. [1.1.4 driver](https://github.com/voutcn/megahit/blob/b70d24b8d719af9161e5329005bc41111110dc18/megahit) · [1.2.9 driver](https://github.com/voutcn/megahit/blob/d729cca1e201ca16749b67f750b0bc5465c9a990/src/megahit)

| Command | Output files |
| --- | --- |
| `read-stat` | `read-stat.txt` reproduces the original text. `read-stats.tsv` records count, total bases, longest and shortest read, and mean length. |
| `filter-contigs`, `finalize` | `final.contigs.fa`, the original summary in `contig-stats.txt` and the corresponding `contig-stats.tsv` row with count, total bases, minimum, maximum, reported mean and N50. |

**Interpreting the reported values**

- The 1.1.4 filter rounds its arithmetic mean contig length to the nearest base, with half bases rounded up. The 1.2.9 histogram uses integer division. Lengths four and three therefore produce a reported mean of four in the older release and three in the newer one. Both use the first descending length that reaches at least half of the retained bases for N50. [1.1.4 histogram](https://github.com/voutcn/megahit/blob/b70d24b8d719af9161e5329005bc41111110dc18/histgram.h) · [1.2.9 histogram](https://github.com/voutcn/megahit/blob/d729cca1e201ca16749b67f750b0bc5465c9a990/src/utils/histgram.h)
- For read summaries, both utilities print the average to six decimal places. With zero reads the original shortest-length sentinel is 999999999 and the displayed mean is `-nan`. The native report preserves and flags that result. With zero retained contigs the contig summary contains zeros.
- The historical filter writes the identifier and comment from the sequence reader. A header without a comment can inherit the preceding comment or print `(null)`. The native report warns when it sees such a header. Use the original identifiers for joining records.
- A quality string of the wrong length stops the upstream utility at that record. The native summary and warning identify the completed prefix. A failed or skipped invocation omits its data products. [Release utility source](https://github.com/voutcn/megahit/tree/d729cca1e201ca16749b67f750b0bc5465c9a990/src/tools) · [Direct comparisons](NATIVE-COMPARISON.json)
