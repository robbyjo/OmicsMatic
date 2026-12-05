# Reference sequence for named genomic ranges

`bsgenome get-seq` retrieves sequence from an indexed FASTA for a named Bioconductor-style `GRanges` table. Use one-based, closed coordinates on a linear reference. Each input row yields a sequence in its original position. [Bioconductor BSgenome](https://bioconductor.org/packages/BSgenome/)

```sh
java -jar omicsmatic.jar bsgenome get-seq --fasta assembly.fa --index assembly.fa.fai --ranges regions.tsv --out extracted.tsv
```

Supply a plain FASTA file, its matching `.fai` index and a UTF-8 tab-separated table. If `--index` is omitted, the command looks for the FASTA filename followed by `.fai`. Before extraction, it checks contig names, lengths, sequence offsets and line widths against the FASTA bytes. It then fetches the requested intervals in chunks of 65,536 bases.

| Required column | Meaning |
| --- | --- |
| `name` | Range label. Duplicate and empty labels are retained. |
| `chrom` | Exact FASTA sequence identifier. |
| `start` | One-based first base. |
| `end` | One-based last base. A zero-width interval has `end = start - 1`. |
| `strand` | `+` retrieves forward sequence and `-` retrieves its reverse complement. A table containing only `*` uses the forward strand. |

The output repeats these columns and appends `sequence`. A header-only table produces a header-only result. Lowercase FASTA bases become uppercase. IUPAC ambiguity codes are retained and complemented on the reverse strand. The Biostrings DNA alphabet symbols `-`, `+` and `.` are self-complementary.

## Warnings and required actions

- If the index is missing or mismatched, generate a new index from the exact FASTA using `hts-tools --method fasta-index`, then supply its path. Confirm the assembly release separately. An index can be valid for a different genome assembly.
- Check chromosome names and coordinate conventions. A linear query outside its contig fails. The native interface covers explicit named ranges. Circular origin wrapping, character-vector recycling, sequence-name regex lookup and GRangesList nesting require another interface.
- A mixture of `*` and oriented strands fails in BSgenome. Resolve the strand annotations according to the source analysis before rerunning.
- Permission failures produce `SKIP3`. Invalid inputs produce `FAIL2`. Use a new output path in a writable directory. A failed conversion leaves the final output unpublished and preserves an existing destination.

P013 explicitly used `getSeq` to retrieve positive-strand sequences around human nucleosome dyads. Other papers used BSgenome as a mouse reference for motif annotation and chromVAR, identified the human hg19 genome data package in a domain comparison, or used BSgenome alongside MutationalPatterns for mutation-context spectra. These downstream analyses require the corresponding inputs and software. [Five-paper source review](../../nucleosome-study-tools.md) · [Original getSeq method](https://github.com/Bioconductor/BSgenome/blob/RELEASE_3_23/R/getSeq-methods.R)

The study comparisons cover mouse mm10 peak intervals, human hg19 accessibility intervals and human hg38 mutation context. Use the matching assembly for each study. [Mouse peak workflow](P051.md) · [Human peak comparison](P139.md) · [Psoriasis study sources and missing WGS inputs](P146-SOURCES.md)
