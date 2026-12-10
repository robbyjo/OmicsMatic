# Lift genomic ranges through a UCSC chain

`liftover-r ranges` maps one-based, closed genomic ranges using the block-intersection semantics of Bioconductor’s `rtracklayer::liftOver`. It supports single-base variants, intervals, metadata, and empty results. P201 named the Bioconductor `liftOver` workflow package for its hg19-to-hg38 conversion. The callable mapping method comes from `rtracklayer`. Workflow 1.26.0 belongs to Bioconductor 3.18. The comparator tests the corresponding rtracklayer 1.62.0 and later 1.72.0 engines. P201 supplied the workflow version; its precise mapping engine and session were unreported. [Bioconductor liftOver workflow](https://bioconductor.org/packages/liftOver/) · [rtracklayer chain mapping](https://rdrr.io/bioc/rtracklayer/src/R/chain.R)

```text
omicsmatic liftover-r ranges --input sites.tsv --chain hg19ToHg38.over.chain.gz --out mapped
```

The tab-separated input requires `id`, `chrom`, `start`, `end` and `strand`. Columns may appear in any order. Use strand `+`, `-` or `*` (unknown). IDs may repeat. Extra columns carry text metadata, including leading zeros and literal `NA`. A BED region starting at zero-based position 99 and ending at 110 converts to start 100 and end 110. Use start equal to end for a one-base variant and end equal to start minus one for a zero-width range.

```text
id	chrom	start	end	strand	gene_id
lead-1	chr1	101001	101001	*	ENSG-example
region-2	chr1	102001	103000	+	ENSG-example
```

Supply a UCSC chain in the intended assembly direction. Its **t** coordinates refer to the input assembly and **q** coordinates to the output assembly; chromosome spelling must agree with the input. The default exclusion drops a whole chain when either of its sequence names contains an underscore. `--exclude none` includes all sequence names, and other values apply a literal substring filter. The native reader handles plain text and files ending in `.gz`. It validates both declared endpoints and all aligned block and gap lengths, including in excluded headers. The Java reader accepts an end-of-file immediately after a final block. For the original R importer, retain the blank separator after each chain, including the last one.

## Reading the outputs

- `counts.tsv` has one row for each input, in input order, with its one-based `input_row`, original `id` and number of block mappings. Zero records an interval wholly in a gap, an excluded or unchained contig, or another range with no aligned overlap.
- `ranges.tsv` gives `input_row`, `id`, one-based `hit` rank, output `chrom`, `start`, `end`, `strand`, and the input metadata. Each aligned source block that intersects a range produces one output piece. Splits, repeated pieces and alternate locations are retained. Reverse mappings reflect the clipped coordinates and swap known strands. A zero-width input strictly inside a block maps to a zero-width output. Both files retain their headers for empty input.

Bioconductor’s overlap index can change hit order depending on the number of input ranges on the chromosome. When that number is smaller than the number of blocks, hits follow file order. Otherwise they follow source start, decreasing end for equal starts, and original file order for equal ranges. The Java method counts inputs per chromosome before mapping and keeps the same ordering within each input. A balanced interval index prunes disjoint blocks during lookup.

This command exports coordinates. Ref/alt alleles and other metadata pass through unchanged, including on reversed chains. To build an analysis that requires exactly one mapped variant, join by `input_row` and explicitly retain rows with `mappings = 1`. Decisions about reference-allele matching, reverse complements, strand ambiguity and GWAS effect orientation require the destination reference and the analysis’s allele policy.

## Verification

The qualification driver uses all gene spans in the human GENCODE v19 GRCh37 annotation, including noncanonical contigs, and the release's chromosome 22 exon rows. It checks every output field and every zero-hit input against both the historical and current Bioconductor runtimes. Designed examples cover competing chains, reversed source and destination strands, changes in hit order, zero widths, explicit filters, repeated IDs and metadata. [GENCODE v19](https://www.gencodegenes.org/human/release_19.html) · [Numerical verifier](../../../tools/literature/rtracklayer_liftover/native_qualify.py)

Across nine comparisons, all 87,930 input counts and all 111,200 block pieces matched both rtracklayer releases byte for byte, including metadata, mapping order and strand. Of 57,820 GENCODE gene spans, 2,065 returned multiple pieces and 80 had no mapping. Of 27,134 chromosome 22 exon rows, 82 returned multiple pieces and 76 had no mapping. These counts describe the GENCODE reference annotations and qualification controls. The P201 study analysis is reported separately. [Numerical results](NATIVE-QUALIFICATION.json) · [Reference files and restore commands](NATIVE-REFERENCES.json)
