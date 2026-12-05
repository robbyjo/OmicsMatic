# Native Biostrings operations

OmicsMatic implements three sequence and matrix operations used in the 250-paper catalog. The commands run locally in Java. Each writes a single plain TSV file in input order. Choose a new output filename in an existing directory.

## Exon GC content

```sh
java -jar "$JAR" biostrings exon-gc --fasta reference.fa --ranges exons.tsv --out exon-gc.tsv
```

Supply the uncompressed FASTA and its matching `.fai`. The command finds the index beside the FASTA by default. Use `--index` for another path. The region header is `chrom<TAB>start<TAB>end`. Use the first FASTA header token as the contig identifier. Both endpoints are one-based and inclusive. An empty range has `end=start-1`.

The MosCoverY authors pass the stored starts and ends directly to Biostrings `subseq`, including for files named BED. Their matching covariate `length` is `end-start`. The sequence `width` includes both endpoints. For a standard zero-based, half-open BED from another workflow, add one to its start to select its bases. Verify that each contig token identifies the original reference record selected by the study.

The output includes literal A, T, G and C counts, the grouped counts `GC` and `ATGC`, their ratio, and the ratio rounded as R's `round(x,2)`. Other valid DNAString symbols contribute to sequence width. A range with zero canonical bases produces `NaN` in both fraction columns and a warning on standard error. Repeated ranges retain separate rows. The command scans the FASTA once to verify the supplied index and reads requested regions in chunks. The unrounded fraction uses up to 17 significant digits so ordinary R table import retains the computed double. [Original and deposited exon comparisons](P216.md) · [Authors’ exon matching script](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/2_match_autosomal_exons.R)

## Reverse-complement a motif matrix

```sh
java -jar "$JAR" biostrings reverse-complement-pwm --matrix motif.tsv --out reverse.tsv
```

Supply a TSV with a header such as `base<TAB>p1<TAB>p2` and one labeled numeric row per matrix row. Gzip input uses a `.gz` filename suffix. Biostrings' matrix method reverses the row and column positions of the values and preserves the dimension labels. For a DNA motif in A/C/G/T row order this places the reverse-complement scores under the original base labels. The positional rule also applies to nonstandard label orders. [Recovered study matrices and controls](P013.md) · [P013 study methods](https://doi.org/10.1038/s41586-024-08333-9)

## Locate peptides on assigned proteins

```sh
java -jar "$JAR" biostrings peptide-exact --proteins isoforms.fa --queries queries.tsv --out locations.tsv
```

The query header is `query_id<TAB>protein_id<TAB>peptide`. Use the first protein FASTA header token as the target ID. These tokens must be unique. For gzip-compressed FASTA or query inputs, use the `.gz` filename suffix. Use uppercase amino-acid letters or `*`; ambiguity letters match only the identical character. Every query retains its input row number, including repeated IDs. The command reports every exact, overlapping match with one-based closed endpoints. A query with no match has blank endpoints and status `unmatched`. An unknown protein ID fails the run.

P097 reports Biostrings 2.60.2 for peptide-to-protein alignment. Its Methods leave the alignment function and scoring settings unspecified. Exact matching provides an independently testable placement for each supplied peptide and protein isoform. Inspect the study comparison before interpreting differences or estimating coverage. [Peptide and isoform comparisons](P097.md) · [P097 methods and supplementary files](https://doi.org/10.1038/s41588-025-02413-w)

## Warnings and recovery

- **SKIP3** indicates a missing or inaccessible file or output directory. Supply the named file or adjust its permissions. For a missing reference index, run `java -jar "$JAR" hts-tools --method fasta-index --input reference.fa --out index-dir`. Then add `--index index-dir/reference.fa.fai` to the exon command.
- **FAIL2** indicates an invalid request, malformed data, a mismatched reference index, an unknown contig or protein ID, or an existing destination. The diagnostic identifies the failing input. Correct it and choose a fresh output path.
- **Undefined GC and unmatched peptides** remain visible in the output. Check the assembly, input coordinate convention, and protein isoform before passing those rows to downstream analyses.

[Packaged command checks](BUILD.json) · [Independent exon boundary and rounding checks](EXON-CONTROLS.json)
