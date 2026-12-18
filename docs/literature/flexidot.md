# Pairwise DNA dot plots with FlexiDot

Use `flexidot pair` in Java 17 or later. It produces a scalable dot plot for each pair, exact coordinates for its lines and the longest contiguous match on each strand. No Python installation or network connection is needed to analyze FASTA files.

## Read versus locus

[R029 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/#p0055) specifies 50-base words and plotting mode 1. The authors compare selected long reads with GRCh38. [Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/#fig4) and [supplementary Figure S28](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179413.1/mmc1.pdf#page=26) show separate read comparisons. The manuscript does not identify the software release. This implementation uses the [archived v1.06 script](https://github.com/flexidot-bio/flexidot/blob/925b04a6997a7d00a3d592011034502aec66f44b/code/flexidot_v1.06.py#L1682-L1802) as a comparison baseline. The script existed in 2020, before the paper.

Provide one already extracted locus and one or more selected reads. Keep the read orientation you intend to inspect. The program uses each read separately. It does not map reads, extract regions, identify breakpoints or classify variants.

```sh
java -jar omicsmatic-0.4.1.jar flexidot pair --reference locus.fa --reads selected.fa.gz --out read-plots --no-config
```

The reference is **X**. The read is **Y**. Study style puts X at the bottom and increases Y upward, using gray for forward and green for reverse-complement matches. Each panel uses independent scales across a square plotting area. The line endpoints are **1-based and inclusive on the original ungapped sequences**. For the positive-strand GRCh38 interval chrX:154,028,301–154,034,315, a FASTA of exactly that interval has 6,015 bases. Add 154,028,300 to local X to recover its genomic position. The CLI cannot establish the identity, orientation or offset of the supplied region. The study's annotations and hypothetical rearrangement in Figure 4C are separate from the exact sequence matches.

## Multi-FASTA mode

```sh
java -jar omicsmatic-0.4.1.jar flexidot pair --fasta sequences.fa --word-size 50 --out all-pairs --no-config
```

All unordered pairs appear in input order. For records A, B, C, the (X, Y) order is (B, A), (C, A), (C, B). Use `--first-only true` to limit Y to the first record. The default classic view has X on top and Y increasing down, matching the [original pairwise axes](https://github.com/flexidot-bio/flexidot/blob/925b04a6997a7d00a3d592011034502aec66f44b/code/flexidot_v1.06.py#L2303-L2431). Select either `--style study` or `--style classic` with either input form. These choices leave the coordinates unchanged. Each SVG has its own axes and legend instead of a shared collage.

- Provide plain or `.gz` FASTA with unique first-token IDs. Sequence text accepts upper- and lowercase IUPAC DNA. Hyphens are removed with a warning. Empty, all-gap or unsupported records stop the run. IDs appear in the results. Keep sensitive inputs and outputs private.
- The default `--word-size 50` follows the paper. Any positive integer word size can be used. All overlapping words qualify if at most 49% of their positions are N. Ambiguous bases must match literally. At size 50, 24 Ns qualify and 25 do not.
- Compare X with Y and with the reverse complement of Y. Each repeated word contributes every pair of occurrences. Overlapping or touching covered intervals on the same diagonal and strand form one line. A longest common substring (LCS) here is the longest of those lines. Its percentage uses the shorter ungapped length. Gaps in eligible starts need not break the line if the covered intervals touch.
- Use selected reads and loci. Time and output can grow quadratically with many sequences or highly repetitive DNA. The command does not sample or discard repeated hits. It covers nucleotide mode 1 with strict matching. Protein, mismatch, wobble expansion, annotation shading and other plotting modes are outside this command.

## Results and recovery

**Read WARNINGS.md and analysis-status.json first.** Exit 3 (`SKIP3`) means a required input was unavailable. Restore readable local FASTA files or skip analysis. Exit 2 (`FAIL2`) means invalid arguments, input or a processing error. Check the named issue and retry in a fresh output directory. When the destination cannot be created, read standard error. Successful empty plots are marked `NO_RESULT`. Check sequence lengths, N content and region selection. An empty plot does not prove absence of variation.

`pairs.tsv` lists lengths, per-strand LCS and percentage, segment count, status and SVG path. `segments.tsv` gives exact line endpoints, strand and length, linked by pair ID. Reverse Y coordinates descend. `plots/` holds standalone SVG files. `manifest.yaml` includes checksums and settings.

## Verification

[The verifier](flexidot/verify.py) compares deterministic synthetic data against the checksum-pinned original Python 2 program. Use an isolated offline environment for this historical comparison only. See `python3 docs/literature/flexidot/verify.py --help`. It checks the program's own pair ordering, lengths, strand statistics and coordinates against the Java tables and SVGs. The SVG design is original. [Controlled study reads](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/#p0395) were not used. No participant result is reproduced.
