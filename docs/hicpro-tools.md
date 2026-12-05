# Complete original HiC-Pro workflow

## Count contacts per chromosome

`hicpro-tools --chromosome-counts CONTACTS.pairs.gz` reads the mapped, seven-column pairix projection produced by the HiC-Pro workflow. It accepts plain text, gzip and BGZF. Supply one library at a time. A headerless file uses `readID, chr1, pos1, chr2, pos2, strand1, strand2` in tab-separated order. A declared seven-column header may also use `chrom1` and `chrom2`. Positions are positive one-based integers and strands must be `+` or `-`.

The command writes a TSV after reading the complete input. It counts a cis contact once on its chromosome. Each trans contact contributes one to each chromosome it touches. The `trans_first` and `trans_second` columns preserve the source endpoint order. Summing `trans_count` over all chromosomes counts each trans contact twice. Chromosome labels appear exactly as supplied, in order of first appearance. The command applies no mapping, deduplication, chromosome filtering, matrix balancing or normalization.

To total a symmetric cis contact matrix, add `--bin-size BP`. For example, the organoid comparison uses `--bin-size 1000000`. The two extra columns count the contacts on the diagonal and the sum across all matrix cells for each chromosome. A one-based position `p` belongs to bin `(p - 1) / BP` using integer division. A cis pair within one bin contributes one to the matrix sum. A cis pair spanning two bins contributes two, once in each orientation. Trans counts retain their original definition. Memory use scales with the number of observed chromosome names.

On the complete P228 public organoid library, the packaged Java command matched an independent count of 166,653,664 contacts on all 179 observed chromosomes and contigs. At 1 Mb, all 22 symmetric cis row sums and all 22 trans counts match the authors’ Table S3 exactly. [Matrix comparison](literature/hicpro-contacts/P228-MATRIX-RESULTS.json) [Study comparison and source recovery](literature/hicpro-contacts/P228.md) · [Packaged Java checks](literature/hicpro-contacts/JAVA-QUALIFICATION.json)

**Input errors return exit 2.** Check the file and the reported row, including column order, coordinates and strands. Supply mapped seven-column contacts. Discard output from a failed run. [Pairix format](https://github.com/4dn-dcic/pairix/blob/master/pairs_format_specification.md)


`hicpro-tools` runs the standalone original HiC-Pro 3.1.0 source, commit `de77ff9cc9dd927989e661f74454aeac24a61791`, using its original direct dependency pins and a complete locked environment. It provides complete reference indexing, global and local alignment, paired-read filtering, restriction or DNase classification, duplicate removal, raw maps, original ICE normalization and native Java audits. Runtime execution needs Ubuntu 24.04 x86_64; saved native verification also works on Windows.

```sh
java -jar omicsmatic-<version>.jar hicpro-tools --export-setup NEW_SETUP_DIRECTORY
java -jar omicsmatic-<version>.jar hicpro-tools --request REQUEST.json --out NEW_OUTPUT_DIRECTORY
java -jar omicsmatic-<version>.jar hicpro-tools --verify PRIVATE_BUNDLE --scratch NEW_VERIFICATION_DIRECTORY
```

Read the exported SETUP.md, complete permitted exact setup, and create a new runtime binding report. Existing reports are preserved. Export performs no installation or analysis. If setup is forbidden or unavailable, **SKIP3/exit3** means the dependent analysis is skipped. Downloads/installations remain separate from scientific execution.

The exported `request-example.json` gives the entire strict schema. Replace its placeholder paths, literal reference provenance, complete sample/library list, protocol and scientific settings. Its DNase settings are an explicit software-control example. It supplies no author recipe or inferred assay. Declare every technical library under its one sample object. Original FASTQ basenames and mate markers must match; biological identifiers and input order are preserved. Restriction mode requires a complete explicit fragment BED and ligation motif; DNase requires fragments=null, an empty ligation motif and null fragment/insert bounds. Every filter, alignment option vector, matrix resolution, ICE threshold and resource maximum is explicit. Capacity failure never admits a prefix of the cohort or reference.

The original complete FASTA, chromosome sizes, fragment BED when used, every raw FASTQ, all six original Bowtie2 index components, source outputs and logs are retained. The original working graph remains at `workspace/`; a closed physical capture is at `bundle/`. Exact original link texts are recorded separately so native verification needs no Linux filesystem symlinks. Keep the exact producing JAR. A saved bundle is an integrity record, not authentication of execution history.

Native checks read every input pair, match each original mate's complete global mapped/unmapped ID multiset, validate paired-BAM membership and source class rows, orientations, counts, duplicate coordinate-key membership and every raw map cell/BED row. Restriction interaction BAMs preserve every original SAM field except the original appended CT classification tag, which is checked for every record. Original GNU version-sort chooses duplicate representatives; the audit checks membership, multiplicity and the complete coordinate-key population without claiming to reproduce GNU's chosen order independently.

Every normalized matrix and bias vector is also replayed through the unmodified original iced 0.5.10 API with the same full raw matrix and settings. Matrix and bias bytes must match completely. The original iteration log must support convergence at every requested sample/resolution before a completed-result seal is written. A native ICE refit and optimal biological mapping are outside this contract.

**Prominent warnings and required actions**

- Any nonconverged normalization gives **FAIL2/exit2**, even when the original pipeline exits successfully. The full raw maps, native audits, original and byte-identical replay matrices/biases remain retained; normalization is unreportable. Inspect `bundle/normalization/SUMMARY.json`, `WARNINGS.md`, `FAILURE.json` and all original stderr. No complete result is admitted.
- Invalid input, source failure, integrity or capacity failure also gives FAIL2. Resolve the actual cause before a NEW attempt. Preserve failed fits and original bytes; do not subset inputs, change scientific thresholds, replace NaN values or refresh saved identities to force passing.
- Original DNase 3.1.0 ignores GET_PROCESS_SAM, including `process_bam=true`. This source supplies no DNase interaction BAM. The ignored flag is recorded; use the complete class TSVs and native reports.
- Source restriction-fragment equality compares interval coordinates across chromosomes. Equal-coordinate trans pairs can receive same-fragment classifications. Original strict position ties, missing/ambiguous fragment behavior and possible one-base BED tail overruns are preserved and flagged. A missing-fragment restriction singleton can expose a stale/uninitialized upstream fragment name; that unsupported writer state refuses complete admission rather than repairing its row.
- Original filtered NaN biases and any omitted ICE tail bins remain explicit. They are never filled. Missing or unmapped output supplies no negative biological evidence.
- This contract requires all original interaction-class tables and upper raw maps. Unqualified capture-target, allele-specific and source-owned/subsetting alignment options produce SKIP3 without silently dropping the requested branch. Use a separately qualified workflow for those branches.

The public software control contains both complete 500,000-read FASTQs, 50 bases per read, and the complete 236-contig yeast reference. These are complete upstream fixture files, not a whole SRA accession or an author cohort. Both restriction and DNase source workflows passed complete native checks on Linux and Windows. Three of their four original ICE fits did not converge; all four exact replays and the explicit withholding are retained. A separate complete generated control covers two samples, three technical libraries, original distinct mate names, repeated IDs across libraries, two reference contigs and four converged original ICE replays. None of these controls reproduces a paper's biological experiment.

Reported source roles remain distinct: P122 reports standalone HiC-Pro 3.1.0; P155 and P248 leave its edition unreported; P228 reports it within nf-core/hic 2.1.0, whose embedded-source attribution remains unresolved. A standalone runtime does not establish equivalence to an embedded modified copy, another edition, or any complete paper.
