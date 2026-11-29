# Native Juicer map-resolution QC

`org.jlinalg.omics.contact.JuicerMapResolution` implements the endpoint-coverage and map-resolution search in Juicer 1.6's [original script](https://github.com/aidenlab/juicer/blob/f866383d66f780d98de2c1267703b4d3473f6250/misc/calculate_map_resolution.sh). It needs Java 17 or later. Bash, AWK and a Juicer installation are unnecessary for native execution. The exact MIT source and license are packaged under `org/jlinalg/omics/juicer16/`.

Run the standalone CLI from a packaged OmicsMatic JAR:

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.JuicerMapResolutionCli --input-type merged-nodups --input merged_nodups.txt --chrom-sizes complete.chrom.sizes --profile original-hg19 --out new-qc
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.JuicerMapResolutionCli --input-type coverage --input complete-50bp-coverage.tsv --chrom-sizes complete.chrom.sizes --profile declared-reference --out new-reference-qc
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.JuicerMapResolutionCli --verify new-qc --out new-verification
```

Each output directory must be new. Retain the exact producing JAR: verification requires the same JAR bytes, validates the complete saved file population and redoes the entire native calculation. Verification works on Windows and Linux; it does not reexecute the original shell program. The public Java API can also be called directly.

Choose the genome-size profile explicitly:

- `original-hg19` preserves the unmodified script's **3,137,161,264** constant. A mismatch with the complete chromosome-size sum produces a prominent warning. This profile does not certify another assembly's coverage resolution.
- `declared-reference` uses the sum of all supplied chromosome lengths. This is a native extension. Do not attribute its result to an unmodified original script.

Supply the complete reference and complete inputs. The source uses an aggregate genome-size denominator, which differs from counting bins separately on each chromosome. It counts bins with **at least 1,000** contacts and compares that count with `floor(4 * floor(genome_size / bin_size) / 5)`. That floor threshold need not represent an exact 80% proportion. It searches using 1,000 bp jumps followed by a binary search rounded upward to 50 bp. Bin alignment can change support between sizes; the result follows that search path and does not certify a global minimum.

`merged-nodups` accepts the 16-column long Juicer format: strand, chromosome, position, fragment ID for each mate, followed by MAPQ/CIGAR/sequence for each mate and two read IDs. Both MAPQs must exceed zero; fragment IDs must differ even across chromosomes; numeric-zero chromosome IDs are excluded. Both endpoints contribute. Duplicate input contacts remain repeated contributions. Positions are divided by 50 directly: a contact at position 50 enters the bin starting at 50, with no subtraction of one. This also preserves a possible terminal bin at a chromosome's exact length. The method does not audit CIGAR alignment or certify that a supplied file has actually been deduplicated.

`coverage` accepts three columns: literal chromosome, 50 bp bin start, positive integer count. This is a separate mode corresponding to the source's nonempty coverage-cache branch. It never silently reuses a cache instead of a supplied contact file. Duplicate coverage rows remain separate in the initial 50 bp test and are summed at coarser sizes. Rows, contigs and multiplicities are retained in full.

The declared input profile is plain UTF-8, printable ASCII identifiers, unsigned integer coordinates/counts, chromosome lengths and individual counts at most 2,147,483,647, and coarsened integer sums within the exact IEEE-754 integer domain. Unsupported numeric forms or layouts fail explicitly. Default limits cover 20 million rows, 2 million groups, 16 billion decoded characters, 1,048,576 characters per line and 10,000 search evaluations. The CLI's `--help` lists overrides. Exceeding a limit never produces an estimate from a prefix or a contig subset.

**Warnings, failures and required action:** read `WARNINGS.md`, `FAILURE.json` and any `search-trace.json`. An empty AWK count would cause Bash numeric-test errors in the original script. Native execution returns **FAIL2 / exit 2**, preserves the partial trace and withholds the estimate. Empty data, a final threshold of zero, invalid inputs, changed files, capacity failures or numerical/integrity failures also withhold completion. An unsupported analysis mode gives **SKIP3 / exit 3** and the dependent analysis is skipped. Keep the original failed attempt and use a new output directory after resolving the recorded cause. Do not substitute zero, change scientific inputs or discard sparse chromosomes to obtain a passing result.

Successful outputs include exact input copies, the producing-JAR identity, the source profile, complete coverage, every search evaluation and `RESULT.json`. `COMPLETED.json` binds the full manifest. A result without that completion record is not admitted. Full Juicer FASTQ alignment/deduplication, `.hic` construction, Arrowhead, HiCCUPS and Pearson/compartment workflows remain pending. This component adds **zero tool-family credit** and does not reproduce a paper or certify its QC thresholds.
