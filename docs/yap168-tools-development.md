# YAP1.6.8 integration in development

**Native read splitting is source-qualified on Windows and Linux.**
The complete one-pass/two-pass YAP pipelines, contact calling, ALLC generation
and catalog admission remain pending. No tool-family or review credit is added.

The Java API is `org.jlinalg.sequence.Yap168ReadSplitter`. Its CLI handles a
complete declared cohort using a newly built project JAR:

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.Yap168ReadSplitCli --example
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.Yap168ReadSplitCli --request REQUEST.json --out NEW_DIRECTORY
```

The request declares every input, all four signed int64 slicing parameters and
complete byte/record/wall capacities. The source function's default trim is zero;
the deposited snm3C configuration uses five. Neither choice is inferred. Reads
whose post-trim length is at most `max(size_l,size_r)` are omitted as in the
source. Left/right fragments may overlap. `size_m` determines the minimum
interior length; the entire interior is emitted when eligible. Zero and negative
slice arguments retain Python-style behavior, including empty fragments and
`-0` meaning the beginning of a slice. Suffixes follow the full FASTQ name,
including comments. No header, sequence or quality repair is performed.

The native engine supports complete unwrapped ASCII FASTQ, plain or gzip. It
captures original bytes, preserves declared input IDs, consumes every record
and emits a cohort completion marker only after all inputs and outputs pass.
It executes no upstream process and never installs or downloads software.
Gzip containers can differ in compression and metadata. Source qualification
compares every decoded FASTQ byte and consumes complete gzip checksums/EOF;
raw original inputs and expected outputs are fingerprinted separately.

**FAIL2/exit2: no complete cohort.** Read `FAILURE.json` and `WARNINGS.md`;
correct the original input or explicit capacity and use a new output directory.
Partial objects remain for diagnosis. Empty fragments, zero emitted reads and
headers containing blanks have explicit counters and warnings; they are not
biological absence or assay QC.

Source comparison uses the complete unmodified
[cemba_data1.6.8 module](https://github.com/lhqing/cemba_data/blob/1b62f94b57ba9d5dca88c9771dbff6d4c3f50fc1/cemba_data/mapping/m3c/__init__.py),
with real, pinned pysam/pandas/dnaio dependencies in a separate private Linux
CPython3.8 environment. The chosen comparison dependency versions do not
establish the authors' historical environment. Complete original public FASTQ
files and separate synthetic boundary cases are used. No AST function
extraction, dependency stubs, upstream patches or input prefixes are used.

The committed manual workflow prepares that environment only with explicit
download permission. Missing or forbidden prerequisites produce SKIP3 and skip
dependent source comparisons; supply the exact permitted offline files instead.
Keep local WSL disabled. Setup alone does not qualify any analysis.

Qualification at source `fba4a16d41b3c6360aea1d7b7f1151af81f38577` passed
95 focused tests per platform, with one optional saved-Bismark-controls skip.
Each platform matched every decoded byte from all 3,421 successful source
cases, refused all seven original failure cases, and refused an invalid-final-
input cohort and a late output-capacity failure. The source cases include a
3,402-case signed-slicing grid and both complete 10,000-read original public
FASTQs under three parameter settings each. See the [qualification receipt](literature/bismark-paused-checkpoint/YAP-READ-SPLIT-QUALIFICATION-20261130.json).

Temporary compiler/control outputs and all four CI artifacts were removed after
qualification publication. Source, licences and workflow histories remain.
Run the committed manual source-comparison workflow fresh to regenerate the
controls; previous temporary artifacts are intentionally unavailable.
